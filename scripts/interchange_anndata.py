"""AnnData and 10x HDF5 adapters for the kira-atac interchange command."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import struct
import sys

import numpy as np
from scipy import sparse


MANIFEST = "matrix_metadata.json"
UINT32_MAX = np.iinfo(np.uint32).max
PIPE_TAG = b"KACSC01\0"
PIPE_HEADER = struct.Struct("<8sQQQ")


def read_array(stream, length, dtype):
    values = np.empty(length, dtype=dtype)
    pending = memoryview(values).cast("B")
    while pending:
        count = stream.readinto(pending)
        if not count:
            raise ValueError("truncated sparse transport frame")
        pending = pending[count:]
    return values


def read_frame(stream, max_entries, max_axis, dtype):
    header = stream.read(PIPE_HEADER.size)
    if len(header) != PIPE_HEADER.size:
        raise ValueError("truncated sparse transport header")
    tag, rows, cols, nnz = PIPE_HEADER.unpack(header)
    validated_shape((rows, cols), max_axis)
    if tag != PIPE_TAG or nnz > max_entries or rows > UINT32_MAX:
        raise ValueError("invalid sparse transport header")
    offsets = read_array(stream, cols + 1, "<u8")
    indices = read_array(stream, nnz, "<u4")
    data = read_array(stream, nnz, dtype)
    return sparse.csc_matrix((data, indices, offsets), shape=(rows, cols))


def write_frame(stream, matrix):
    matrix = matrix.tocsc()
    if matrix.shape[0] > UINT32_MAX:
        raise ValueError("peak count exceeds the sparse transport row limit")
    stream.write(PIPE_HEADER.pack(PIPE_TAG, *matrix.shape, matrix.nnz))
    chunk = 65536
    for array, dtype in [(matrix.indptr, "<u8"), (matrix.indices, "<u4"), (matrix.data, "<u8")]:
        for start in range(0, len(array), chunk):
            stream.write(array[start:start + chunk].astype(dtype, copy=False))
    stream.flush()



def validated_shape(shape, max_axis):
    if len(shape) != 2 or min(shape) < 0 or max(shape) > max_axis:
        raise ValueError("matrix dimensions exceed --max-axis")


def counts_matrix(matrix, max_entries, max_axis):
    validated_shape(matrix.shape, max_axis)
    if not sparse.issparse(matrix):
        if matrix.size > max_entries:
            raise ValueError("dense input exceeds --max-entries")
        matrix = sparse.csr_matrix(matrix)
    if matrix.format not in ("csr", "csc"):
        raise ValueError("counts require a CSR or CSC sparse matrix")
    if matrix.nnz > max_entries:
        raise ValueError("sparse input exceeds --max-entries")
    matrix.check_format(full_check=True)
    matrix.sort_indices()
    if not matrix.has_canonical_format:
        raise ValueError("counts contain duplicate sparse coordinates")
    if matrix.data.dtype.kind not in ("i", "u") or np.any(matrix.data < 0):
        raise ValueError("raw counts require nonnegative integer storage")
    matrix.eliminate_zeros()
    return matrix.astype(np.uint64, copy=False)


def parse_coordinate(value):
    contig, span = value.rsplit(":", 1)
    start, end = span.split("-", 1)
    return contig, check_bound(start), check_bound(end)


def check_bound(value):
    if isinstance(value, (str, np.str_)):
        if not value.isascii() or not value.isdecimal():
            raise ValueError("coordinate must be an unsigned integer")
    elif not isinstance(value, (int, np.integer)) or isinstance(value, (bool, np.bool_)):
        raise ValueError("coordinate must be an unsigned integer")
    number = int(value)
    if not 0 <= number <= np.iinfo(np.uint64).max:
        raise ValueError("coordinate exceeds unsigned 64-bit range")
    return number


def validate_axes(columns, features, shape):
    for names, axis in [(columns, "barcode"), ([row[0] for row in features], "feature")]:
        if any(not name or any(ord(c) < 32 or 127 <= ord(c) <= 159 for c in name) for name in names):
            raise ValueError(f"empty or invalid {axis} label")
        if len(set(names)) != len(names):
            raise ValueError(f"duplicate {axis} labels")
    if (len(features), len(columns)) != shape:
        raise ValueError("axis identities disagree with the matrix dimensions")
    for key, contig, start, end in features:
        if not isinstance(contig, str) or not contig or start >= end:
            raise ValueError(f"invalid half-open peak coordinates for {key}")


def keyed_table(path, key, labels, *, allow_extra=False, digest=None):
    if digest is None:
        stream = path.open(encoding="utf-8", newline="")
    else:
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"LSI table differs from the recorded digest in {path}")
        stream = io.StringIO(data.decode("utf-8"), newline="")
    with stream:
        reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        if not header or header[0] != key or len(set(header)) != len(header) or "" in header:
            raise ValueError(f"invalid {key}-keyed table header in {path}")
        rows = {}
        for line in reader:
            if len(line) != len(header) or not line[0] or line[0] in rows:
                raise ValueError(f"invalid or duplicate {key} row in {path}")
            rows[line[0]] = line[1:]
    required = set(labels)
    if required - rows.keys() or (not allow_extra and rows.keys() - required):
        raise ValueError(f"{key} table does not match the matrix axis in {path}")
    return header[1:], [rows[label] for label in labels]


def lsi_table(path, key, labels, digest):
    header, rows = keyed_table(path, key, labels, digest=digest)
    if not header or header != [f"LSI{i}" for i in range(1, len(header) + 1)]:
        raise ValueError(f"unexpected LSI component names in {path}")
    values = np.asarray(rows, dtype=np.float64).reshape(len(labels), len(header))
    if not np.isfinite(values).all():
        raise ValueError(f"nonfinite LSI values in {path}")
    return values


def write_ann(args, matrix, columns, features, manifest, tfidf):
    import anndata as ad
    import pandas as pd

    keys = [row[0] for row in features]
    var = pd.DataFrame(index=pd.Index(keys))
    var["contig"] = [row[1] for row in features]
    var["start"] = np.array([row[2] for row in features], dtype=np.uint64)
    var["end"] = np.array([row[3] for row in features], dtype=np.uint64)
    var["feature_type"] = ["Peaks"] * len(features)
    obs = pd.DataFrame(index=pd.Index(columns))
    if args.obs:
        names, rows = keyed_table(args.obs, "barcode", columns, allow_extra=True)
        obs = pd.DataFrame(rows, columns=names, index=pd.Index(columns))
    sources = (manifest.get("provenance") or {}).get("sources", [])
    if len(sources) == 1:
        for field in ("sample", "library"):
            column = f"{field}_id"
            if column not in obs:
                obs[column] = sources[0][field]
    counts = matrix.T.tocsr()
    x = counts
    if tfidf is not None:
        x = tfidf.T.tocsr()
        if x.shape != counts.shape or x.data.dtype.kind != "f" or not np.isfinite(x.data).all():
            raise ValueError("invalid TF-IDF layer")
    result = ad.AnnData(X=x, obs=obs, var=var)
    result.layers["counts"] = counts
    if tfidf is not None:
        result.layers["tfidf"] = x
    if args.lsi:
        lineage = (args.transport / "lsi_metadata.json").read_text(encoding="utf-8")
        hashes = json.loads(lineage)
        coordinates = lsi_table(
            args.lsi / "embeddings.tsv", "barcode", columns, hashes["embeddings_sha256"]
        )
        loadings = lsi_table(
            args.lsi / "loadings.tsv", "feature_id", keys, hashes["loadings_sha256"]
        )
        if coordinates.shape[1] != loadings.shape[1]:
            raise ValueError("LSI tables have different numbers of components")
        result.obsm["X_lsi"] = coordinates
        result.varm["LSI"] = loadings
        result.uns["kira_atac_lsi"] = lineage
    for filename, key in [(MANIFEST, "kira_atac_counts"), ("tfidf_metadata.json", "kira_atac_tfidf"),
                          ("tfidf_parameters.tsv", "kira_atac_tfidf_parameters")]:
        path = args.transport / filename
        if path.exists():
            result.uns[key] = path.read_text(encoding="utf-8")
    if args.format == "h5ad":
        result.write_h5ad(args.external, compression="gzip", convert_strings_to_categoricals=False)
    else:
        result.write_zarr(args.external, convert_strings_to_categoricals=False)


def read_ann_counts(root, slot, args, expected_shape):
    import anndata as ad

    node = root[slot]
    sparse_encoding = node.attrs.get("encoding-type") in ("csr_matrix", "csc_matrix")
    if sparse_encoding:
        shape = tuple(node.attrs["shape"])
        if shape != expected_shape:
            raise ValueError("AnnData sparse declared shape disagrees with its axes")
        for name, size in [("data", args.max_entries), ("indices", args.max_entries),
                           ("indptr", args.max_axis + 1)]:
            sized_vector(node, name, size)
    elif not hasattr(node, "shape") or node.shape != expected_shape:
        raise ValueError("unsupported matrix encoding or inconsistent AnnData shape")
    elif expected_shape[0] * expected_shape[1] > args.max_entries:
        raise ValueError("dense input exceeds --max-entries")
    return counts_matrix(ad.io.read_elem(node), args.max_entries, args.max_axis)


def read_ann_root(args, root):
    import anndata as ad

    obs = ad.io.read_elem(root["obs"])
    var = ad.io.read_elem(root["var"])
    shape = (len(obs), len(var))
    validated_shape(shape, args.max_axis)
    slot = "X" if args.use_x else "layers/counts"
    if slot not in root:
        raise ValueError("AnnData counts layer missing. Use --use-x for a raw integer X")
    matrix = read_ann_counts(root, slot, args, shape)
    types = next((var[name] for name in ("feature_type", "feature_types") if name in var), None)
    if types is None:
        keep = np.arange(len(var))
    else:
        keep = np.flatnonzero(np.asarray(types) == "Peaks")
        if not len(keep):
            raise ValueError("AnnData has no Peaks features")
    selected = var.iloc[keep]
    if {"contig", "start", "end"}.issubset(selected.columns):
        features = [
            (label, contig, check_bound(start), check_bound(end))
            for label, contig, start, end in zip(
                selected.index, selected["contig"], selected["start"], selected["end"], strict=True
            )
        ]
    elif types is not None:
        features = [(label, *parse_coordinate(label)) for label in selected.index]
    else:
        raise ValueError("AnnData peak coordinates require var contig, start and end")
    counts = matrix[:, keep].T.tocsc()
    meta = "uns/kira_atac_counts"
    manifest = ad.io.read_elem(root[meta]) if meta in root else None
    if args.use_x and "layers/counts" in root and manifest is not None:
        declared = read_ann_counts(root, "layers/counts", args, shape)
        if (matrix != declared).nnz:
            raise ValueError("X differs from the raw counts named in the manifest")
    return counts, obs.index.to_list(), features, manifest


def read_ann(args):
    if args.format == "h5ad":
        import h5py

        with h5py.File(args.external, "r") as source:
            return read_ann_root(args, source)
    import zarr

    return read_ann_root(args, zarr.open_group(args.external, mode="r"))


def sized_vector(group, field, limit):
    dataset = group[field]
    if dataset.ndim != 1 or dataset.shape[0] > limit:
        raise ValueError(f"10x HDF5 {field} exceeds the applicable size limit")
    return dataset


def read_tenx(args):
    import h5py

    with h5py.File(args.external, "r") as source:
        group = source["matrix"]
        shape = sized_vector(group, "shape", 2)[:]
        if shape.dtype.kind not in "iu":
            raise ValueError("10x HDF5 shape requires integer storage")
        shape = tuple(map(int, shape))
        validated_shape(shape, args.max_axis)
        rows, cols = shape
        data, indices, indptr = [
            sized_vector(group, field, limit)[:]
            for field, limit in [
                ("data", args.max_entries), ("indices", args.max_entries), ("indptr", cols + 1)
            ]
        ]
        if (
            indices.dtype.kind not in "iu"
            or indptr.dtype.kind not in "iu"
            or len(indptr) != cols + 1
            or len(indices) != len(data)
            or indptr[0] != 0
            or indptr[-1] != len(indices)
            or np.any(indptr[1:] < indptr[:-1])
            or np.any(indices < 0)
            or np.any(indices >= rows)
        ):
            raise ValueError("invalid 10x CSC offsets or indices")
        matrix = sparse.csc_matrix((data, indices, indptr), shape=shape)
        matrix = counts_matrix(matrix, args.max_entries, args.max_axis)
        columns = sized_vector(group, "barcodes", cols).asstr()[:].tolist()
        info = group["features"]
        types = sized_vector(info, "feature_type", rows).asstr()[:]
        keys = sized_vector(info, "id", rows).asstr()[:]
        if len(types) != rows or len(keys) != rows or len(columns) != cols:
            raise ValueError("10x HDF5 axis labels disagree with the shape")
        keep = np.flatnonzero(types == "Peaks")
        if not len(keep):
            raise ValueError("10x HDF5 matrix has no Peaks features")
        features = [(keys[i], *parse_coordinate(keys[i])) for i in keep]
        manifest = group.attrs.get("kira_atac_counts")
    return matrix[keep, :].tocsc(), columns, features, manifest


def write_tenx(args, matrix, columns, features, manifest):
    import h5py

    matrix = matrix.tocsc()
    if max(matrix.shape, default=0) > UINT32_MAX or matrix.nnz > UINT32_MAX or (
        matrix.nnz and matrix.data.max() > UINT32_MAX
    ):
        raise ValueError("10x HDF5 limits dimensions, offsets and counts to uint32")
    ids = [f"{contig}:{start}-{end}" for _, contig, start, end in features]
    if ids != [row[0] for row in features]:
        raise ValueError("10x HDF5 export requires ID contig:start-end for each peak")
    genome = (manifest.get("provenance") or {}).get("reference")
    if not genome:
        raise ValueError("10x HDF5 export requires a reference identity")
    with h5py.File(args.external, "x") as output:
        output.attrs["filetype"] = "matrix"
        output.attrs["version"] = np.int32(2)
        group = output.create_group("matrix")
        group.attrs["kira_atac_counts"] = json.dumps(manifest)
        group["shape"] = np.asarray(matrix.shape, dtype=np.uint64)
        group["data"] = matrix.data.astype(np.uint32)
        group["indices"] = matrix.indices.astype(np.uint32)
        group["indptr"] = matrix.indptr.astype(np.uint32)
        group["barcodes"] = np.asarray(columns, dtype="S")
        feature = group.create_group("features")
        feature["id"] = np.asarray(ids, dtype="S")
        feature["name"] = np.asarray(ids, dtype="S")
        feature["feature_type"] = np.asarray(["Peaks"] * len(ids), dtype="S5")
        feature["genome"] = np.asarray([genome] * len(ids), dtype="S")
        feature["_all_tag_keys"] = np.asarray(["genome"], dtype="S6")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("direction", choices=["export", "import"])
    parser.add_argument("format", choices=["h5ad", "zarr", "10x-h5"])
    parser.add_argument("transport", type=Path)
    parser.add_argument("external", type=Path)
    parser.add_argument("max_entries", type=int)
    parser.add_argument("max_axis", type=int)
    parser.add_argument("--obs", type=Path)
    parser.add_argument("--lsi", type=Path)
    parser.add_argument("--use-x", action="store_true")
    parser.add_argument("--tfidf", action="store_true")
    args = parser.parse_args()
    if args.direction == "export":
        axes = json.loads((args.transport / "axes.json").read_text(encoding="utf-8"))
        columns, features = axes["columns"], axes["features"]
        counts_frame = read_frame(sys.stdin.buffer, args.max_entries, args.max_axis, "<u8")
        counts = counts_matrix(counts_frame, args.max_entries, args.max_axis)
        tfidf = read_frame(sys.stdin.buffer, args.max_entries, args.max_axis, "<f8") if args.tfidf else None
        if sys.stdin.buffer.read(1):
            raise ValueError("unexpected bytes after sparse transport frames")
        validate_axes(columns, features, counts.shape)
        path = args.transport / MANIFEST
        manifest = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
        if args.format == "10x-h5":
            write_tenx(args, counts, columns, features, manifest)
        else:
            write_ann(args, counts, columns, features, manifest, tfidf)
    else:
        reader = read_tenx if args.format == "10x-h5" else read_ann
        counts, columns, features, manifest = reader(args)
        validate_axes(columns, features, counts.shape)
        (args.transport / "axes.json").write_text(
            json.dumps({"columns": columns, "features": features}), encoding="utf-8"
        )
        if manifest is not None:
            (args.transport / MANIFEST).write_text(manifest, encoding="utf-8")
        write_frame(sys.stdout.buffer, counts)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, TypeError, KeyError, ImportError) as error:
        print(f"ATAC interchange: {error}", file=sys.stderr)
        sys.exit(1)
