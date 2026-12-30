use std::{fs, path::Path, process::Command};

use kira_atac::normalization::read_mex;

fn run(root: &Path, args: &[&str], success: bool) {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert_eq!(
        output.status.success(),
        success,
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn matrix_market_and_npz_round_trip_exact_counts_shape_and_axes() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    fs::write(root.join("labels.tsv"), "002-1\n001-1\n000-1\n").unwrap();
    fs::write(root.join("peaks.bed"), "chr2\t5\t10\tp2\nchr1\t0\t2\tp1\n").unwrap();
    fs::write(
        root.join("source.mtx"),
        "%%MatrixMarket matrix coordinate integer general\n2 3 3\n1 1 9007199254740993\n2 1 7\n2 3 18446744073709551615\n",
    )
    .unwrap();
    run(
        root,
        &[
            "interchange",
            "--from",
            "matrix-market",
            "--to",
            "kira-mex",
            "--input",
            "source.mtx",
            "--features",
            "peaks.bed",
            "--barcodes",
            "labels.tsv",
            "--out",
            "first",
        ],
        true,
    );
    let first = read_mex(&root.join("first")).unwrap();
    assert_eq!(first.barcodes(), ["002-1", "001-1", "000-1"]);
    assert_eq!(first.features()[0].id, "p2");
    assert_eq!(first.features()[0].contig, "chr2");
    assert_eq!(first.view().indptr(), [0, 2, 2, 3]);
    assert_eq!(first.view().indices(), [0, 1, 1]);
    assert_eq!(first.view().data(), [(1 << 53) + 1, 7, u64::MAX]);
    #[cfg(feature = "native-anndata")]
    for format in ["h5ad", "zarr"] {
        let out = format!("matrix.{format}");
        let restored = format!("restored-{format}");
        run(
            root,
            &[
                "interchange",
                "--from",
                "kira-mex",
                "--to",
                format,
                "--input",
                "first",
                "--out",
                &out,
                "--native",
                "--python",
                "missing-python",
            ],
            true,
        );
        for limit in ["--max-entries", "--max-axis"] {
            run(
                root,
                &[
                    "interchange",
                    "--from",
                    format,
                    "--to",
                    "kira-mex",
                    "--input",
                    &out,
                    "--out",
                    &restored,
                    "--native",
                    limit,
                    "1",
                ],
                false,
            );
            assert!(!root.join(&restored).exists());
        }
        run(
            root,
            &[
                "interchange",
                "--from",
                format,
                "--to",
                "kira-mex",
                "--input",
                &out,
                "--out",
                &restored,
                "--native",
            ],
            true,
        );
        let matrix = read_mex(&root.join(restored)).unwrap();
        assert_eq!(matrix.barcodes(), first.barcodes());
        assert_eq!(matrix.features(), first.features());
        assert_eq!(matrix.view().data(), first.view().data());
        assert_eq!(matrix.view().indices(), first.view().indices());
        assert_eq!(matrix.view().indptr(), first.view().indptr());
    }
    for limit in ["--max-entries", "--max-axis"] {
        run(
            root,
            &[
                "interchange",
                "--from",
                "kira-mex",
                "--to",
                "npz",
                "--input",
                "first",
                "--out",
                "oversized.npz",
                limit,
                "2",
            ],
            false,
        );
        assert!(!root.join("oversized.npz").exists());
    }
    for (format, name, restored) in [
        ("npz", "counts.npz", "npz"),
        ("matrix-market", "counts.mtx.gz", "market"),
    ] {
        run(
            root,
            &[
                "interchange",
                "--from",
                "kira-mex",
                "--to",
                format,
                "--input",
                "first",
                "--out",
                name,
            ],
            true,
        );
        run(
            root,
            &[
                "interchange",
                "--from",
                format,
                "--to",
                "kira-mex",
                "--input",
                name,
                "--features",
                "peaks.bed",
                "--barcodes",
                "labels.tsv",
                "--out",
                restored,
            ],
            true,
        );
        let actual = read_mex(&root.join(restored)).unwrap();
        assert_eq!(actual.barcodes(), first.barcodes());
        assert_eq!(actual.features(), first.features());
        assert_eq!(actual.view().indptr(), first.view().indptr());
        assert_eq!(actual.view().indices(), first.view().indices());
        assert_eq!(actual.values(), first.values());
        assert!(actual.provenance().is_none());
    }
}

#[test]
fn invalid_count_matrix_does_not_publish_output() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    fs::write(root.join("labels.tsv"), "001-1\n").unwrap();
    fs::write(root.join("peaks.bed"), "chr1\t0\t2\tp1\n").unwrap();
    for (banner, entries) in [
        ("integer general", "1 1 2\n1 1 1\n1 1 2\n"),
        ("integer general", "1 1 1\n1 1 0\n"),
        ("real general", "1 1 1\n1 1 1\n"),
        ("integer symmetric", "1 1 1\n1 1 1\n"),
        ("integer general", "1 2 1\n1 1 1\n"),
    ] {
        fs::write(
            root.join("counts.mtx"),
            format!("%%MatrixMarket matrix coordinate {banner}\n{entries}"),
        )
        .unwrap();
        run(
            root,
            &[
                "interchange",
                "--from",
                "matrix-market",
                "--to",
                "kira-mex",
                "--input",
                "counts.mtx",
                "--features",
                "peaks.bed",
                "--barcodes",
                "labels.tsv",
                "--out",
                "failed",
            ],
            false,
        );
        assert!(!root.join("failed").exists());
    }
}

#[test]
fn shared_cache_preserves_peak_order_and_checks_count_width() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    fs::write(root.join("labels"), "z\na\nb\n").unwrap();
    fs::write(root.join("peaks"), "chr2\t2\t9\tp2\nchr1\t0\t2\tp1\n").unwrap();
    for n in [1_u64 << 32, (1_u64 << 32) - 1] {
        let name = n.to_string();
        fs::write(
            root.join("a.mtx"),
            format!("%%MatrixMarket matrix coordinate integer general\n2 3 2\n2 1 {n}\n1 3 7\n"),
        )
        .unwrap();
        run(
            root,
            &[
                "interchange",
                "--from",
                "matrix-market",
                "--input",
                "a.mtx",
                "--barcodes",
                "labels",
                "--features",
                "peaks",
                "--to",
                "kira-mex",
                "--out",
                &name,
            ],
            true,
        );
        let args = [
            "interchange",
            "--from",
            "kira-mex",
            "--input",
            &name,
            "--to",
            "shared-cache",
            "--out",
            "shared",
        ];
        run(root, &args, n <= u32::MAX as u64);
        if n > u32::MAX as u64 {
            assert!(!root.join("shared").exists());
            continue;
        }
        run(root, &args, false);
        let m = kira_shared_sc_cache::read_shared_cache_owned(
            &root.join("shared/atac.kira-organelle.bin"),
        )
        .unwrap();
        assert_eq!(m.genes, ["p2", "p1"]);
        let mapped = kira_shared_sc_cache::read_shared_cache_snapshot(
            &root.join("shared/atac.kira-organelle.bin"),
        )
        .unwrap();
        assert_eq!(mapped.feature_ids().unwrap().to_vec(), ["p2", "p1"]);
        assert_eq!(mapped.feature_types().unwrap().to_vec(), ["Peaks", "Peaks"]);
        assert_eq!(m.barcodes, ["z", "a", "b"]);
        assert_eq!(m.col_ptr, [0, 1, 1, 2]);
        assert_eq!(m.row_idx, [1, 0]);
        assert_eq!(m.values_u32, [u32::MAX, 7]);
        assert_eq!(
            fs::read_to_string(root.join("shared/peaks.bed")).unwrap(),
            "chr2\t2\t9\tp2\nchr1\t0\t2\tp1\n"
        );
    }
}
