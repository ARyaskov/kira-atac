# Initial performance measurements

The first fragment-workflow benchmark used 1,000,000 generated fragments from 1,000 cell barcodes. The release binary ran on an Intel Core i7-12700 with 20 logical CPUs, 30.6 GiB of kernel-reported memory, and an ext4 scratch filesystem on Linux x86_64. The workloads used one thread. The TSV parser selected AVX2. The cache indexes use ordinary integer comparisons and searches.

The deterministic fixture has three contigs, clustered coordinates, variable lengths and read support, and 5,000 disjoint peaks. Its plain TSV was 41,768,546 bytes and gzip input was 10,693,965 bytes. The resulting KATAC cache was 56,030,182 bytes. The peak matrix had 182,640 nonzero entries and used 661,786 bytes in MEX. [Raw measurements and input hashes](../benchmarks/synthetic-i7-12700.json)

## Public command timings

Each row reports the median and range from three release runs. GNU Time recorded child-process peak RSS. Wall times include process startup and output serialization. The cache operations use the safe API, which copies and validates a private snapshot for each process.

| Operation | Counting strategy | Median wall time | Wall-time range | Median peak RSS | Independent output check |
|---|---|---:|---:|---:|---|
| Validate plain TSV | Fragment rows | 146.8 ms | 145.3-161.3 ms | 3.7 MiB | Row count |
| Validate gzip TSV | Fragment rows | 222.1 ms | 207.7-236.8 ms | 4.0 MiB | Row count |
| Build KATAC from plain TSV | Fragment rows and separate read support | 1,529.6 ms | 1,393.4-1,829.5 ms | 156.3 MiB | Reopen metadata and full export checksum |
| First KATAC reopen after build | Fragment rows | 44.4 ms | 40.7-80.4 ms | 57.1 MiB | Metadata and row count |
| Reopen with cold source pages | Fragment rows | 69.1 ms | 67.0-114.5 ms | 57.2 MiB | Metadata and row count |
| Reopen with warm source pages | Fragment rows | 51.2 ms | 41.3-82.1 ms | 57.2 MiB | Metadata and row count |
| Region query through CLI | Half-open fragment overlap | 40.2 ms | 38.0-83.2 ms | 57.2 MiB | All 62 output rows |
| Barcode query through CLI | Fragment rows for one cell | 40.1 ms | 39.6-87.1 ms | 57.2 MiB | All 1,000 output rows |
| Full cache export | Fragment rows and separate read support | 190.8 ms | 183.4-320.8 ms | 57.3 MiB | SHA-256 of coordinate-ordered TSV |
| Build peak MEX from KATAC | Unweighted insertion endpoints | 404.9 ms | 372.5-671.3 ms | 209.5 MiB | Every named nonzero, axis, and feature type |

The first and warm reopen trials had all 13,680 source pages resident immediately before execution. Each cold trial used the operating system's file-specific discard advisory. The Linux `mincore` call observed zero resident source pages immediately before all three cold trials. OS page residency describes the input file at the sampled instant. Device-level caching was unmeasured.

Cache construction staged a 56,030,182-byte output, and each safe open staged a private snapshot of the same length. Matrix output staged 661,786 bytes. These are logical payload sizes. Peak allocated scratch blocks and overlapping staging allocations were unmeasured.

## In-process queries after one open

The library driver timed 10,000 region queries and 10,000 barcode queries per run against the same open cache, using the same intervals and barcode as the CLI workloads. It counted all returned rows and the fixture oracle checked the totals.

| Stage | Median wall time | Wall-time range | Median time per query |
|---|---:|---:|---:|
| Open safe snapshot and validate indexes | 37.31 ms | 35.88-52.48 ms | n/a |
| 10,000 region queries | 1.99 ms | 1.96-2.26 ms | 0.199 us |
| 10,000 barcode queries | 48.73 ms | 46.68-56.69 ms | 4.873 us |

The driver process had a median peak RSS of 55.7 MiB across opening and both query batches. These batches reuse one locus and one barcode, so the result does not characterize random access across loci or cells. The matrix workload was repeated as a separate complete CLI invocation. A later run measured the single-command pipeline separately below.

## Reproducing the benchmark

The harness requires Linux, Python 3.11 or later, GNU Time, and `findmnt`. It generates input files in a temporary directory under the scratch path. The published result used the repository volume for both generated fixtures and cache snapshots. Running the command from the repository root records the binary SHA-256 digests and Git working-tree status with the timings. The published run used Rust 1.100.1 and a development working tree.

```sh
cargo build --release --locked --bin kira-atac --example benchmark_cache
python3 scripts/benchmark.py \
  --query-binary target/release/examples/benchmark_cache \
  --output benchmarks/synthetic-i7-12700.json
```

The independent Python oracle computes region overlaps, barcode membership, and peak assignments directly from the generated coordinates. It verifies every MEX entry using feature and cell identifiers and checks complete fragment export using SHA-256. Fixture generation and oracle comparisons are outside the timed operations.

The initial synthetic trials measured only KIRA. NEON and parallel scaling remain unmeasured. Imports currently retain parsed rows and sort them in memory. Safe cache opening pays for a full copy and validation. Both are visible in the measured workloads. The initial matrix run materialized an owned fragment vector before sparse counting.


## Borrowed fragment iteration

A second release build passed the same fixture and complete named-matrix oracle.
Its matrix and QC paths read borrowed cache rows instead of allocating a
second owned fragment vector. Both runs used one worker on the same AVX2
host. The table compares build snapshots on this synthetic workload.
[Second timing record](../benchmarks/synthetic-i7-12700-borrowed.json)

| Operation | First median | Borrowed-row median | First median peak RSS | Borrowed-row median peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Insertion MEX from KATAC | 404.9 ms | 258.4 ms | 209.5 MiB | 73.4 MiB |
| Build KATAC from TSV | 1,529.6 ms | 1,262.3 ms | 156.3 MiB | 157.4 MiB |
| Cold-source reopen | 69.1 ms | 62.4 ms | 57.2 MiB | 58.2 MiB |
| Warm-source reopen | 51.2 ms | 37.3 ms | 57.2 MiB | 58.3 MiB |
| CLI region query | 40.2 ms | 39.7 ms | 57.2 MiB | 58.3 MiB |
| 10,000 in-process region queries | 1.99 ms | 1.88 ms | n/a | n/a |

Median matrix elapsed time was 1.57× faster and peak RSS was 65% lower
across these measured snapshots. This comparison uses KIRA development
builds and includes command overhead and serialization. The matrices had
the same 182,640 named entries. Competitor runtime, RSS, speedup and memory
reduction are unavailable.

## Single-command import, QC and peak matrix

The second build also ran `run` on the same million-fragment fixture with
unweighted insertion counting, without TF-IDF or LSI. The independent
oracle checked QC totals and every named MEX entry. The three wall times
were 1.64, 4.27 and 4.03 seconds, with user CPU time from 1.47 to 1.50
seconds. Median peak RSS was 158.1 MiB. The pipeline published 56,860,209
bytes across the cache, QC reports and MEX. The wide elapsed-time range
limits wall-time comparisons for this run.
[Pipeline timing record](../benchmarks/synthetic-i7-12700-pipeline.json)

```sh
python3 scripts/benchmark.py --pipeline-only --output benchmarks/pipeline.json
```

## Public human PBMC fragment subset and SnapATAC2

The input is the coordinate-sorted chr1 prefix of `atac_pbmc_500_nextgem`,
one donor and one library from the 10x Genomics Next GEM v1.1 dataset,
processed by Cell Ranger ATAC 2.0.0 against GRCh38-2020-A. The producer
called 484 nuclei in the complete sample. The tested range has 45,705
distinct raw barcodes, including barcodes outside the producer's detected
cell set. It contains 812,433 fragment rows and 2,263,375 supporting pairs.
The full compressed file is 110,797,499 bytes. The harness requested bytes
0 through 8,388,607, checked their SHA-256, and kept 8,168,739 bytes through
the last complete line-ending BGZF block. No sequencing file is bundled
with this project. [10x Genomics dataset and CC BY 4.0 attribution](https://www.10xgenomics.com/datasets/500-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-next-gem-v-1-1-1-1-standard-2-0-0)

Both tools used unweighted insertion counting on the same 200 generated
GRCh38 chr1 intervals. The independent Python oracle checked all 2,329
nonzero named entries and both full axes, including empty cells. SnapATAC2
2.10.0 used backed H5AD for imported fragments and a Python adapter to
serialize gzip MEX. KIRA used KATAC and its native gzip MEX writer.
Import and matrix ran in separate processes under a one-worker policy on
the same Intel Core i7-12700 AVX2 host. These are three-run medians including
process startup, persisted import or cache open, and requested output.
[Raw measurements and checksums](../benchmarks/10x-pbmc-500-chr1-prefix.json)

| Operation | kira-atac wall | SnapATAC2 2.10.0 wall | kira-atac peak RSS | SnapATAC2 peak RSS | Wall-time ratio | RSS reduction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Persist fragments for downstream counting | 473.9 ms | 1,922.5 ms | 133.3 MiB | 329.5 MiB | 4.06× | 59.5% |
| Open imported fragments and export insertion MEX | 207.0 ms | 1,160.3 ms | 55.4 MiB | 321.7 MiB | 5.61× | 82.8% |

KATAC was 46,867,583 bytes and SnapATAC2 H5AD was 5,535,369 bytes. The
MEX directories were 191,312 and 179,056 bytes respectively. KATAC safe
opens stage an additional cache-size snapshot. Scratch disk high-water use
was unmeasured. KIRA validated the BGZF subset in a median 156.8 ms, with a
7.42-second first trial and two trials near 0.16 seconds. Its CLI query
median was 37.5 ms and all 11 returned rows matched the independent overlap
oracle.

The timing ratios apply to these persisted formats and command paths,
including Python startup and output adapters. In-process competitor kernel
speed, called-cell matrices, whole-assay processing and larger biological
datasets remain unmeasured.

```sh
curl --fail --location --range 0-8388607 --max-filesize 8388608 \
  --output /tmp/atac-pbmc-prefix.bgzf \
  https://cf.10xgenomics.com/samples/cell-atac/2.0.0/atac_pbmc_500_nextgem/atac_pbmc_500_nextgem_fragments.tsv.gz
python3 -B scripts/benchmark_public.py --snapatac \
  --prefix /tmp/atac-pbmc-prefix.bgzf --binary target/release/kira-atac \
  --output benchmarks/10x-pbmc-500-chr1-prefix.json
```

The reference environment used Python 3.14.4, SnapATAC2 2.10.0, MACS3
3.0.5, hmmlearn 0.3.3, anndata 0.14.0, SciPy 1.18.1 and NumPy 2.5.5.
MACS3 and hmmlearn were built from source in the temporary Python environment.
[SnapATAC2 import and matrix API](https://snapatac2.scverse.org/api/_autosummary/snapatac2.pp.make_peak_matrix.html)

## Streaming validation at 100 million rows

`python3 scripts/check_stream_scale.py target/debug/kira-atac` streams
100,000,000 TSV rows into `validate --input -`. It checks the exact
result and reports elapsed wall time and child peak RSS. The block has
32,768 coordinates and 512 repeating barcodes. A macOS arm64 development
build at 41462e7 processed the stream in 163.11 seconds (613,096 rows/s)
with a measured peak RSS of 12,222,464 bytes. A 100,003-row run with
a partial block reported 12,337,152 bytes. Startup, scheduling and pipe
overhead are included. These figures cover parsing and validation only.
They give no bound for sorting, matrix construction, or LSI.

## Cache-free cell calling

`kira-atac call-cells --input fragments.tsv.gz --peaks peaks.bed
--sizes genome.sizes --background-barcodes background.tsv --out calls`
runs the same empirical FRiP test as `run` on one library. Each fragment
row contributes once to its barcode and at most once to the numerator,
even if several peaks overlap. Duplicate support is ignored. Barcodes
and peak intervals determine the working set. The command reads unsorted
rows and has no sorting, cache or matrix stage. It does not establish
deduplication. Resolve that upstream when interpreting rows as molecules.

The output is a reduced `qc/cells.tsv` with barcode, fragments and
fragments_in_peaks, plus the standard decisions and filtering reports.
For the other QC metrics, peak matrix and indexed queries use `run`.

## Cumulative scratch allowance

`--max-temp-bytes N` charges logical bytes across native sort runs and
merge passes, cache row and posting spools, cache snapshots, matrix bodies,
gene score spools, temporary 10x feature tables and fallback copies.
Releasing a file does not refund the allowance. The existing
`--max-spool-bytes` also applies to each matrix body. Zarr conversion
charges its intermediate H5AD after creation, before publishing results.
Staged output files, filesystem overhead and subprocess scratch are
outside this counter. Use a quota on the scratch volume for a hard bound.

## Peak resident memory guard

`--max-rss-bytes N` checks the native process peak resident set at startup,
during large loops, around the LSI solver, before principal publication
steps and at command completion. Linux reports KiB and macOS reports bytes.
Other platforms return an unsupported error when the guard is requested.
This is a cooperative high-water check. It can detect a temporary peak
after the allocation has been released. It cannot prevent an allocation,
control subprocess memory, or retract stdout. Use operating-system
isolation for strict enforcement and `--memory-budget` for solver and
sort workspace planning. External libraries can allocate between checks.

## Direct sparse counting

Use `matrix --input - --fragment-coordinates tn5-adjusted --type peaks
--features peaks.bed --sizes genome.sizes --out counts` to aggregate an
unsorted fragment stream without a KATAC cache. The same interval and
counting rules apply to `--type custom`. All observed barcodes are kept.
Rows are independent observations and deduplication is unknown. This
path records the dictionary digest without claiming sample or fragment
identity. Use a cache when those provenance fields are required.

The working set grows with the number of barcodes, distinct nonzero
entries and the BED index. The command enforces `--max-axis` and
`--max-entries` during aggregation. A broad feature table with many
overlaps may be better served by the indexed, blocked path.

`python3 scripts/check_stream_pipeline.py target/debug/kira-atac` streams
100 million rows through a 128-feature by 96-barcode workload, checks
lazy Signac-1 LSI against a NumPy Gram matrix, and validates both native
H5AD and Zarr through Python AnnData. Build with `--features native-anndata`.
The repeating block isolates growth with row count. The test does not
model the sparsity pattern of an atlas.

On macOS arm64 with an unoptimized debug build the synthetic 100 million
rows produced 5,257 nonzero entries. Counting took 358.20 seconds and
the complete check took 360.49 seconds. Peak child RSS was 29,409,280
bytes. This maximum excludes the Python driver and does not sum the
resident sets of concurrent processes.

## Hard Linux worker limits

For a trusted command and a trusted, locally installed Linux image, run
`scripts/run_isolated.py` against a local Docker daemon with cgroup v2.
The image must contain the Linux executable, sh, awk, stat, grep, tar
and basic shell utilities. Use a non-writable input directory readable
by uid 65534. The output directory on the host must be new. Example
with an image containing the executable under /usr/local/bin follows.

~~~sh
python3 scripts/run_isolated.py --image "$LOCAL_IMAGE" --input "$INPUT_DIR" \
  --output "$NEW_DIR" --memory-bytes 4294967296 --work-bytes 1073741824 \
  -- /usr/local/bin/kira-atac call-cells --input /input/fragments.tsv.gz \
  --sizes /input/sizes.tsv --peaks /input/peaks.bed --peak-count-split \
  --out /work/result/calls
~~~

The launcher inspects the local image, rejects declared volumes and runs
its immutable ID without pulling. The worker has no network, a read-only
root and input, no shared memory mount and a single private tmpfs for
working files, temporary data and results. Its cgroup covers descendants.
The shell verifies memory.max, zero swap allowance, mount flags and the
tmpfs capacity before executing the command. A cgroup OOM kill prevents
publication even when the parent command reports success. A child must
propagate ordinary write errors. The tmpfs capacity bounds allocated
pages, including open unlinked files. Its pages also count toward memory.
The memory limit is a cgroup charge limit, not a sum of RSS values.

Write result files below `/work/result`. A bounded tar stream is
copied to a private host stage. File bytes are capped at the work
budget. Links, devices, traversal, empty archives, container failures
and conflicting destinations prevent publication. Metadata, logs,
the host launcher and Docker daemon remain outside the worker quota.
Keep inputs and the output parent under trusted local control.
This is a resource guard for cooperative analysis software.

`python3 -B scripts/check_isolation.py alpine:3.25.1` exercised Docker
Engine 29.8.2 on Linux with cgroup v2. A child exceeded the shared 8 MiB
scratch budget after 5 MiB of scratch and 3 MiB of result writes. A
descendant exceeded a 64 MiB memory budget. The test observed oom_kill
and no published result, then verified a successful read-only input
copy, failed command, link rejection and invalid archives. This shell
fixture tests the launcher independently of the analysis image.

- [Docker memory controls](https://docs.docker.com/engine/containers/resource_constraints/)
- [Docker tmpfs](https://docs.docker.com/engine/storage/tmpfs/)
- [Alpine releases](https://alpinelinux.org/releases/)
