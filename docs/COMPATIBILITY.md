# Compatibility

These contracts describe the current development implementation. KATAC
and integer Matrix Market have deterministic row and column identities.
Reference-equivalent biological behavior is claimed only for the documented
contract tested at the relevant boundary.

## Fragments and reference

The input layout is a tab-delimited contig, start, end, barcode and positive
read-support value. A sixth strand column may contain `+`, `-` or `.`.
Blank lines and leading comment lines are skipped. Plain input, gzip, BGZF
and concatenated gzip members are detected by bytes. Fragment export emits
plain TSV or ordinary gzip by default. With `--index tbi` or `--index csi`
it produces BGZF and a BED index. `index-fragments` preserves leading
comments and verifies contiguous contig blocks with nondecreasing starts.
Export from KATAC generates metadata headers from the cache. Original TSV
comments are discarded on import. Unknown strand exports as five columns.

Regions are zero-based and half-open. Alignment conversion derives reference
spans from CIGAR. Inward-facing primary mates must be mapped on the same
contig and have consistent mate positions. Secondary, supplementary, QC-failed,
unmapped and below-threshold reads are excluded. MAPQ 255 is unavailable.
One mate barcode suffices by default. Two present tags must agree.
Use `--mate-barcodes both` to require two tags or `--bulk-barcode` to
assign a single library barcode. BAM duplicate flags can be excluded explicitly. The default
collapses identical paired spans within the same cell and sequencing library
and retains their read-pair support. Sorting and fragment TSV deduplication
include optional strand in the row key.

For `--tn5-shift`, the adjusted BED-like span is
`[alignment_start + 4, alignment_end - 5)`. The alignment end is exclusive
and the default excludes clipped bases. See [alignment policies](ALIGNMENTS.md)
for the opt-in extension by terminal soft clips. A shift that would leave
an empty range is filtered. Imported Cell Ranger fragments are already
adjusted. The caller must record their coordinate state at import.
KIRA-native insertions are at `start` and `end - 1`, including two events
at the same base for a length-one fragment. Coordinates marked `unknown`
or `raw-alignment` are rejected for insertion-based matrices and coverage.
[Cell Ranger ATAC 2.2 fragment format](https://www.10xgenomics.com/support/software/cell-ranger-atac/2.2/analysis/outputs/fragments-file)

Supplying genome sizes stores the dictionary digest in [KATAC v2](KATAC_FORMAT.md).
The optional reference FASTA adds a sequence digest. Supply explicit
`--contig-aliases` for BED/TSS annotations that use different contig names.
Genome-sizes input also enforces contig bounds. Contig names are literal and
matching names do not guarantee matching reference assemblies. Reference
identity labels are user-provided. KREF access and automatic alias resolution
are pending upstream integration.

## Commands and output

The [machine-readable manifest](compatibility.json) includes the CLI options,
format support and reference validation status.

| Commands | Implemented input and output |
| --- | --- |
| `validate`, `fragment-stats`, `filter-fragments` | Fragment TSV, with plain or gzip output where applicable. Cache validation is selected with `validate --cache` |
| `sort-fragments`, `dedup` | Lexical contig order and numeric coordinates with checked support aggregation. Configurable chunk target and temporary directory for external merge runs |
| `barcode-correct` | Exact A/C/G/T whitelist matching, then unique one-substitution correction. A suffix following the first hyphen is preserved. Ambiguous and unmatched values error unless explicitly dropped. No quality-aware model |
| `fragments` | Paired SAM, BAM and CRAM through `kira-bam` with optional reference FASTA. External duplicate aggregation and optional verified lexicographic QNAME order |
| `import-fragments`, `inspect`, `export-fragments`, `query` | Single-library KATAC with single and batch region or barcode access |
| `index-fragments` | BGZF with BED TBI or CSI via HTSlib |
| `call-cells` | Fragment stream or three-column barcode counts to empirical FRiP decisions or an [exploratory split](PEAK_COUNT_SPLIT.md). Optional post-call FRiP filter. [Frozen thresholds](FROZEN_CELL_CALIBRATION.md) are also available to `run` |
| `call-wells` | Plate depths with [physical control wells](INDEPENDENT_ATAC_LABELS.md) and independent training assignments |
| `qc`, `filter-cells` | Per-cell and library TSV, length histogram, optional aggregate TSS profile, JSON summary and HTML report. Cell filtering uses a minimum input-row count |
| `matrix`, `select-features` | Peak/custom BED or fixed-width genome tiles. [Direct peak counts](PERFORMANCE.md) also accept fragment rows. Matrix Market, KIRA MEX or 10x peak output. Tile labels are generated during export. Feature selection exports a named report |
| `coverage`, `unify-peaks` | Sparse positive bedGraph depth and merged BED regions |
| `call-peaks`, `consensus-peaks` | Global or masked multiscale insertion peak calls with optional [fixed overdispersion or stratified upper bounds](LOCAL_PEAK_BACKGROUND.md) and distinct-sample overlap consensus. Output starts with BED4 followed by method-specific fields |
| `annotate-peaks` | Gene body and promoter overlap plus nearest strand-oriented TSS distances, with ties |
| `gene-activity` | BED6 gene body, upstream promoter or their union. Output is Matrix Market with gene regions and barcode sidecars |
| `tfidf`, `lsi` | KIRA Peaks MEX to real Matrix Market with named axes and fitted TF-IDF parameters, then TSV embeddings, loadings, singular values and diagnostics |
| `fit-lsi`, `project` | Portable reference weights, loadings and assay context. Query peaks align by identifier and coordinates |
| `import-matrix`, `export-matrix` | [Cell Ranger ATAC and ARC MEX](TENX.md) with paired gene counts |
| `interchange` | [Sparse and annotated interchange](INTERCHANGE.md) with NPZ, MTX, H5AD, Zarr, 10x HDF5 and export-only shared peak caches |
| `merge-matrices` | Coordinate-checked raw counts with separate sample-scoped cell IDs and barcode provenance |
| `motif-enrichment` | Hypergeometric enrichment or [matched permutations with balance diagnostics](MOTIFS.md) |
| `run` | Single-library import, QC, explicit cell filters and peak matrix, with optional TF-IDF and LSI |
| `pseudobulk`, `differential` | KIRA Peaks MEX and keyed TSV metadata to sample-level counts and replicate-aware results including [prespecified NB alternatives](POWER_DIRECTIONAL_NB.md), [two-sided moderation](MODERATED_QL.md) and a [paired donor check](DONOR_GUARD_VALIDATION.md). [Optional cohort calibration](COHORT_CALIBRATION.md) accepts independent JSON lines and adds raw BH and cohort columns |

## Matrix and QC units

The matrix axes are features by cells. BED3 intervals may have an explicit
unique ID in column four. Peaks and custom features retain input order.
Tiles are in genome-sizes order, with the terminal tile clipped. The
barcode dictionary is sorted and retains cells with zero assigned counts.

| Counting strategy | Contribution |
| --- | --- |
| `fragment` | One per overlapping fragment body for each feature |
| `insertion` | One per endpoint in the feature |
| `paired-insertion` | One if the feature contains both endpoints |
| `coverage` | Number of overlapping bases |
| `binary` | One per feature and cell with any overlapping body |

With `--weight-by-support`, contributions multiply by reported read
support. Binary weighting is rejected. Each input row is one native
fragment unit. Duplicate rows should be resolved in advance when unique
fragment semantics are required.

Fragment FRiP divides rows overlapping any peak by all rows. Weighted FRiP
uses supporting read pairs for both numerator and denominator. Insertion
FRiP uses cut-site events and is available for adjusted coordinates. A row
overlapping many peaks contributes once to union-level FRiP. Blacklist
fraction uses fragment bodies. Nucleosome size classes use optional
library thresholds, defaulting to the exclusive upper bounds 147, 294,
441 and 588 bases. The nucleosome signal divides the mononucleosome class
by the short-fragment class. All lengths use the input coordinates.

For TSS enrichment, BED6 features must declare strand. Plus sites use the
first base and minus sites the last base. Native defaults use offsets
within 50 bp of the site for the central window and absolute offsets 900
through 1000 bp for both flanks. Windows clip to contig bounds. The score
is center event density divided by flank event density across the supplied
unique strand-aware sites. Signal unavailable from the selected inputs or
zero denominator is written as `NA`. Mitochondrial aliases are specified
by the caller. See [QC profiles](QC_VALIDATION.md) for optional Signac and ArchR window conventions.

## ATAC matrix metadata

A KIRA bundle contains `matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`,
`peaks.bed` and `matrix_metadata.json`. The JSON schema version is 1.
Fields include the producer, matrix state, orientation, half-open coordinates,
ordered feature and column SHA-256 digests and an optional parameter-file
digest. The feature digest includes IDs, contigs and both interval bounds.
The digests detect inconsistent sidecars. They do not authenticate the
source or validate the original biological assignments.

Count provenance records counting strategy, read support weighting, Tn5
state, source sample and library identifiers, reference label and available
reference digests. `--deduplication` declares upstream processing as
`collapsed`, `uncollapsed` or `unknown` (default). It never changes rows.
Merging checks these fields, permits reordered features by ID and requires
matching coordinates. Source names remain separate from merge namespaces.
Pseudobulk changes the column type and retains original source provenance.
Legacy imports without verified metadata require `--allow-legacy` for
merge, pseudobulk and differential analysis. Mixed verified and missing
provenance fails even with that flag. Unknown declarations and unverified
assembly labels still need independent checks.

## External-tool validation

The pinned Signac 1.17.1 TF-IDF function ran in R against all four
profiles on the atac_small peak counts. [Numerical checks](STATISTICS.md)
cover singular values, oriented axes, residuals and projectors. Native QC, region activity and
counting methods use their definitions above. The public PBMC subset matched
SnapATAC2 2.10.0 for unweighted insertion counting by named peak and barcode.
ArchR Arrow, Loupe, Cell Ranger pipeline and SnapATAC2 binary interchange
remain outside the declared formats. The KIRA Peaks MEX shape, integer/real
distinction and names were also exercised with SciPy. Independent readers verified TBI and CSI boundary queries in pysam 0.24.1
and the public 10x ATAC count matrix in AnnData. The [bulk comparison](BULK_VALIDATION.md)
covers sample-level permutation and multiple-testing arithmetic.

FASTQ, BigWig, GTF/GFF3, KREF, MACS3, motif
scanning, chromVAR deviations, joint RNA/ATAC modeling, de novo multiplet
classification and multi-library fragment merging are
outside the current command set. Unrecognized commands, flags and output
formats fail explicitly.

The [alignment comparison](REAL_ATAC_ALIGNMENTS.md) includes paired ATAC
records transcoded through HTSlib. The integration suite also exercises
the pinned kira-bam fixmate writer with disjoint, ordered and containment
policies. Proper-pair flags alone cannot establish valid ATAC geometry.
The [interval checks](KIRA_INTERVALS_VALIDATION.md) and
[locked reference preparation](LOCKED_REFERENCE.md) describe the tested
KIRA boundaries. A shared cache stores peak identifiers in its first
axis. Consult `assay.json` before consumption.

[Executable Signac](VALIDATION_SIGNAC.md), [ArchR Arrow](VALIDATION_ARCHR_WORKFLOW.md), [paired RNA](MULTIOME_ACTIVITY_VALIDATION.md),
[edgeR and DESeq2](VALIDATION_NB_REFERENCES.md), [measured motif bias](MOTIF_GC_VALIDATION.md),
and [matched tissue controls](TISSUE_ATLAS.md) have separate validation
designs. Consult each comparison for its input scope and limits.

## Library and output contracts

Merging compares declared source identities and, for new KATAC-derived
matrices, a SHA-256 digest of sorted row data and both dictionaries.
Changing labels alone cannot create independent replicates. Distinct
cells or counts cannot establish biological independence. Verify donor
assignments before fitting a model. Source-free legacy and vendor imports
do not supply the KATAC row digest. Distinct biological sources could
produce identical observations, particularly in tiny fixtures.

`differential`, `fragments` and `motif-enrichment` prepare requested companion
files before publishing the primary result. New destinations must be
distinct. A failed link rolls back the files linked by the command. Standard
output with companions is buffered on disk and emitted last. A broken pipe
can leave a partial stream. A filesystem crash or termination between
links can leave companions without the main result. Use a private empty
output directory and check the exit status. Independent paths do not
constitute a crash-atomic transaction. For named output sets, add
`--completion-manifest done.json` and consume the outputs only when the
marker exists. Its ordered output list ends with the primary file.
The marker is linked last and is absent when publication fails. Use
a fresh path for every run. No marker can recover data lost after a crash.

Use `qc --qc-profile signac-fast --tss-cohort cells.txt` with `--tss` and
`--sizes` to freeze the mean used for zero-flank imputation. The cohort
contains one observed barcode per line. The command still reports every
observed barcode. The default uses all observed barcodes. Compare primary
QC with a second run using a prespecified called-cell list. The report
records `tss_cohort_size` and the per-cell `tss_flank_imputed` flag.
Zero mean flank signal leaves enrichment unavailable.
