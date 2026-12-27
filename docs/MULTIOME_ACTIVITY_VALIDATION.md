# Gene activity and paired RNA in public PBMC Multiome

This check used the [10x PBMC from a Healthy Donor, No Cell Sorting (10k)](https://www.10xgenomics.com/datasets/pbmc-from-a-healthy-donor-no-cell-sorting-10-k-1-standard-2-0-0)
Cell Ranger ARC 2.0.0 run and [GENCODE v32 GRCh38 gene annotation](https://www.gencodegenes.org/human/release_32.html).
A 12 MiB prefix of the original fragment BGZF delimited the interval on
chr1 from 10,067 to 6,026,252 in zero-based coordinates. The check
intersected the producer's filtered barcodes with barcodes having at least
20 fragments in that prefix. It selected 256 of those barcodes in
SHA-256 barcode order. The RNA matrix was streamed in full. Counts and
activity joined by the exact barcode, then by stable Ensembl gene ID.
The check rejected ambiguous IDs and restricted evaluation to complete
gene bodies within the observed ATAC interval.

An independent NumPy oracle counted both fragment endpoints in each gene
body and separately applied exponential distance decay from the strand-aware
TSS. Both CLI activity matrices agreed with the oracle at relative and
absolute tolerance 1e-12 across all 256 barcodes and 168 genes. Both models
allowed insertions shared by two genes to contribute independently to each
gene. This isolates the effect of distance weighting.

The comparison divided RNA UMIs by total RNA UMIs per cell and activity
scores by the number of ATAC cuts in the downloaded interval per cell. It
measured Spearman correlation across paired nuclei for each gene detected in
at least eight cells per modality. A 199-permutation control shuffled entire
RNA barcode profiles before recomputing the median across genes.

| Model | Measurable genes | Paired median rho | Shuffled median rho | Shuffled 95th percentile |
| --- | ---: | ---: | ---: | ---: |
| Unweighted gene body | 40 | 0.03674 | -0.00140 | 0.01845 |
| Exponential decay, 5 kb | 40 | 0.04181 | -0.00173 | 0.01859 |

The association is weak on this single-donor, shallow genomic slice. The
comparison cannot establish superiority of 5 kb decay or calibrate a
predictor of expression. Cell-type covariation could explain part of the
association. The permutations illustrate how much median rank correlation
remains after breaking barcode pairing in this cohort.

The matching fragment and filtered feature-barcode archives are linked on
the dataset page. Use byte range 0–12582911 to reproduce the 12 MiB fragment
prefix. Supply the matching GENCODE v32 GTF or a complete chr1 subset.
The program accepts the original ARC archive as a file or as a stream on
standard input.

~~~sh
python3 -B scripts/check_multiome_activity.py \
  target/debug/kira-atac fragments-prefix.bgzf gencode.v32.annotation.gtf.gz \
  filtered_feature_bc_matrix.tar.gz --contig-length 248956422
~~~
