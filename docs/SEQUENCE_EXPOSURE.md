# Sequence-derived exposure for local peaks

Generate the weights from a reference FASTA and a calibrated table of
relative cleavage rates. Supply the rates from an independent assay or
reference model before testing signal peaks.

```sh
python3 scripts/make_sequence_exposure.py assembly.fa independent-rates.tsv \
  > sequence-exposure.tsv
kira-atac call-peaks --input sample.katac --sizes assembly.sizes \
  --method local --background-weights sequence-exposure.tsv --out peaks.bed
python3 scripts/check_sequence_exposure.py target/debug/kira-atac
```

The rates TSV header is `kmer` and `relative_rate`. Supply every
canonical DNA sequence of one common odd length from one to nine.
The context is centered on the represented cut base. Left-end
exposure uses the genomic context and right-end exposure uses its
reverse complement. Verify the cut position and strand convention
of the supplied model. Rate 1 has integer exposure equal to
`--scale` (default 1000). Short contexts at contig edges and contexts
with an ambiguous base have neutral exposure. Apply independent
exclusion masks with the peak caller when those positions are outside
the modeled genome. The output merges adjacent equal weights and
retains every reference contig without gaps.

The regression checks nonuniform forward and reverse-complement
weights, ambiguity handling and equality of peak calls for a
uniform weight track. The rate table remains an external calibration.
Correlated counts and overdispersion can still invalidate the local
binomial exposure model. Donor-level tests require a separate design.
