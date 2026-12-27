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

## Estimate rates from an independent control

`scripts/fit_sequence_exposure.py` estimates the rate table from
one-base BED6 cuts and a BED of callable calibration intervals.

~~~sh
python scripts/fit_sequence_exposure.py reference.fa naked_dna_cuts.bed callable.bed \
  --k 5 > rates.tsv
python scripts/make_sequence_exposure.py reference.fa rates.tsv > exposure.tsv
~~~

Supply the preadjusted insertion base, with `+` for left ends and
`-` for right ends. The script counts every callable base in each
orientation as one opportunity. Genomic context is used on `+` and
its reverse complement on `-`. The relative rate divides observed
cuts by expected cuts at the pooled mean and adds one pseudo-count to
each count. This makes an unsampled context neutral and keeps all
estimates positive. Cuts at ambiguous or boundary contexts stay out of
the calibration denominator and numerator. A sample of independent
naked DNA controls is preferable when measuring sequence bias.
Control accessibility or mappability differences can confound estimates.
The automated regression verifies oriented counts and exclusion of
out-of-scope control cuts. It uses known synthetic control events.
