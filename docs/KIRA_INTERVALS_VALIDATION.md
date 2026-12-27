# Interval parity with kira-intervals

A standalone check compares two public CLI paths against
[kira-intervals 0.1.0](https://crates.io/crates/kira-intervals/0.1.0).
The comparison used a local 0.1.0 build at revision
338ec689803a2fe878cf93377e407467f570bebb6e4e9b18d0197e4baba2df1f.

First, the script joins a seeded fragment fixture to a BED4 peak panel
using the external tool's `intersect -wo` command. It independently
enumerates all pairs with a direct half-open interval predicate. Then it
checks the exact output order and multiplicity of `kira-atac query --regions`.
Finally, it uses the join to compute and verify nine feature matrix variants
by named row and column, including support-weighted values. The comparison
covers boundary-touching intervals, one-base fragments, multiple barcodes
at the same coordinates, repeated query intervals, missing contigs and
coordinates above 2³².

The local run matched 128 joined pairs and every nonzero count and axis
label in the nine matrices. This is a cross-tool behavioral test over
synthetic windows. It introduces no runtime dependency on the interval
executable and preserves the existing cache index.

~~~sh
python3 -B scripts/check_kira_intervals.py \
  target/debug/kira-atac /path/to/kira-intervals
~~~
