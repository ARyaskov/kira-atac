# Matched biological controls across donors

This validation uses public human ATAC-seq experiments from the ENCODE
Snyder laboratory. Each input is the released GRCh38 IDR thresholded BED
peak set for one tissue in one donor. The three biological replicates
in each tissue remain separate. Matched cross-tissue pairs control for
donor identity while changing tissue.

| Donor | Pancreas | Heart left ventricle |
| --- | --- | --- |
| ENCDO575WHY | [ENCSR808ZMK](https://www.encodeproject.org/experiments/ENCSR808ZMK/) · ENCFF201EYO | [ENCSR204PZT](https://www.encodeproject.org/experiments/ENCSR204PZT/) · ENCFF890NRK |
| ENCDO528BHB | [ENCSR918TVE](https://www.encodeproject.org/experiments/ENCSR918TVE/) · ENCFF176EOV | [ENCSR399OSE](https://www.encodeproject.org/experiments/ENCSR399OSE/) · ENCFF718BTP |
| ENCDO856ZOJ | [ENCSR705KEB](https://www.encodeproject.org/experiments/ENCSR705KEB/) · ENCFF360KWB | [ENCSR925LGW](https://www.encodeproject.org/experiments/ENCSR925LGW/) · ENCFF984UBD |

Store the JSON from each experiment URL with `?format=json` as
`ENCSR....json` alongside its `ENCFF....bed.gz`. Run
`python3 scripts/check_tissue_atlas.py target/debug/kira-atac DIRECTORY`.
The checker validates the donor, biosample, assay, release metadata and
the file checksum before using each library. Changing the donor identity
for ENCSR808ZMK caused the control to fail as expected.

An independent Python interval sweep agreed with the complete output
of `consensus-peaks --min-samples 2` for each tissue. Pancreas consensus
covered 46,537,796 bases and left ventricle covered 51,175,573 bases.
The median cross-donor base Jaccard was 0.58345 for pancreas and 0.53943
for ventricle. The three within-donor, cross-tissue values were 0.36647,
0.32148 and 0.31505, in table order.

All six within-tissue comparisons exceeded all three cross-tissue controls.
Different tissues share accessible regions, so the controls are relative
biological contrasts. Neither a zero-overlap null nor a false discovery
rate follows from this small panel. These external peak sets validate
consensus and tissue separation. The raw-fragment caller requires a
separate validation.
