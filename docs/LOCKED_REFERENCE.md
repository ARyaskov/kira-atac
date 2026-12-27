# Prepare ATAC references from a kira-bm lock

The reference preparation command consumes a schema-1 Ensembl directory
entry from [kira-biodata-manager 0.4.0](https://crates.io/crates/kira-biodata-manager/0.4.0).
The bundle contains `genome.fa.gz` and `annotation.gtf.gz`. The script
copies those two files, verifies the directory SHA-256 from `kira-bm.lock`,
and validates the annotation against the copied FASTA dictionary. It
derives `genome.sizes` and a stranded BED6 with one row per GTF gene. A GTF
interval from 2 through 6 becomes the BED interval [1, 6).

The digest matches the published scheme of sorted relative filenames
and individual file SHA-256 digests. It excludes `metadata.json` and
files named `.kira-*` because those inputs may include volatile
information. A lock entry is an integrity record. Use a lock from a
trusted source with the intended assembly and annotation release.
The final `reference_lock.json` lists the lock digest and the hashes
of the published files. The command writes that record last.

~~~sh
python3 -B scripts/prepare_locked_reference.py \
  kira-bm.lock 'ensembl:ENTRY_ID' verified-reference

kira-atac import-fragments --input fragments.tsv.gz --out fragments.katac \
  --sample sample --library library --reference GRCh38 \
  --sizes verified-reference/genome.sizes \
  --reference-fasta verified-reference/genome.fa.gz \
  --coordinates tn5-adjusted --deduplication collapsed

kira-atac gene-activity --input fragments.katac --out activity \
  --sizes verified-reference/genome.sizes --genes verified-reference/genes.bed
~~~

Set the assembly label, coordinate state and deduplication declaration
from the actual input. The FASTA digest in KATAC describes normalized
sequence and is independent of FASTA wrapping and case. The digest in
the lock binds file bytes. A supplied dictionary or derived BED remains a
separate input in subsequent runs. Keep the prepared reference files
together with their manifest.

The regression uses a small, independently encoded schema-1 fixture.
It verifies exact gene activity and the two binary reference digests
reported by the public CLI. It also checks rejection of a sequence
mutation under a stale lock, a merge across genuinely different FASTA
sequences with the same assembly label, and a validly locked GTF whose
annotation extends beyond the FASTA.

~~~sh
python3 -B scripts/check_locked_reference.py target/debug/kira-atac
~~~
