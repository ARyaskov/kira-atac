# Building KATAC from fragment streams

Both `import-fragments` and `run` accept `--sort-memory BYTES` to configure
external sorting. They produce the same KATAC v1 or v2 bytes as the
corresponding slice-based writer. Equal coordinate, barcode and strand
records are stored in increasing read-support order. Exact duplicate rows
are preserved, including their original support values.

Pass `--sorted` for input already ordered by contig name, start, end, barcode,
strand and support. The strand order is absent, forward, reverse. The importer
checks this complete ordering and rejects a violation before publishing a
cache. The sorted path skips sorting and merge runs. Both paths validate
fragment fields and the CLI checks any supplied contig bounds.

The sort budget targets record payloads and the posting buffer. Memory also
includes the distinct barcode and contig dictionaries, buffered I/O,
sort vector spare capacity and merge heads. One record is accepted even
when larger than the requested sort budget. Merge fan-in is at most 16.
The row stream is spooled to disk during dictionary collection. Posting
slots are assigned in bounded blocks and assembled in an on-disk index.
Disk space scales with input rows, external runs and cache size. Scratch
files live beside the destination and are removed on completion or error.
A failed import leaves the destination absent or preserves an existing cache.

## Local verification

A public 10x PBMC chr1 subset of 200,000 rows produced an identical
11,633,636-byte KATAC v1 cache in all three import paths. The output
SHA-256 was `7e198aa14062c6631ca09530aad39ea7547d459ff0dd2a8fe9b26553a1e14de4`.
A Python check filtered the input rows directly and obtained the same
ordered rows as the cache coordinate and barcode queries.

On macOS ARM64 with unoptimized binaries, the previous slice writer took
1.490 s and 39.92 MiB peak RSS on shuffled input. The external writer with
a 1 MiB sort budget took 2.000 s and 15.75 MiB peak RSS on the same input.
The presorted path took 1.379 s and 15.13 MiB peak RSS. Each result is one
local run. Input and cache size, dictionary cardinality and temporary
storage affect timings and memory use.
