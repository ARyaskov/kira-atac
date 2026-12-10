//! Manual benchmark for the public in-process cache API on generated inputs.

use kira_atac::cache::Cache;
use std::{error::Error, hint::black_box, time::Instant};

fn main() -> Result<(), Box<dyn Error>> {
    let arguments: Vec<_> = std::env::args().skip(1).collect();
    let [path, contig, start, end, barcode, repeats] = arguments.as_slice() else {
        return Err("usage: benchmark_cache CACHE CONTIG START END BARCODE REPEATS".into());
    };
    let start: u64 = start.parse()?;
    let end: u64 = end.parse()?;
    let repeats: u64 = repeats.parse()?;
    if repeats == 0 {
        return Err("repeats must be positive".into());
    }

    let timer = Instant::now();
    let cache = Cache::open(path)?;
    println!("open\t{}\t{}", timer.elapsed().as_nanos(), cache.len());

    let timer = Instant::now();
    let mut region_rows = 0u64;
    for _ in 0..repeats {
        let hits = cache.query(black_box(contig), black_box(start), black_box(end))?;
        region_rows = region_rows
            .checked_add(black_box(hits.count()) as u64)
            .ok_or("region row count overflow")?;
    }
    println!("region\t{}\t{}", timer.elapsed().as_nanos(), region_rows);

    let timer = Instant::now();
    let mut cell_rows = 0u64;
    for _ in 0..repeats {
        let hits = cache.for_barcode(black_box(barcode));
        cell_rows = cell_rows
            .checked_add(black_box(hits.fold(0u64, |count, fragment| {
                black_box(fragment);
                count + 1
            })))
            .ok_or("barcode row count overflow")?;
    }
    println!("barcode\t{}\t{}", timer.elapsed().as_nanos(), cell_rows);
    Ok(())
}
