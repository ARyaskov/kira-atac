use std::fs;

use kira_atac::{
    Result,
    cache::{Cache, CacheMetadata},
    fragment::{CoordinateState, Fragment},
};

#[test]
fn owned_cache_validates_and_is_independent_from_the_source() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("cache");
    let row = Fragment {
        contig: "chr1".into(),
        start: 1,
        end: 7,
        barcode: "AAA-1".into(),
        support: 5,
        strand: None,
    };
    Cache::write_new(
        &path,
        &CacheMetadata {
            sample: "sample".into(),
            library: "library".into(),
            reference: "reference".into(),
            coordinate_state: CoordinateState::Tn5Adjusted,
        },
        std::slice::from_ref(&row),
    )?;
    let bytes = fs::read(&path)?;
    let mut corrupted = bytes.clone();
    *corrupted.last_mut().unwrap() ^= 1;
    assert!(Cache::from_bytes(corrupted).is_err());
    assert!(Cache::from_bytes(&bytes[..bytes.len() - 1]).is_err());
    let cache = Cache::from_bytes(bytes)?;
    fs::write(path, b"replacement")?;
    assert_eq!(cache.query("chr1", 5, 6)?.next().unwrap().to_owned(), row);
    assert_eq!(cache.by_cell_id(0).next().unwrap().to_owned(), row);
    assert_eq!(cache.metadata().sample, "sample");
    Ok(())
}
