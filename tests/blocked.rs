use kira_atac::{
    Result,
    cache::{Cache, CacheMetadata},
    fragment::{CoordinateState, FragmentReader},
    matrix::{self, Blocks, CountingStrategy::*, MatrixOptions},
};
#[test]
fn numeric_cell_blocks_match_the_interval_oracle_for_all_units() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("c");
    let rows =
        FragmentReader::new(&b"c\t0\t5\tA\t3\nc\t2\t3\tB\t1\nc\t1\t2\tA\t1\nc\t9\t10\tC\t1\n"[..])?
            .collect::<Result<Vec<_>>>()?;
    let coordinates = CoordinateState::Tn5Adjusted;
    Cache::write_new(
        &path,
        &CacheMetadata {
            sample: "s".into(),
            reference: "r".into(),
            library: "l".into(),
            coordinate_state: coordinates,
        },
        &rows,
    )?;
    let cache = Cache::open(path)?;
    let features = matrix::read_bed(&b"c\t2\t3\tx\nc\t0\t4\ty\nc\t0\t6\tz\n"[..])?;
    assert!(
        matrix::from_cache(
            &cache,
            &features,
            &MatrixOptions {
                coordinates: CoordinateState::RawAlignment,
                counting: Fragment,
                weight_by_support: false
            },
            None,
            Blocks::default()
        )
        .is_err()
    );
    for counting in [Fragment, Insertion, PairedInsertion, Coverage, Binary] {
        for weight_by_support in [false, true] {
            if weight_by_support && counting == Binary {
                continue;
            }
            let options = MatrixOptions {
                counting,
                coordinates,
                weight_by_support,
            };
            let sizes = vec![("c".into(), 11)];
            let reference = matrix::build_tiles(&rows, &sizes, 4, &options)?;
            let compact = matrix::tiles_from_cache(
                &cache,
                &sizes,
                4,
                &options,
                Blocks {
                    block_cells: 2,
                    threads: 2,
                },
                Default::default(),
            )?;
            let staged = matrix::spool_tiles(
                &cache,
                &sizes,
                4,
                &options,
                Blocks {
                    threads: 2,
                    block_cells: 2,
                },
                Default::default(),
            )?;
            let (mut text, mut expected) = (Vec::new(), Vec::new());
            staged.write_matrix_market(&mut text)?;
            reference.write_matrix_market(&mut expected)?;
            assert_eq!(text, expected);
            let dir = tempfile::tempdir()?;
            compact.write_mex(&dir.path().join("tiles"))?;
            assert_eq!(
                kira_atac::normalization::read_mex(&dir.path().join("tiles"))?,
                reference
            );
            let oracle = matrix::build(&rows, &features, &options)?;
            for blocks in [
                Blocks::default(),
                Blocks {
                    block_cells: 2,
                    threads: 2,
                },
            ] {
                let observed = matrix::from_cache(&cache, &features, &options, None, blocks)?;
                let spool = matrix::spool_features(
                    &cache,
                    &features,
                    &options,
                    None,
                    blocks,
                    None,
                    Default::default(),
                )?;
                let (mut streamed, mut expected) = (Vec::new(), Vec::new());
                spool.write_matrix_market(&mut streamed)?;
                oracle.write_matrix_market(&mut expected)?;
                assert_eq!(streamed, expected);
                assert_eq!(observed, oracle);
                assert_eq!(observed.view().segment(2).unwrap().0.len(), 0);
            }
        }
    }
    Ok(())
}

#[test]
fn unsorted_stream_matches_exact_units_and_rejects_growth_past_limits() -> Result<()> {
    let rows =
        FragmentReader::new(&b"c\t1\t4\tZ\t5\nc\t6\t8\tA\t1\nc\t1\t4\tZ\t5\nc\t0\t2\tB\t2\n"[..])?
            .collect::<Result<Vec<_>>>()?;
    let regions = matrix::read_bed("c\t0\t5\ta\nc\t3\t4\tb\n".as_bytes())?;
    let sizes = vec![("c".into(), 10)];
    for counting in [Fragment, Insertion, PairedInsertion, Coverage, Binary] {
        let options = MatrixOptions {
            counting,
            coordinates: CoordinateState::Tn5Adjusted,
            weight_by_support: false,
        };
        let build = |a, e| {
            matrix::from_stream(
                rows.iter().cloned().map(Ok),
                regions.clone(),
                &sizes,
                &options,
                kira_scio::ReadLimits {
                    max_axis_len: a,
                    max_entries: e,
                    ..Default::default()
                },
            )
        };
        let expected = matrix::build(&rows, &regions, &options)?;
        assert_eq!(build(3, expected.values().len())?, expected);
        assert!(build(2, 20).is_err());
        assert!(build(3, expected.values().len() - 1).is_err());
    }
    Ok(())
}
