use std::{fs, path::Path, process::Command};

use kira_atac::{
    Error, Result,
    cache::{Cache, CacheMetadata},
    fragment::{self, CoordinateState, Fragment, Strand},
    reference::Identity,
};

fn metadata() -> CacheMetadata {
    CacheMetadata {
        sample: "sample".into(),
        library: "library".into(),
        reference: "reference".into(),
        coordinate_state: CoordinateState::Tn5Adjusted,
    }
}

fn example() -> Vec<Fragment> {
    // Small enough for a test and large enough for two intermediate merge
    // passes when every input row spills to its own run.
    let mut rows: Vec<_> = (0..259)
        .rev()
        .map(|i| Fragment {
            contig: if i % 2 == 0 { "chr10" } else { "chr2" }.into(),
            start: i % 41,
            end: i % 41 + (i % 5) + 1,
            barcode: if i % 3 == 0 { "AAA-1" } else { "AAC-1" }.into(),
            support: i + 1,
            strand: match i % 3 {
                0 => Some(Strand::Forward),
                1 => Some(Strand::Reverse),
                _ => None,
            },
        })
        .collect();
    let tie = Fragment {
        contig: "chr10".into(),
        start: 1,
        end: 1 << 34,
        barcode: "ZZZ-1".into(),
        strand: None,
        support: u64::MAX,
    };
    rows.extend([tie.clone(), Fragment { support: 2, ..tie }]);
    rows.push(rows[1].clone());
    rows
}

#[test]
fn streaming_matches_legacy_bytes_and_borrowed_indexes_in_both_versions() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let rows = example();
    let mut sorted = rows.clone();
    fragment::sort(&mut sorted);
    let dictionary = [("chr10".into(), 1 << 34), ("chr2".into(), 100)];
    let identity = Identity::new(&dictionary, None)?;
    for (version, reference) in [(1, None), (2, Some(&identity))] {
        let metadata = metadata();
        let legacy = directory.path().join(format!("legacy-v{version}"));
        Cache::write_identified(&legacy, &metadata, &rows, reference)?;
        let expected = fs::read(legacy)?;
        for (name, input, sort_memory, presorted) in [
            ("multi", &rows, 1, false),
            ("buffered", &rows, 256, false),
            ("in-memory", &rows, 1 << 20, false),
            ("sorted", &sorted, 16, true),
        ] {
            let path = directory.path().join(format!("{name}-v{version}"));
            Cache::write_stream(
                &path,
                &metadata,
                input.iter().cloned().map(Ok),
                reference,
                sort_memory,
                presorted,
            )?;
            assert_eq!(fs::read(&path)?, expected, "{name} version {version}");
            let cache = Cache::open(&path)?;
            assert_eq!(cache.identity(), reference);
            assert_eq!(cache.barcode_names(), ["AAA-1", "AAC-1", "ZZZ-1"]);
            assert_eq!(
                cache
                    .fragments()
                    .map(|row| row.to_owned())
                    .collect::<Vec<_>>(),
                sorted
            );
            for (id, name) in cache.barcode_names().iter().enumerate() {
                let actual = cache
                    .by_cell_id(id)
                    .map(|row| row.to_owned())
                    .collect::<Vec<_>>();
                let expected = sorted
                    .iter()
                    .filter(|row| &row.barcode == name)
                    .cloned()
                    .collect::<Vec<_>>();
                assert_eq!(actual, expected);
            }
            assert_eq!(cache.by_cell_id(usize::MAX).len(), 0);
            assert_eq!(cache.query("chr10", 1 << 33, 1 << 34)?.count(), 2);
        }
    }
    Ok(())
}

#[test]
fn empty_input_and_failures_leave_only_complete_caches() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let rows = example();
    let output = directory.path().join("cache");
    let metadata = metadata();

    let first = (0..19).map(|i| Ok(rows[i].clone()));
    let bad = first.chain([Err(Error::Invalid("invalid synthetic row".into()))]);
    let error = Cache::write_stream(&output, &metadata, bad, None, 1, false).err();
    assert!(error.is_some_and(|error| error.to_string().contains("invalid synthetic row")));
    assert_eq!(fs::read_dir(directory.path())?.count(), 0);

    let [lower_support, higher_support] =
        [rows[rows.len() - 2].clone(), rows[rows.len() - 3].clone()];
    assert!(
        Cache::write_stream(
            &output,
            &metadata,
            [Ok(higher_support), Ok(lower_support)],
            None,
            16,
            true,
        )
        .is_err()
    );
    assert_eq!(fs::read_dir(directory.path())?.count(), 0);

    assert!(Cache::write_stream(&output, &metadata, [], None, 0, false).is_err());
    Cache::write_stream(&output, &metadata, [], None, 16, false)?;
    let before = fs::read(&output)?;
    assert!(Cache::open(&output)?.is_empty());
    assert!(
        Cache::write_stream(
            &output,
            &metadata,
            rows.into_iter().map(Ok),
            None,
            16,
            false
        )
        .is_err()
    );
    assert_eq!(fs::read(&output)?, before);
    assert_eq!(fs::read_dir(directory.path())?.count(), 1);
    Ok(())
}

fn cli(directory: &Path, args: &[&str], success: bool) -> Result<()> {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(directory)
        .args(args)
        .output()?;
    assert_eq!(
        output.status.success(),
        success,
        "arguments {args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(())
}

#[test]
fn command_line_import_and_run_share_the_bounded_writer() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path();
    let unsorted = "chr1\t5\t8\tB\t4\nchr1\t0\t3\tA\t1\n";
    fs::write(path.join("fragments.tsv"), unsorted)?;
    fs::write(path.join("sizes.tsv"), "chr1\t10\n")?;
    fs::write(path.join("peaks.bed"), "chr1\t0\t10\n")?;
    let import = [
        "import-fragments",
        "--input",
        "fragments.tsv",
        "--output",
        "import.katac",
        "--sizes",
        "sizes.tsv",
        "--sample",
        "sample",
        "--library",
        "library",
        "--reference",
        "reference",
        "--coordinates",
        "tn5-adjusted",
        "--sort-memory",
        "1",
    ];
    cli(path, &[&import[..], &["--sorted"]].concat(), false)?;
    assert!(!path.join("import.katac").exists());
    cli(path, &import, true)?;
    cli(
        path,
        &[
            "run",
            "--fragments",
            "fragments.tsv",
            "--out",
            "run",
            "--sample",
            "sample",
            "--library",
            "library",
            "--reference",
            "reference",
            "--coordinates",
            "tn5-adjusted",
            "--sizes",
            "sizes.tsv",
            "--peaks",
            "peaks.bed",
            "--sort-memory",
            "1",
        ],
        true,
    )?;
    assert_eq!(
        fs::read(path.join("import.katac"))?,
        fs::read(path.join("run/fragments.katac"))?
    );
    Ok(())
}

#[test]
fn cumulative_scratch_quota_spans_cache_rows_postings_and_snapshots() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    fs::write(root.join("a.tsv"), "chr1\t1\t10\tA\t1\n").unwrap();
    let invoke = |budget: u64, args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args(["--max-temp-bytes", &budget.to_string()])
            .args(args)
            .output()
            .unwrap()
    };
    let import = [
        "import-fragments",
        "--input",
        "a.tsv",
        "--output",
        "a.katac",
        "--sorted",
        "--sample",
        "s",
        "--library",
        "l",
        "--reference",
        "r",
    ];
    for n in [0, 47, 48, 55] {
        let result = invoke(n, &import);
        assert!(!result.status.success());
        assert!(!root.join("a.katac").exists());
        assert_eq!(fs::read_dir(root).unwrap().count(), 1);
    }
    let result = invoke(56, &import);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let len = fs::metadata(root.join("a.katac")).unwrap().len();
    let read = ["validate", "--cache", "--input", "a.katac"];
    assert!(!invoke(len - 1, &read).status.success());
    assert!(invoke(len, &read).status.success());
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
#[test]
fn rss_guard_rejects_tiny_budgets_before_publication() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("data"), "chr1\t0\t1\tb\t1\n").unwrap();
    let invoke = |cap: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(dir.path())
            .args([
                "sort-fragments",
                "--input",
                "data",
                "--output",
                "result",
                "--max-rss-bytes",
                cap,
            ])
            .output()
            .unwrap()
    };
    let tiny = invoke("1");
    assert!(!tiny.status.success());
    assert!(String::from_utf8_lossy(&tiny.stderr).contains("peak RSS"));
    assert!(!dir.path().join("result").exists());
    assert!(invoke("2147483648").status.success());
}
