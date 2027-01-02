use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

const HEADER: &str = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:100\n";
const A1: &str = "a\t99\tchr1\t11\t60\t2S8M\t=\t31\t32\tAACCGGTATA\tIIIIIIIIII\tCB:Z:BX-1\n";
const A2: &str =
    "a\t147\tchr1\t31\t60\t7M2D3M2S\t=\t11\t-32\tTTAATTCGCGTA\tIIIIIIIIIIII\tCB:Z:BX-1\n";

fn convert(root: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args(["fragments"])
        .args(args)
        .output()
        .unwrap()
}

fn success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn sam_auxiliary_arrays_preserve_barcodes_and_reject_a_missing_element() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let args = [
        "--input",
        "pair.sam",
        "--output",
        "fragments.tsv",
        "--clipping",
        "soft",
        "--tn5-shift",
    ];
    let first = A1.replace("CB:Z:", "XA:B:i\tCB:Z:");
    let second = A2.replace("CB:Z:", "XA:B:i,-3,7\tCB:Z:");
    let pair = format!("{HEADER}{first}{second}");
    fs::write(root.join("pair.sam"), &pair).unwrap();
    success(convert(root, &args));
    assert_eq!(
        fs::read_to_string(root.join("fragments.tsv")).unwrap(),
        "chr1\t12\t39\tBX-1\t1\n"
    );

    fs::write(root.join("pair.sam"), pair.replace("i,-3,7", "i,-3,7,")).unwrap();
    let result = convert(root, &["--input", "pair.sam", "--output", "invalid.tsv"]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("decode alignment record 2"));
    assert!(!root.join("invalid.tsv").exists());
}

#[test]
fn name_sorted_conversion_spills_duplicate_support_and_checks_order() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let mut grouped = HEADER.to_owned();
    let mut left = Vec::new();
    let mut right = Vec::new();
    for i in 0..40 {
        let name = format!("r{i:02}");
        let a = A1.replacen("a\t", &format!("{name}\t"), 1);
        let b = A2.replacen("a\t", &format!("{name}\t"), 1);
        grouped.push_str(&a);
        grouped.push_str(&b);
        left.push(a);
        right.push(b);
    }
    // A truly unmatched eligible record lies in an already completed group.
    let single = A1.replacen("a\t", "q\t", 1);
    grouped.insert_str(HEADER.len(), &single);
    fs::write(root.join("grouped.sam"), grouped).unwrap();
    fs::write(
        root.join("coordinate.sam"),
        format!("{HEADER}{single}{}{}", left.concat(), right.concat()),
    )
    .unwrap();

    success(convert(
        root,
        &[
            "--input",
            "grouped.sam",
            "--output",
            "grouped.tsv",
            "--alignment-report",
            "counts.tsv",
            "--name-sorted",
            "--max-pending-pairs",
            "1",
            "--alignment-sort-memory",
            "1",
            "--clipping",
            "soft",
            "--tn5-shift",
        ],
    ));
    success(convert(
        root,
        &[
            "--input",
            "coordinate.sam",
            "--output",
            "coordinate.tsv",
            "--clipping",
            "soft",
            "--tn5-shift",
        ],
    ));
    // POS11 minus 1 minus 2 soft bases, then +4. Reverse end is
    // 30 + 7 + 2D + 3 + 2 soft bases, then -5.
    assert_eq!(
        fs::read_to_string(root.join("grouped.tsv")).unwrap(),
        "chr1\t12\t39\tBX-1\t40\n"
    );
    assert_eq!(
        fs::read(root.join("grouped.tsv")).unwrap(),
        fs::read(root.join("coordinate.tsv")).unwrap()
    );
    let report = fs::read_to_string(root.join("counts.tsv")).unwrap();
    for counter in [
        "unmatched_records\t1\n",
        "accepted_pairs\t40\n",
        "unique_fragments\t1\n",
    ] {
        assert!(report.contains(counter), "{report}");
    }
    let failed = convert(
        root,
        &[
            "--input",
            "coordinate.sam",
            "--output",
            "bad.tsv",
            "--name-sorted",
        ],
    );
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("lexicographically sorted"));
    assert!(!root.join("bad.tsv").exists());
}

#[test]
fn filtered_mates_clear_pending_and_strict_barcodes_are_explicit() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let b1 = A1.replacen("a\t", "b\t", 1).replacen("\t60\t", "\t29\t", 1);
    let b2 = A2.replacen("a\t", "b\t", 1);
    let c1 = A1.replacen("a\t", "c\t", 1).replace("\tCB:Z:BX-1", "");
    let c2 = A2.replacen("a\t", "c\t", 1);
    let a2_low = A2.replacen("\t60\t", "\t29\t", 1);
    fs::write(
        root.join("reads.sam"),
        format!("{HEADER}{A1}{a2_low}{b1}{b2}{c1}{c2}"),
    )
    .unwrap();

    success(convert(
        root,
        &[
            "--input",
            "reads.sam",
            "--output",
            "legacy.tsv",
            "--max-pending-pairs",
            "1",
        ],
    ));
    assert_eq!(
        fs::read_to_string(root.join("legacy.tsv")).unwrap(),
        "chr1\t10\t42\tBX-1\t1\n"
    );

    success(convert(
        root,
        &[
            "--input",
            "reads.sam",
            "--output",
            "strict.tsv",
            "--max-pending-pairs",
            "1",
            "--mate-barcodes",
            "both",
            "--alignment-report",
            "strict-counts.tsv",
        ],
    ));
    assert!(fs::read(root.join("strict.tsv")).unwrap().is_empty());
    let report = fs::read_to_string(root.join("strict-counts.tsv")).unwrap();
    for counter in [
        "low_or_unavailable_mapq_records\t2\n",
        "pairs_with_filtered_mates\t2\n",
        "unmatched_records\t0\n",
        "missing_barcode_pairs\t1\n",
        "accepted_pairs\t0\n",
    ] {
        assert!(report.contains(counter), "{report}");
    }
}

#[test]
fn soft_projection_rejects_an_endpoint_outside_the_reference() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let left = A1.replacen("\t11\t", "\t2\t", 1);
    let right = A2.replace("=\t11\t", "=\t2\t");
    fs::write(root.join("reads.sam"), format!("{HEADER}{left}{right}")).unwrap();
    success(convert(
        root,
        &["--input", "reads.sam", "--output", "aligned.tsv"],
    ));
    assert_eq!(
        fs::read_to_string(root.join("aligned.tsv")).unwrap(),
        "chr1\t1\t42\tBX-1\t1\n"
    );
    success(convert(
        root,
        &[
            "--input",
            "reads.sam",
            "--output",
            "soft.tsv",
            "--clipping",
            "soft",
            "--alignment-report",
            "soft-counts.tsv",
        ],
    ));
    assert!(fs::read(root.join("soft.tsv")).unwrap().is_empty());
    assert!(
        fs::read_to_string(root.join("soft-counts.tsv"))
            .unwrap()
            .contains("clipping_filtered_pairs\t1\n")
    );
}

#[test]
fn five_prime_endpoints_and_geometry_are_independent() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let mut sam = HEADER.to_owned();
    for (i, (f, r, len)) in [(11, 17, 10), (11, 13, 20), (14, 11, 10), (31, 11, 10)]
        .into_iter()
        .enumerate()
    {
        sam.push_str(&format!("r{i}\t99\tchr1\t{f}\t60\t{len}M\t=\t{r}\t0\t*\t*\tCB:Z:B{i}\nr{i}\t147\tchr1\t{r}\t60\t10M\t=\t{f}\t0\t*\t*\tCB:Z:B{i}\n"));
    }
    fs::write(root.join("pairs.sam"), sam).unwrap();
    for (mode, n) in [
        ("ordered", 1),
        ("disjoint", 0),
        ("containment", 2),
        ("dovetail", 3),
    ] {
        let report = format!("{mode}.tsv");
        success(convert(
            root,
            &[
                "--input",
                "pairs.sam",
                "--output",
                mode,
                "--pair-geometry",
                mode,
                "--alignment-report",
                &report,
            ],
        ));
        let text = fs::read_to_string(root.join(mode)).unwrap();
        assert_eq!(text.lines().count(), n, "{text}");
        if n >= 2 {
            assert!(text.contains("chr1\t10\t22\tB1\t1"));
        }
        let metrics = fs::read_to_string(root.join(report)).unwrap();
        assert!(metrics.contains("outward_filtered_pairs\t1"));
        if mode == "ordered" {
            assert!(
                metrics.contains("containment_filtered_pairs\t1")
                    && metrics.contains("dovetail_filtered_pairs\t1")
            );
        }
    }
}

#[test]
fn query_grouped_kira_bam_fixmate_output_preserves_atac_cut_geometry() {
    use kira_bam::{cli::FixmateArgs, fixmate};
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let source = root.join("name.sam");
    let mut sam = format!("{HEADER}{A1}{A2}");
    for (i, (f, r, n)) in [(11, 17, 10), (11, 13, 20), (31, 11, 10)]
        .into_iter()
        .enumerate()
    {
        sam.push_str(&format!("b{i}\t99\tchr1\t{f}\t60\t{n}M\t=\t{r}\t0\t*\t*\tCB:Z:B{i}\nb{i}\t147\tchr1\t{r}\t60\t10M\t=\t{f}\t0\t*\t*\tCB:Z:B{i}\n"));
    }
    fs::write(&source, sam).unwrap();
    fixmate::run(FixmateArgs {
        input: source,
        output: root.join("fixed.bam"),
        remove_unpaired: false,
        add_mc_ms: true,
        recompute_cigar: false,
        threads: 1,
        uncompressed: false,
        no_pg: true,
        reference: None,
        assume_query_grouped: false,
    })
    .unwrap();
    for (geometry, count) in [("disjoint", 1), ("ordered", 2), ("containment", 3)] {
        let mut rows = Vec::new();
        for input in ["name.sam", "fixed.bam"] {
            let file = format!("{geometry}-{input}.tsv");
            success(convert(
                root,
                &[
                    "--input",
                    input,
                    "--output",
                    &file,
                    "--pair-geometry",
                    geometry,
                ],
            ));
            rows.push(fs::read_to_string(root.join(file)).unwrap());
        }
        assert_eq!(rows[0], rows[1]);
        assert_eq!(rows[0].lines().count(), count, "{geometry}");
    }
}

#[test]
fn proper_pair_flags_are_an_optional_filter_after_mate_geometry() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let mut sam = HEADER.to_owned();
    for (name, left, right, forward, reverse) in [
        ("A", 99, 147, 11, 31),
        ("B", 99, 145, 11, 31),
        ("C", 97, 145, 11, 31),
        ("D", 99, 147, 31, 11),
    ] {
        sam.push_str(&format!(
            "{name}\t{left}\tchr1\t{forward}\t60\t10M\t=\t{reverse}\t0\t*\t*\tCB:Z:{name}\n"
        ));
        sam.push_str(&format!(
            "{name}\t{right}\tchr1\t{reverse}\t60\t10M\t=\t{forward}\t0\t*\t*\tCB:Z:{name}\n"
        ));
    }
    fs::write(root.join("pairs.sam"), sam).unwrap();
    let baseline = &[
        "--input",
        "pairs.sam",
        "--output",
        "baseline.tsv",
        "--alignment-report",
        "baseline.report",
    ];
    success(convert(root, baseline));
    assert_eq!(
        fs::read_to_string(root.join("baseline.tsv")).unwrap(),
        "chr1\t10\t40\tA\t1\nchr1\t10\t40\tB\t1\nchr1\t10\t40\tC\t1\n",
    );
    assert!(
        fs::read_to_string(root.join("baseline.report"))
            .unwrap()
            .contains("proper_pair_flag_filtered_pairs\t0\n")
    );
    for (index, ordering) in [None, Some("--name-sorted")].into_iter().enumerate() {
        let output = format!("required-{index}.tsv");
        let report = format!("required-{index}.report");
        let mut args = vec![
            "--input",
            "pairs.sam",
            "--output",
            &output,
            "--require-proper-pair",
            "--alignment-report",
            &report,
        ];
        args.extend(ordering);
        success(convert(root, &args));
        assert_eq!(
            fs::read_to_string(root.join(output)).unwrap(),
            "chr1\t10\t40\tA\t1\n",
        );
        let report = fs::read_to_string(root.join(report)).unwrap();
        assert!(report.contains("proper_pair_flag_filtered_pairs\t2\n"));
        assert!(report.contains("outward_filtered_pairs\t1\n"));
        assert!(report.contains("accepted_pairs\t1\n"));
    }
}

#[test]
fn encode_sam_from_stdin_fits_a_small_main_stack() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/encode/atac.sam");
    let dir = tempfile::tempdir().unwrap();
    let cli = || {
        let exe = env!("CARGO_BIN_EXE_kira-atac");
        #[cfg(unix)]
        {
            // Match the default MSVC executable stack on Unix.
            let mut command = Command::new("/bin/sh");
            command.args(["-c", r#"ulimit -s 1024 && exec "$@""#, "sh", exe]);
            command
        }
        #[cfg(not(unix))]
        {
            Command::new(exe)
        }
    };
    success(
        cli()
            .current_dir(dir.path())
            .args([
                "fragments",
                "--input",
                "-",
                "--output",
                "fragments.tsv",
                "--bulk-barcode",
                "bulk",
                "--pair-geometry",
                "ordered",
                "--tn5-shift",
            ])
            .stdin(fs::File::open(input).unwrap())
            .output()
            .unwrap(),
    );
    assert_eq!(
        fs::read_to_string(dir.path().join("fragments.tsv")).unwrap(),
        "chr1\t10417\t10594\tbulk\t1\nchr1\t49884\t50513\tbulk\t2\nchr1\t181311\t181506\tbulk\t1\n"
    );
    let validation = cli()
        .current_dir(dir.path())
        .args(["validate", "--input", "fragments.tsv"])
        .output()
        .unwrap();
    assert!(validation.status.success(), "{validation:?}");
    assert_eq!(validation.stdout, b"valid fragment rows\t3\n");
}

#[test]
fn encode_atac_preserves_fragment_coordinates_and_marked_support_across_formats() {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/encode");
    for extension in ["sam", "bam", "cram"] {
        let input = fixtures.join(format!("atac.{extension}"));
        let reader = kira_bam::BamReader::open(&input).unwrap();
        let dictionary = reader.header().reference_sequences();
        assert_eq!(dictionary.len(), 1);
        let (name, sequence) = dictionary.first().unwrap();
        assert_eq!(std::str::from_utf8(name.as_ref()).unwrap(), "chr1");
        assert_eq!(sequence.length().get(), 248_956_422);

        for exclude in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let mut args = vec![
                "--input",
                input.to_str().unwrap(),
                "--output",
                "-",
                "--bulk-barcode",
                "bulk",
                "--pair-geometry",
                "ordered",
                "--tn5-shift",
                "--alignment-report",
                "metrics.tsv",
            ];
            if exclude {
                args.push("--exclude-marked-duplicates");
            }
            let output = convert(dir.path(), &args);
            assert!(output.status.success(), "{extension}: {output:?}");
            let support = if exclude { 1 } else { 2 };
            let expected = format!(
                "chr1\t10417\t10594\tbulk\t1\nchr1\t49884\t50513\tbulk\t{support}\nchr1\t181311\t181506\tbulk\t1\n"
            );
            assert_eq!(
                output.stdout,
                expected.as_bytes(),
                "{extension}, exclude={exclude}"
            );
            let report = fs::read_to_string(dir.path().join("metrics.tsv")).unwrap();
            for (metric, count) in [
                ("records", 8),
                ("accepted_pairs", 2 + support),
                ("unique_fragments", 3),
                ("duplicate_flagged_pairs", 1),
                ("duplicate_excluded_pairs", i32::from(exclude)),
            ] {
                let expected = format!("{metric}\t{count}");
                assert!(
                    report.lines().any(|row| row == expected),
                    "{extension}: {report}"
                );
            }
        }
    }
}
