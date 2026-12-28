use std::{fmt::Write as _, fs, io::Write, path::Path, process::Command};

use flate2::{Compression, write::GzEncoder};

fn gzip(path: &Path, text: &str) {
    let mut file = GzEncoder::new(fs::File::create(path).unwrap(), Compression::default());
    file.write_all(text.as_bytes()).unwrap();
    file.finish().unwrap();
}

#[test]
fn fixed_nb_ql_matches_r_reference_and_marks_boundary_fit() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let counts = root.join("pseudobulk/counts");
    fs::create_dir_all(&counts).unwrap();
    fs::write(
        counts.join("peaks.bed"),
        "chr1\t0\t1\tsignal\nchr1\t1\t2\tboundary\n",
    )
    .unwrap();
    gzip(
        &counts.join("features.tsv.gz"),
        "signal\tsignal\tPeaks\nboundary\tboundary\tPeaks\n",
    );
    let mut ids = String::new();
    let mut groups = String::from("group_id\tsample_id\tcell_count\n");
    let mut samples = String::from("sample_id\tcondition\texposure\n");
    let mut matrix = String::from("%%MatrixMarket matrix coordinate integer general\n2 8 12\n");
    for (index, count) in [16, 24, 18, 22, 72, 88, 76, 84].into_iter().enumerate() {
        let i = index + 1;
        let condition = if i <= 4 { "A" } else { "B" };
        writeln!(ids, "g{i}").unwrap();
        writeln!(groups, "g{i}\ts{i}\t10").unwrap();
        writeln!(samples, "s{i}\t{condition}\t10").unwrap();
        writeln!(matrix, "1 {i} {count}").unwrap();
        if i > 4 {
            writeln!(matrix, "2 {i} 5").unwrap();
        }
    }
    gzip(&counts.join("barcodes.tsv.gz"), &ids);
    gzip(&counts.join("matrix.mtx.gz"), &matrix);
    fs::write(root.join("pseudobulk/groups.tsv"), groups).unwrap();
    fs::write(root.join("samples.tsv"), samples).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args([
            "differential",
            "--allow-legacy",
            "--input",
            "pseudobulk",
            "--metadata",
            "samples.tsv",
            "--contrast",
            "condition,B,A",
            "--method",
            "negative-binomial",
            "--dispersion",
            "0.1",
            "--exposure-column",
            "exposure",
            "--nb-test",
            "quasi-likelihood",
            "--out",
            "-",
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let result = String::from_utf8(output.stdout).unwrap();
    let mut rows = result.lines().skip(1);
    let fit: Vec<_> = rows.next().unwrap().split('\t').collect();
    let boundary: Vec<_> = rows.next().unwrap().split('\t').collect();
    assert_eq!(fit[0], "signal");
    assert_eq!(fit[6], "converged");
    assert_eq!(fit[7], "quasi-likelihood");
    assert_eq!(fit[9], "1");
    assert_eq!(fit[10], "16");
    let p = fit[4].parse::<f64>().unwrap();
    // R MASS deviance difference followed by pf(F, 1, 16, lower.tail=FALSE).
    assert!((p - 6.514_607_486_313_24e-5).abs() < 1e-10);
    assert!((fit[5].parse::<f64>().unwrap() - 2.0 * p).abs() < 1e-12);
    assert_eq!(boundary[0], "boundary");
    assert_eq!(boundary[4], "NA");
    assert_eq!(boundary[6], "boundary-all-zero-condition");
    assert!(rows.next().is_none());
}

#[test]
fn paired_ql_profiles_out_zero_donors_and_keeps_the_full_bh_family() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let input = root.join("pseudobulk");
    let counts = input.join("counts");
    fs::create_dir_all(&counts).unwrap();
    fs::write(
        counts.join("peaks.bed"),
        "chr1\t0\t1\tsparse\nchr1\t1\t2\tboundary\nchr1\t2\t3\tcontrol\n",
    )
    .unwrap();
    gzip(
        &counts.join("features.tsv.gz"),
        "sparse\tsparse\tPeaks\nboundary\tboundary\tPeaks\ncontrol\tcontrol\tPeaks\n",
    );
    let mut ids = String::new();
    let mut groups = String::from("group_id\tsample_id\tcell_count\n");
    let mut samples = String::from("sample_id\tcondition\tdonor_id\texposure\tz\n");
    let mut matrix = String::from("%%MatrixMarket matrix coordinate integer general\n3 8 17\n");
    for (i, (signal, exposure)) in [0, 0, 0, 5, 2, 18, 5, 23]
        .into_iter()
        .zip([900, 12, 80, 100, 120, 100, 130, 160])
        .enumerate()
    {
        let condition = if i % 2 == 0 { "A" } else { "B" };
        let donor = i / 2;
        let z = if donor == 0 { 2 } else { i % 2 };
        writeln!(ids, "g{}", i + 1).unwrap();
        writeln!(groups, "g{}\ts{i}\t10", i + 1).unwrap();
        writeln!(samples, "s{i}\t{condition}\td{donor}\t{exposure}\t{z}").unwrap();
        writeln!(matrix, "3 {} {exposure}", i + 1).unwrap();
        if signal > 0 {
            writeln!(matrix, "1 {} {signal}", i + 1).unwrap();
        }
        if condition == "B" {
            writeln!(matrix, "2 {} 5", i + 1).unwrap();
        }
    }
    gzip(&counts.join("barcodes.tsv.gz"), &ids);
    gzip(&counts.join("matrix.mtx.gz"), &matrix);
    fs::write(input.join("groups.tsv"), groups).unwrap();
    fs::write(root.join("samples.tsv"), samples).unwrap();
    let run = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args([
                "differential",
                "--allow-legacy",
                "--input",
                "pseudobulk",
                "--metadata",
                "samples.tsv",
                "--contrast",
                "condition,B,A",
                "--method",
                "negative-binomial",
                "--paired",
                "--dispersion",
                "0.1",
                "--exposure-column",
                "exposure",
                "--nb-test",
                "quasi-likelihood",
                "--out",
                "-",
            ])
            .args(extra)
            .output()
            .unwrap()
    };
    let output = run(&[]);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let result = String::from_utf8(output.stdout).unwrap();
    let mut rows = result.lines().skip(1);
    let fit: Vec<_> = rows.next().unwrap().split('\t').collect();
    let boundary: Vec<_> = rows.next().unwrap().split('\t').collect();
    assert_eq!(fit[0], "sparse");
    assert_eq!(fit[6], "converged");
    // MASS NB2 with a donor fixed intercept and fixed dispersion 0.1.
    // Donor d0 has two zeros and d1 has a single zero that remains in the fit.
    let expected = [
        (1, 2.726_160_938_378_781),
        (3, 16.786_581_220_703_283),
        (4, 0.001_541_425_150_383_802),
        (5, 0.004_624_275_451_151_406),
        (9, 1.011_198_426_488_074),
        (10, 12.0),
    ];
    for (index, expected) in expected {
        let actual = fit[index].parse::<f64>().unwrap();
        assert!(
            (actual - expected).abs() < 1e-7,
            "{index}: {actual} vs {expected}"
        );
    }
    assert_eq!(boundary[0], "boundary");
    assert_eq!(boundary[4], "NA");
    assert_eq!(boundary[6], "boundary-all-zero-condition");

    for (direction, expected) in [
        ("greater", 0.000_770_712_575_191_901),
        ("less", 0.999_229_287_424_808_1),
        ("two-sided", 0.001_541_425_150_383_802),
    ] {
        let outcome = run(&["--nb-alternative", direction]);
        assert!(
            outcome.status.success(),
            "{}",
            String::from_utf8_lossy(&outcome.stderr)
        );
        let rows = String::from_utf8(outcome.stdout).unwrap();
        let fit: Vec<_> = rows.lines().nth(1).unwrap().split('\t').collect();
        let p = fit[4].parse::<f64>().unwrap();
        let q = fit[5].parse::<f64>().unwrap();
        assert!(
            (p - expected).abs() < 1e-8,
            "{direction}: {p} vs {expected}"
        );
        let label = if direction == "two-sided" {
            "quasi-likelihood".to_owned()
        } else {
            format!("quasi-likelihood-{direction}")
        };
        for line in rows.lines().skip(1) {
            assert_eq!(line.split('\t').nth(7), Some(label.as_str()));
        }
        if direction == "greater" {
            assert!((q - 3.0 * expected).abs() < 1e-8);
        }
        let boundary: Vec<_> = rows.lines().nth(2).unwrap().split('\t').collect();
        assert_eq!(boundary[4], "NA");
    }

    // Globally z and condition are independent. After excluding d0, z encodes
    // the condition and the target contrast no longer has a unique estimate.
    let aliased = run(&["--covariate", "z"]);
    assert!(
        aliased.status.success(),
        "{}",
        String::from_utf8_lossy(&aliased.stderr)
    );
    let aliased = String::from_utf8(aliased.stdout).unwrap();
    let fit: Vec<_> = aliased.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(fit[0], "sparse");
    assert_eq!(fit[4], "NA");
    assert_eq!(fit[6], "nonestimable-contrast");
    assert_eq!(fit[10], "NA");
}

#[test]
fn moderated_two_sided_test_retains_the_family_and_is_symmetric() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let counts = root.join("pseudobulk/counts");
    fs::create_dir_all(&counts).unwrap();
    let mut peaks = String::new();
    let mut names = String::new();
    let mut matrix = String::from("%%MatrixMarket matrix coordinate integer general\n26 8 204\n");
    for i in 0..26 {
        writeln!(peaks, "chr1\t{i}\t{}\tp{i}", i + 1).unwrap();
        writeln!(names, "p{i}\tp{i}\tPeaks").unwrap();
        for j in 0..8 {
            if i == 25 && j < 4 {
                continue;
            }
            let k = match i {
                0 => [9, 10, 11, 12, 39, 40, 41, 42][j],
                1 => [39, 40, 41, 42, 9, 10, 11, 12][j],
                2 if j == 0 => 4000,
                _ => 10 + (i + j) % 4,
            };
            writeln!(matrix, "{} {} {k}", i + 1, j + 1).unwrap();
        }
    }
    fs::write(counts.join("peaks.bed"), &peaks).unwrap();
    gzip(&counts.join("features.tsv.gz"), &names);
    gzip(&counts.join("matrix.mtx.gz"), &matrix);
    let mut groups = String::from("group_id\tsample_id\tcell_count\n");
    let mut samples = String::from("sample_id\tcondition\texposure\n");
    let mut ids = String::new();
    for i in 0..8 {
        writeln!(ids, "g{i}").unwrap();
        writeln!(groups, "g{i}\ts{i}\t1").unwrap();
        writeln!(samples, "s{i}\t{}\t100", if i < 4 { "A" } else { "B" }).unwrap();
    }
    gzip(&counts.join("barcodes.tsv.gz"), &ids);
    fs::write(root.join("pseudobulk/groups.tsv"), groups).unwrap();
    fs::write(root.join("samples.tsv"), samples).unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args([
                "differential",
                "--allow-legacy",
                "--input",
                "pseudobulk",
                "--metadata",
                "samples.tsv",
                "--contrast",
                "condition,B,A",
                "--method",
                "negative-binomial",
                "--nb-test",
                "moderated-ql",
                "--exposure-column",
                "exposure",
                "--out",
                "-",
            ])
            .args(args)
            .output()
            .unwrap()
    };
    let out = run(&[]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = String::from_utf8(out.stdout).unwrap();
    let table: Vec<Vec<_>> = text
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(table.len(), 26);
    let val = |i: usize, j: usize| table[i][j].parse::<f64>().unwrap();
    assert!(val(0, 1) > 1.9 && val(1, 1) < -1.9);
    assert!((val(0, 4) / val(1, 4) - 1.0).abs() < 1e-8);
    assert!((val(0, 5) / val(0, 4) - 13.0).abs() < 1e-6);
    assert!(val(0, 10) > 6.0);
    assert_eq!(val(2, 10), 6.0);
    assert_eq!(table[25][4], "NA");
    assert_eq!(table[25][10], "NA");
    assert!(table.iter().all(|r| r[7] == "moderated-ql"));
    for invalid in [["--nb-alternative", "less"], ["--dispersion", "0.2"]] {
        assert!(!run(&invalid).status.success());
    }

    let groups_path = root.join("pseudobulk/groups.tsv");
    let stratified = fs::read_to_string(&groups_path)
        .unwrap()
        .lines()
        .enumerate()
        .map(|(i, line)| {
            let tag = if i == 0 { "cell_type" } else { "monocytes" };
            format!("{line}\t{tag}\n")
        })
        .collect::<String>();
    fs::write(&groups_path, &stratified).unwrap();
    let mut donors = String::from("sample_id\tcondition\texposure\tdonor_id\n");
    for i in 0..8 {
        writeln!(
            donors,
            "s{i}\t{}\t100\td{}",
            if i < 4 { "A" } else { "B" },
            i % 4
        )
        .unwrap();
    }
    fs::write(root.join("samples.tsv"), donors).unwrap();
    let summary = run(&["--paired", "--nb-null-summary"]);
    assert!(
        summary.status.success(),
        "{}",
        String::from_utf8_lossy(&summary.stderr)
    );
    let source: serde_json::Value = serde_json::from_slice(&summary.stdout).unwrap();
    assert_eq!(source["tested"], 26);
    let controls = |first: usize, n: usize, ties: bool| {
        let mut lines = String::new();
        for i in first..first + n {
            let mut record = source.clone();
            record["counts"] = format!("{i:064x}").into();
            record["donors"] = serde_json::json!(
                (0..4)
                    .map(|j| format!("{:064x}", 4 * i + j))
                    .collect::<Vec<_>>()
            );
            if !ties {
                record["simes"] = "1".into();
                record["mean_log_p"] = "0".into();
            }
            writeln!(lines, "{record}").unwrap();
        }
        lines
    };
    let bank = root.join("bank");
    let args = ["--paired", "--nb-null-reference", "bank"];
    fs::write(&bank, controls(0, 38, false)).unwrap();
    assert!(!run(&args).status.success());
    fs::write(&bank, controls(0, 39, false)).unwrap();
    let result = run(&args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let output = String::from_utf8(result.stdout).unwrap();
    let rows: Vec<_> = output
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(rows[0].len(), 13);
    assert_eq!(rows[0][7], "moderated-ql-gated");
    assert_eq!(rows[0][12], "0.05");
    assert!(rows[0][11].parse::<f64>().unwrap() < 0.05);
    assert_eq!(rows[0][5], "0.05");
    assert_eq!(rows[25][5], "NA");
    assert_eq!(rows[25][11], "NA");
    let mut multiple = args.to_vec();
    multiple.extend(["--nb-null-reference", "second"]);
    fs::write(root.join("second"), controls(39, 39, true)).unwrap();
    let tied = run(&multiple);
    assert!(tied.status.success());
    assert!(
        String::from_utf8(tied.stdout)
            .unwrap()
            .lines()
            .skip(1)
            .all(|l| l.ends_with("\t1"))
    );
    for option in ["--nb-donor-guard", "--nb-null-summary"] {
        let mut conflict = args.to_vec();
        conflict.push(option);
        assert!(!run(&conflict).status.success());
    }
    fs::write(&groups_path, stratified.replace("monocytes", "lymphocytes")).unwrap();
    let mismatched = run(&args);
    assert!(!mismatched.status.success() && mismatched.stdout.is_empty());
    assert!(String::from_utf8_lossy(&mismatched.stderr).contains("biological stratum"));
    fs::write(&groups_path, stratified).unwrap();
    let changed = peaks.replacen("chr1", "chr2", 1);
    fs::write(counts.join("peaks.bed"), changed).unwrap();
    let rejected = run(&args);
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("feature universe"));
    fs::write(counts.join("peaks.bed"), peaks).unwrap();
    let mut copied = source.clone();
    copied["counts"] = format!("{:064x}", 100).into();
    let mut relabeled = source.clone();
    relabeled["donors"] =
        serde_json::json!((500..504).map(|i| format!("{i:064x}")).collect::<Vec<_>>());
    let mut mismatch = source.clone();
    mismatch["contract"]["min_total"] = 123.into();
    for invalid in [copied, relabeled, mismatch] {
        fs::write(&bank, format!("{}{invalid}\n", controls(0, 39, false))).unwrap();
        let rejected = run(&args);
        assert!(!rejected.status.success() && rejected.stdout.is_empty());
    }
}
