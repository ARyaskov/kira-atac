use std::{
    fmt::Write as _,
    fs,
    path::Path,
    process::{Command, Output},
};

fn cli(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .args(args)
        .output()
        .unwrap()
}

fn success(args: &[&str]) -> Output {
    let result = cli(args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    result
}

fn path(path: &Path) -> &str {
    path.to_str().unwrap()
}

fn cell_matrix(root: &Path, cells: &[(&str, &[usize])]) {
    let n = cells[0].1.len();
    let mut fragments = String::new();
    let mut peaks = String::new();
    for feature in 0..n {
        let start = feature * 10_000;
        writeln!(peaks, "chr1\t{start}\t{}\tpeak{feature}", start + 10_000).unwrap();
    }
    for &(cell, counts) in cells {
        assert_eq!(counts.len(), n);
        for (feature, &count) in counts.iter().enumerate() {
            assert!(count < 10_000);
            for offset in 0..count {
                let start = feature * 10_000 + offset;
                writeln!(fragments, "chr1\t{start}\t{}\t{cell}\t1", start + 1).unwrap();
            }
        }
    }
    fs::write(root.join("peaks.bed"), peaks).unwrap();
    fs::write(root.join("fragments.tsv"), fragments).unwrap();
    success(&[
        "import-fragments",
        "--input",
        path(&root.join("fragments.tsv")),
        "--out",
        path(&root.join("fragments.katac")),
        "--sample",
        "sample",
        "--library",
        "library",
        "--reference",
        "test-reference",
    ]);
    success(&[
        "matrix",
        "--input",
        path(&root.join("fragments.katac")),
        "--type",
        "peaks",
        "--features",
        path(&root.join("peaks.bed")),
        "--counting",
        "fragment",
        "--out",
        path(&root.join("cells")),
    ]);
}

#[test]
fn rejects_an_apparent_treatment_effect_caused_by_min_cells_dropping_different_strata() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    let (mut metadata, mut samples) = (
        String::from("barcode\tsample_id\tcell_type\n"),
        String::from("sample_id\tcondition\n"),
    );
    let mut cells = Vec::new();
    for sample in 0..4 {
        let treated = sample < 2;
        let condition = if treated { "treated" } else { "control" };
        writeln!(samples, "s{sample}\t{condition}").unwrap();
        for (kind, profile) in [("B", [8, 2]), ("T", [2, 8])] {
            for cell in 0..if treated == (kind == "B") { 2 } else { 1 } {
                let barcode = format!("s{sample}{kind}{cell}");
                writeln!(metadata, "{barcode}\ts{sample}\t{kind}").unwrap();
                cells.push((barcode, profile));
            }
        }
    }
    cell_matrix(
        root,
        &cells
            .iter()
            .map(|(id, counts)| (id.as_str(), counts.as_slice()))
            .collect::<Vec<_>>(),
    );
    fs::write(root.join("cells.tsv"), metadata).unwrap();
    fs::write(root.join("samples.tsv"), samples).unwrap();
    for (out, minimum) in [("sparse", "2"), ("complete", "1")] {
        success(&[
            "pseudobulk",
            "--multiplexed",
            "--input",
            path(&root.join("cells")),
            "--metadata",
            path(&root.join("cells.tsv")),
            "--group-by",
            "cell_type",
            "--min-cells",
            minimum,
            "--out",
            path(&root.join(out)),
        ]);
    }
    let sparse = root.join("sparse");
    let complete = root.join("complete");
    let samples = root.join("samples.tsv");
    let output = root.join("result.tsv");
    let design = root.join("design.tsv");
    let counts = root.join("selected-counts");
    let run = |source: &Path, args: &[&str]| {
        let mut command = vec![
            "differential",
            "--input",
            path(source),
            "--metadata",
            path(&samples),
            "--contrast",
            "condition,treated,control",
            "--out",
            path(&output),
        ];
        command.extend(args);
        cli(&command)
    };
    let mixed = run(&sparse, &[]);
    assert!(!mixed.status.success());
    assert!(String::from_utf8_lossy(&mixed.stderr).contains("mixes strata in cell_type"));
    assert!(!output.exists());
    let no_control = run(&sparse, &["--stratum", "cell_type=B"]);
    assert!(!no_control.status.success());
    assert!(String::from_utf8_lossy(&no_control.stderr).contains("2 treated and 0 control"));
    let same_population = run(
        &complete,
        &[
            "--stratum",
            "cell_type=B",
            "--design-out",
            path(&design),
            "--counts-out",
            path(&counts),
        ],
    );
    assert!(
        same_population.status.success(),
        "{}",
        String::from_utf8_lossy(&same_population.stderr)
    );
    assert!(
        String::from_utf8_lossy(&same_population.stderr)
            .contains("Minimum attainable permutation p-value: 0.3333333333333333")
    );
    let record = fs::read_to_string(design).unwrap();
    assert_eq!(record.lines().count(), 5);
    assert!(record.lines().skip(1).all(|row| row.ends_with("\tB")));
    assert!(counts.join("matrix.mtx.gz").is_file());
    let data = fs::read_to_string(output).unwrap();
    for line in data.lines().skip(1) {
        let fields: Vec<_> = line.split('\t').collect();
        assert_eq!(fields[6].parse::<f64>().unwrap(), 1.0);
        assert!(fields[5].parse::<f64>().unwrap().abs() < 1e-12);
    }
}

#[test]
fn paired_batch_and_covariate_design_matches_r_mass_reference() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    let y = [61, 114, 43, 81, 71, 124, 154, 251, 182, 296, 138, 247];
    let batch = [0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0];
    let numeric = [0, 1, 1, 2, 2, 1, 2, 4, 4, 5, 5, 3];
    let exposure = [100, 110, 80, 95, 110, 120, 98, 105, 120, 125, 105, 115];
    let counts: Vec<_> = (0..y.len())
        .map(|i| (format!("c{i}"), [y[i], exposure[i], usize::from(i == 0)]))
        .collect();
    cell_matrix(
        root,
        &counts
            .iter()
            .map(|(id, counts)| (id.as_str(), counts.as_slice()))
            .collect::<Vec<_>>(),
    );
    let mut meta = String::from("barcode\tsample_id\n");
    let mut samples =
        String::from("sample_id\tcondition\tdonor_id\tbatch\tz\texposure\tconfound\n");
    for i in (0..y.len()).rev() {
        let condition = if i % 2 == 1 { "treated" } else { "control" };
        writeln!(meta, "c{i}\ts{i}").unwrap();
        writeln!(
            samples,
            "s{i}\t{condition}\td{}\tb{}\t{}\t{}\t{}",
            i / 2,
            batch[i],
            numeric[i],
            exposure[i],
            i % 2
        )
        .unwrap();
    }
    fs::write(root.join("cells.tsv"), meta).unwrap();
    fs::write(root.join("samples.tsv"), samples).unwrap();
    success(&[
        "pseudobulk",
        "--multiplexed",
        "--input",
        path(&root.join("cells")),
        "--metadata",
        path(&root.join("cells.tsv")),
        "--out",
        path(&root.join("pseudobulk")),
    ]);
    let pb = root.join("pseudobulk");
    let sample_file = root.join("samples.tsv");
    let result = root.join("result.tsv");
    let base = [
        "differential",
        "--input",
        path(&pb),
        "--metadata",
        path(&sample_file),
        "--contrast",
        "condition,treated,control",
        "--out",
        path(&result),
        "--method",
        "negative-binomial",
        "--exposure-column",
        "exposure",
        "--min-nonzero-samples",
        "2",
    ];
    let unpaired = cli(&base);
    assert!(!unpaired.status.success());
    assert!(String::from_utf8_lossy(&unpaired.stderr).contains("has repeated samples"));
    assert!(!result.exists());
    let rank_deficient = cli(&[base.as_slice(), &["--paired", "--covariate", "confound"]].concat());
    assert!(!rank_deficient.status.success());
    assert!(String::from_utf8_lossy(&rank_deficient.stderr).contains("design is rank deficient"));
    success(
        &[
            base.as_slice(),
            &["--paired", "--covariate", "z", "--dispersion", "0.1"],
        ]
        .concat(),
    );
    let data = fs::read_to_string(&result).unwrap();
    let lines: Vec<_> = data
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0][0], "peak0");
    assert_eq!(lines[1][0], "peak1");
    let get = |row: &[&str], index: usize| row[index].parse::<f64>().unwrap();
    assert_eq!(lines[0][6], "converged");
    // MASS 7.3-66: glm(y ~ donor + batch + z + treated + offset(log(exposure)),
    // family = negative.binomial(10)). Nested model drops treated.
    assert!((get(&lines[0], 1) - 0.681_865_094_473_693_8).abs() < 1e-7);
    assert!((get(&lines[0], 3) - 5.761_545_070_338_692).abs() < 1e-7);
    assert!((get(&lines[0], 4) - 0.016_380_661_247_609_69).abs() < 1e-9);
    assert!((get(&lines[0], 5) - 2.0 * get(&lines[0], 4)).abs() < 1e-9);
    // The second response equals the supplied exposure exactly under both models.
    assert!(get(&lines[1], 1).abs() < 1e-8);
    assert!((get(&lines[1], 4) - 1.0).abs() < 1e-6);

    let auto = root.join("estimated.tsv");
    let auto_base: Vec<_> = base
        .iter()
        .map(|&argument| {
            if argument == path(&result) {
                path(&auto)
            } else {
                argument
            }
        })
        .collect();
    success(&[auto_base.as_slice(), &["--paired", "--covariate", "z"]].concat());
    let data = fs::read_to_string(auto).unwrap();
    for line in data.lines().skip(1) {
        let row = line.split('\t').collect::<Vec<_>>();
        assert!(get(&row, 2) > 0.0);
        assert!(get(&row, 4).is_finite());
    }
}
