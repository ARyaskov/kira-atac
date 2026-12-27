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
