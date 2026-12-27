use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
use std::{
    collections::HashMap,
    fs::{self, File},
    io::{Read, Write},
    path::Path,
    process::{Command, Output},
};

fn workflow(root: &Path, options: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args([
            "run",
            "--fragments",
            "fragments.tsv",
            "--peaks",
            "peaks.bed",
            "--sizes",
            "sizes.tsv",
            "--out",
            "out",
            "--sample",
            "s",
            "--library",
            "l",
            "--reference",
            "r",
        ])
        .args(options)
        .output()
        .unwrap()
}

fn assert_success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn gzip_text(path: &Path) -> String {
    let mut result = String::new();
    MultiGzDecoder::new(File::open(path).unwrap())
        .read_to_string(&mut result)
        .unwrap();
    result
}

fn write_inputs(root: &Path, fragments: impl AsRef<[u8]>) {
    fs::write(root.join("fragments.tsv"), fragments).unwrap();
    fs::write(root.join("sizes.tsv"), "chr1\t1000\nchrM\t1000\n").unwrap();
    fs::write(root.join("peaks.bed"), "chr1\t0\t100\tpeak\n").unwrap();
}

#[test]
fn callset_qc_and_doublet_exclusion_keep_distinct_denominators() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    write_inputs(
        root,
        concat!(
            "chr1\t0\t10\tA-1\t4\n",
            "chr1\t100\t110\tA-1\t1\n",
            "chr1\t0\t10\tB-1\t1\n",
            "chr1\t110\t290\tB-1\t1\n",
            "chrM\t11\t20\tB-1\t1\n",
            "chr1\t0\t10\tC-1\t1\n",
            "chr1\t1\t8\tC-1\t1\n",
            "chr1\t0\t10\tA-2\t1\n",
        ),
    );
    let mut called = GzEncoder::new(
        File::create(root.join("selected.tsv.gz")).unwrap(),
        Compression::default(),
    );
    called.write_all(b"C-1\nB-1\nA-1\nD-1\n").unwrap();
    called.finish().unwrap();
    fs::write(root.join("doublets.tsv"), "C-1\n").unwrap();
    fs::write(root.join("blacklist.bed"), "chr1\t110\t290\n").unwrap();
    assert_success(workflow(
        root,
        &[
            "--cell-barcodes",
            "selected.tsv.gz",
            "--doublet-barcodes",
            "doublets.tsv",
            "--exclude-doublets",
            "--min-frip",
            "0.5",
            "--mitochondrial-contigs",
            "chrM",
            "--max-mitochondrial-fraction",
            "0.25",
            "--blacklist",
            "blacklist.bed",
            "--max-blacklist-fraction",
            "0.25",
            "--max-nucleosome-signal",
            "0.25",
        ],
    ));
    let output = root.join("out");
    assert_eq!(gzip_text(&output.join("matrix/barcodes.tsv.gz")), "A-1\n");
    assert!(gzip_text(&output.join("matrix/matrix.mtx.gz")).ends_with("1 1 1\n1 1 1\n"));
    let decisions = fs::read_to_string(output.join("qc/barcode_decisions.tsv")).unwrap();
    assert!(decisions.contains("A-1\ttrue\ttrue\tfalse\tNA\tNA\tNA\tNA\tNA\n"));
    assert!(
        decisions.contains("A-2\tfalse\tfalse\tfalse\tNA\tNA\tNA\tNA\tnot_in_called_barcodes\n")
    );
    assert!(decisions.contains(concat!(
        "B-1\ttrue\tfalse\tfalse\tNA\tNA\tNA\tNA\t",
        "below_minimum_frip;above_maximum_blacklist_fraction;",
        "above_maximum_mitochondrial_fraction;above_maximum_nucleosome_signal\n"
    )));
    assert!(
        decisions
            .contains("C-1\ttrue\tfalse\ttrue\texternal_list\tNA\tNA\tNA\tpotential_doublet\n")
    );
    let summary = fs::read_to_string(output.join("qc/cell_selection.json")).unwrap();
    for record in [
        "\"observed_barcodes\": 4,",
        "\"called_cells\": 3,",
        "\"retained_barcodes\": 1,",
        "\"unmatched_called_barcodes\": 1,",
    ] {
        assert!(summary.contains(record), "{summary}");
    }
}

#[test]
fn empirical_calls_use_depth_matched_controls_conservative_ties_and_by() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let mut fragments = String::new();
    let mut background = String::new();
    for index in 0..256 {
        let barcode = format!("background-{index:03}");
        background.push_str(&format!("{barcode}\n"));
        for start in 100..108 {
            fragments.push_str(&format!("chr1\t{start}\t{}\t{barcode}\t1\n", start + 10));
        }
    }
    for (barcode, start, depth) in [
        ("signal", 0, 8),
        ("tie", 100, 8),
        ("unmatched", 0, 2),
        ("deeper-control", 0, 16),
    ] {
        for start in start..start + depth {
            fragments.push_str(&format!("chr1\t{start}\t{}\t{barcode}\t1\n", start + 10));
        }
    }
    background.push_str("deeper-control\n");
    write_inputs(root, &fragments);
    fs::write(root.join("background.tsv"), background).unwrap();
    assert_success(workflow(root, &["--background-barcodes", "background.tsv"]));
    assert_eq!(
        gzip_text(&root.join("out/matrix/barcodes.tsv.gz")),
        "signal\n"
    );
    let decisions = fs::read_to_string(root.join("out/qc/barcode_decisions.tsv")).unwrap();
    let records: HashMap<_, _> = decisions
        .lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            (fields[0], fields)
        })
        .collect();
    let signal = &records["signal"];
    assert_eq!(&signal[1..6], &["true", "true", "NA", "NA", "256"]);
    let expected_p = 1.0 / 257.0;
    let expected_q = expected_p * 3.0 * (1.0 + 0.5 + 1.0 / 3.0);
    assert!((signal[6].parse::<f64>().unwrap() - expected_p).abs() < 1.0e-15);
    assert!((signal[7].parse::<f64>().unwrap() - expected_q).abs() < 1.0e-15);
    assert_eq!(
        &records["tie"][6..],
        &["1", "1", "below_cell_call_significance"]
    );
    assert_eq!(
        &records["unmatched"][1..],
        &[
            "NA",
            "false",
            "NA",
            "NA",
            "0",
            "NA",
            "NA",
            "unavailable_depth_matched_background"
        ]
    );
    assert_eq!(records["deeper-control"][8], "known_background_barcode");
}

#[test]
fn no_calling_policy_keeps_high_depth_flags_without_claiming_cell_identity() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    write_inputs(
        root,
        "chr1\t0\t10\tA\t1\nchr1\t1\t11\tA\t1\nchr1\t0\t10\tB\t1\n",
    );
    assert_success(workflow(root, &["--flag-doublets-above-fragments", "1"]));
    assert_eq!(
        gzip_text(&root.join("out/matrix/barcodes.tsv.gz")),
        "A\nB\n"
    );
    let decisions = fs::read_to_string(root.join("out/qc/barcode_decisions.tsv")).unwrap();
    assert!(decisions.contains("A\tNA\ttrue\ttrue\thigh_fragment_depth\tNA\tNA\tNA\tNA\n"));
    assert!(decisions.contains("B\tNA\ttrue\tfalse\tNA\tNA\tNA\tNA\tNA\n"));
    let summary = fs::read_to_string(root.join("out/qc/cell_selection.json")).unwrap();
    assert!(summary.contains("\"called_cells\": null,"));
}

#[test]
fn explicit_callset_with_no_barcode_match_cannot_publish_a_matrix() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    write_inputs(root, "chr1\t0\t10\tA-1\t1\n");
    fs::write(root.join("selected.tsv"), "A-2\n").unwrap();
    let output = workflow(root, &["--cell-barcodes", "selected.tsv"]);
    assert!(!output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stderr)
            .contains("no externally called barcodes were observed")
    );
    assert!(!root.join("out").exists());
}

#[test]
fn depth_matching_reports_the_by_floor_and_rejects_unmatched_depths() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let mut fragments = String::new();
    let mut background = String::new();
    for (barcode, start, depth) in [
        ("background-a", 100, 8),
        ("background-b", 100, 8),
        ("matched", 0, 8),
        ("unmatched", 0, 15),
    ] {
        for position in start..start + depth {
            fragments.push_str(&format!(
                "chr1\t{position}\t{}\t{barcode}\t1\n",
                position + 1
            ));
        }
        if barcode.starts_with("background") {
            background.push_str(&format!("{barcode}\n"));
        }
    }
    write_inputs(root, fragments);
    fs::write(root.join("background.tsv"), background).unwrap();
    let result = workflow(
        root,
        &[
            "--background-barcodes",
            "background.tsv",
            "--cell-call-exact-depth",
        ],
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(String::from_utf8_lossy(&result.stderr).contains("cannot reach q <= 0.05"));
    let report = root.join("out/qc");
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(report.join("cell_selection.json")).unwrap()).unwrap();
    // Two hypotheses and only one testable candidate. The exact-depth p-value
    // floor is 1/3 and its BY multiplier at rank one is 2 * H_2 = 3.
    assert_eq!(summary["cell_call_minimum_attainable_q"], 1.0);
    assert_eq!(summary["cell_call_exact_depth"], true);
    let decisions = fs::read_to_string(report.join("barcode_decisions.tsv")).unwrap();
    assert!(
        decisions.contains(
            "unmatched\tNA\tfalse\tNA\tNA\t0\tNA\tNA\tunavailable_depth_matched_background"
        )
    );
    assert!(decisions.contains(
        "matched\tfalse\tfalse\tNA\tNA\t2\t0.3333333333333333\t1\tbelow_cell_call_significance"
    ));
}

#[test]
fn beta_binomial_diagnostic_reports_factorial_moments_without_changing_ranks() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let mut fragments = String::new();
    for (barcode, in_peaks) in [("a", 0), ("b", 1), ("c", 3), ("d", 4), ("candidate", 4)] {
        for i in 0..4 {
            let start = if i < in_peaks { i } else { 100 + i };
            fragments.push_str(&format!("chr1\t{start}\t{}\t{barcode}\t1\n", start + 1));
        }
    }
    write_inputs(root, fragments);
    fs::write(root.join("background.tsv"), "a\nb\nc\nd\n").unwrap();
    assert_success(workflow(
        root,
        &[
            "--background-barcodes",
            "background.tsv",
            "--cell-call-exact-depth",
            "--cell-call-beta-binomial-diagnostics",
            "--cell-call-max-q",
            "1",
        ],
    ));
    let qc = root.join("out/qc");
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(qc.join("cell_selection.json")).unwrap()).unwrap();
    let fit = &summary["background_beta_binomial_moments"];
    for (name, value) in [
        ("mean", 0.5),
        ("second_moment", 0.375),
        ("rho", 0.5),
        ("alpha", 0.5),
        ("beta", 0.5),
    ] {
        assert_eq!(fit[name], value);
    }
    assert_eq!(fit["usable_controls"], 4);
    let decisions = fs::read_to_string(qc.join("barcode_decisions.tsv")).unwrap();
    assert!(decisions.contains("candidate\ttrue\ttrue\tNA\tNA\t4\t0.4\t0.4\tNA"));
}

#[test]
fn streaming_calls_agree_with_indexed_workflow() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    write_inputs(
        root,
        "chr1\t100\t110\tC\t4\nchr1\t2\t10\tA\t2\nchr1\t90\t101\tB\t1\nchr1\t4\t11\tA\t3\n",
    );
    fs::write(root.join("peaks.bed"), "chr1\t0\t100\ta\nchr1\t3\t20\tb\n").unwrap();
    fs::write(root.join("controls"), "C\n").unwrap();
    let args = [
        "--background-barcodes",
        "controls",
        "--cell-call-exact-depth",
    ];
    assert_success(workflow(root, &args));
    let run = |dest: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args([
                "call-cells",
                "--input",
                "fragments.tsv",
                "--peaks",
                "peaks.bed",
                "--sizes",
                "sizes.tsv",
                "--out",
                dest,
            ])
            .args(args)
            .output()
            .unwrap()
    };
    assert_success(run("fast"));
    for name in ["barcode_decisions.tsv", "filtering_reasons.tsv"] {
        assert_eq!(
            fs::read(root.join("fast/qc").join(name)).unwrap(),
            fs::read(root.join("out/qc").join(name)).unwrap()
        );
    }
    assert_eq!(
        fs::read_to_string(root.join("fast/qc/cells.tsv")).unwrap(),
        "barcode\tfragments\tfragments_in_peaks\nA\t2\t2\nB\t1\t1\nC\t1\t0\n"
    );
    assert!(!root.join("fast/fragments.katac").exists());
    fs::write(root.join("fragments.tsv"), "chr1\t1\t1001\tA\t1\n").unwrap();
    assert!(!run("bad").status.success());
    assert!(!root.join("bad").exists());
}

#[test]
fn perfect_background_ties_can_make_the_nominal_floor_unreachable() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let mut records = String::new();
    let mut background = String::new();
    for i in 0..99 {
        records.push_str(&format!("chr1\t1\t3\tbg{i}\t1\n"));
        background.push_str(&format!("bg{i}\n"));
    }
    records.push_str("chr1\t1\t3\tcandidate\t1\n");
    write_inputs(root, records);
    fs::write(root.join("controls"), background).unwrap();
    let outcome = workflow(root, &["--background-barcodes", "controls"]);
    assert!(outcome.status.success());
    assert!(String::from_utf8_lossy(&outcome.stderr).contains("At most 0 could pass"));
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(root.join("out/qc/cell_selection.json")).unwrap())
            .unwrap();
    assert_eq!(report["cell_call_minimum_attainable_q"], 0.01);
    assert_eq!(report["cell_call_testable_barcodes"], 1);
    assert_eq!(report["cell_call_optimistic_upper_bound"], 0);
    assert_eq!(report["called_cells"], 0);
}

#[test]
fn exploratory_split_matches_fragment_counts_and_workflow_without_p_values() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    fs::write(root.join("sizes.tsv"), "chr1\t5000\n").unwrap();
    fs::write(root.join("peaks.bed"), "chr1\t0\t2000\tpeak\n").unwrap();
    let mut fragments = String::new();
    for i in 0..40 {
        for j in 0..if i < 20 { 10 } else { 1000 } {
            fragments.push_str(&format!("chr1\t{j}\t{}\tb{i}\t2\n", j + 20));
        }
    }
    fs::write(root.join("fragments.tsv"), fragments).unwrap();
    let args = [
        "--input",
        "fragments.tsv",
        "--peaks",
        "peaks.bed",
        "--sizes",
        "sizes.tsv",
    ];
    let call = |dest: &str, args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args(["call-cells", "--peak-count-split", "--out", dest])
            .args(args)
            .output()
            .unwrap()
    };
    assert_success(call("stream", &args));
    assert_success(call(
        "counts",
        &["--input", "stream/qc/cells.tsv", "--barcode-counts"],
    ));
    assert_success(workflow(root, &["--peak-count-split"]));
    let decisions = fs::read_to_string(root.join("stream/qc/barcode_decisions.tsv")).unwrap();
    for line in decisions.lines().skip(1) {
        let fields: Vec<_> = line.split('\t').collect();
        assert_eq!(
            fields[1] == "true",
            fields[0][1..].parse::<usize>().unwrap() >= 20
        );
        assert_eq!(&fields[6..8], ["NA", "NA"]);
    }
    for name in ["stream", "counts", "out"] {
        let base = root.join(name).join("qc");
        assert_eq!(
            fs::read_to_string(base.join("barcode_decisions.tsv")).unwrap(),
            decisions
        );
        let json: serde_json::Value =
            serde_json::from_slice(&fs::read(base.join("cell_selection.json")).unwrap()).unwrap();
        assert_eq!(json["called_cells"], 20);
        assert_eq!(json["peak_count_split"]["minimum"], 100);
    }
    for mut limited in [
        args.to_vec(),
        vec!["--input", "stream/qc/cells.tsv", "--barcode-counts"],
    ] {
        limited.extend(["--max-axis", "39"]);
        let err = call("limit", &limited);
        assert!(String::from_utf8_lossy(&err.stderr).contains("exceeds axis limit"));
        assert!(!root.join("limit").exists());
    }
    for extra in ["--cell-call-exact-depth", "--background-barcodes=known"] {
        let mut bad = args.to_vec();
        bad.push(extra);
        assert!(!call("conflict", &bad).status.success());
    }
}

#[test]
fn split_rejects_ambiguous_and_inconsistent_counts_before_publication() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let good: String = (0..40)
        .map(|i| format!("b{i}\t1000\t{}\n", if i < 20 { 10 } else { 1000 }))
        .collect();
    let run = |body: &str| {
        fs::write(
            root.join("in"),
            format!("barcode\tfragments\tfragments_in_peaks\n{body}"),
        )
        .unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args([
                "call-cells",
                "--peak-count-split",
                "--input",
                "in",
                "--barcode-counts",
                "--out",
                "out",
            ])
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(!root.join("out").exists());
    };
    for extra in [
        "b1\t2\t1\n",
        "new\t1\t2\n",
        "new\t0\t0\n",
        "new\t1\t1.0\n",
        "new\t1\t1\textra\n",
    ] {
        run(&format!("{good}{extra}"));
    }
    run(&good.replace("\t1000\n", "\t50\n"));
    run(&good.replace("\t1000\n", "\t10\n"));
    run(&good.lines().take(39).collect::<Vec<_>>().join("\n"));
}

#[test]
fn retention_gate_keeps_high_depth_background_separate_from_candidate_calls() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let mut body = "barcode\tfragments\tfragments_in_peaks\n".to_owned();
    for i in 0..20 {
        body.push_str(&format!(
            "low{i}\t10\t10\ncell{i}\t10000\t1000\nambient{i}\t50000\t1000\n"
        ));
    }
    fs::write(root.join("input"), body).unwrap();
    let call = |threshold: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args([
                "call-cells",
                "--input",
                "input",
                "--barcode-counts",
                "--peak-count-split",
                "--min-frip",
                threshold,
                "--out",
                "out",
            ])
            .output()
            .unwrap()
    };
    assert!(!call("NaN").status.success());
    assert!(!root.join("out").exists());
    assert_success(call("0.1"));
    let decisions = fs::read_to_string(root.join("out/qc/barcode_decisions.tsv")).unwrap();
    for row in decisions.lines().skip(1) {
        let fields: Vec<_> = row.split('\t').collect();
        assert_eq!(fields[1] == "true", !fields[0].starts_with("low"));
        assert_eq!(fields[2] == "true", fields[0].starts_with("cell"));
        if fields[0].starts_with("ambient") {
            assert_eq!(fields[8], "below_minimum_frip");
        }
    }
}

#[test]
fn frozen_calibration_never_refits_or_reuses_its_training_library() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let model = serde_json::json!({"schema_version":1,"training_library":"source","label_source":"RNA-proxy",
        "minimum_hits":2,"minimum_frip_percent":50,"training_cells":100,"training_background":5000,
        "training_fpr_upper":0.002,"maximum_fpr":0.005,"confidence":0.95});
    fs::write(root.join("model"), model.to_string()).unwrap();
    fs::write(root.join("sizes.tsv"), "chr1\t1000\n").unwrap();
    fs::write(root.join("peaks.bed"), "chr1\t0\t10\tp\n").unwrap();
    let mut text = String::new();
    for (name, d, k) in [("A", 4, 2), ("B", 5, 2), ("C", 1, 1)] {
        for j in 0..d {
            let x = if j < k { j } else { 20 + j };
            text.push_str(&format!("chr1\t{x}\t{}\t{name}\t1\n", x + 1));
        }
    }
    fs::write(root.join("fragments.tsv"), text).unwrap();
    fs::write(
        root.join("counts"),
        "barcode\tfragments\tfragments_in_peaks\nC\t1\t1\nB\t5\t2\nA\t4\t2\n",
    )
    .unwrap();
    let call = |dest: &str, lib: &str, extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args([
                "call-cells",
                "--cell-calibration",
                "model",
                "--library",
                lib,
                "--out",
                dest,
            ])
            .args(extra)
            .output()
            .unwrap()
    };
    let args = ["--input", "counts", "--barcode-counts"];
    assert_success(call("summary", "l", &args));
    assert_success(call(
        "stream",
        "l",
        &[
            "--input",
            "fragments.tsv",
            "--sizes",
            "sizes.tsv",
            "--peaks",
            "peaks.bed",
        ],
    ));
    assert_success(workflow(root, &["--cell-calibration", "model"]));
    let decisions = fs::read_to_string(root.join("summary/qc/barcode_decisions.tsv")).unwrap();
    assert!(decisions.contains("A\ttrue\ttrue"));
    for b in ["B", "C"] {
        assert!(decisions.contains(&format!("{b}\tfalse\tfalse")));
    }
    for dest in ["out", "stream", "summary"] {
        let qc = root.join(dest).join("qc");
        assert_eq!(
            fs::read_to_string(qc.join("barcode_decisions.tsv")).unwrap(),
            decisions
        );
        let summary: serde_json::Value =
            serde_json::from_slice(&fs::read(qc.join("cell_selection.json")).unwrap()).unwrap();
        assert_eq!(summary["cell_calibration"]["model"], model);
        assert_eq!(summary["cell_calibration"]["application_library"], "l");
    }
    assert!(!call("bad", "source", &args).status.success());
    let mut bad = model;
    bad["training_fpr_upper"] = serde_json::json!(0.01);
    fs::write(root.join("model"), bad.to_string()).unwrap();
    assert!(!call("bad", "other", &args).status.success());
    assert!(!root.join("bad").exists());
}
