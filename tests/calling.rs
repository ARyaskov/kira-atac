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
