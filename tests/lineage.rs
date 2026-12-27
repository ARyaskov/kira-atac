use std::{fs, path::Path, process::Command};
fn run(root: &Path, args: &[&str], ok: bool) {
    let r = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert_eq!(
        r.status.success(),
        ok,
        "{args:?} {}",
        String::from_utf8_lossy(&r.stderr)
    );
}
fn fixture(d: &Path) {
    fs::write(d.join("f"), "c\t1\t2\tx\t1\nc\t5\t6\ty\t1\n").unwrap();
    fs::write(d.join("p"), "c\t0\t9\tp\n").unwrap();
    run(
        d,
        &[
            "import-fragments",
            "--input",
            "f",
            "--out",
            "k",
            "--sample",
            "s",
            "--library",
            "l",
            "--reference",
            "r",
        ],
        true,
    );
    let cache = kira_atac::cache::Cache::open(d.join("k")).unwrap();
    let peaks = kira_atac::matrix::read_bed(&b"c\t0\t9\tp\n"[..]).unwrap();
    let opts = kira_atac::qc::QcOptions::new(cache.metadata().coordinate_state);
    let mut expected = Vec::new();
    let mut actual = Vec::new();
    kira_atac::qc::compute_from(cache.fragments(), Some(&peaks), None, &opts, None)
        .unwrap()
        .write_cells(&mut expected)
        .unwrap();
    kira_atac::qc::compute_cache(&cache, Some(&peaks), None, &opts, None)
        .unwrap()
        .write_cells(&mut actual)
        .unwrap();
    assert_eq!(expected, actual);
    for name in ["m", "copy"] {
        run(
            d,
            &[
                "matrix",
                "--input",
                "k",
                "--type",
                "peaks",
                "--features",
                "p",
                "--out",
                name,
            ],
            true,
        );
    }
}
#[test]
fn aliases_do_not_create_replicates() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    fixture(d);
    for dup in ["B=m", "B=copy"] {
        run(
            d,
            &[
                "merge-matrices",
                "--input",
                "A=m",
                "--input",
                dup,
                "--out",
                "merged",
            ],
            false,
        );
    }
    fs::write(d.join("labels"), "barcode\tsample_id\nx\tA\ny\tB\n").unwrap();
    let mut args = vec![
        "pseudobulk",
        "--input",
        "m",
        "--metadata",
        "labels",
        "--out",
        "groups",
    ];
    run(d, &args, false);
    args.push("--multiplexed");
    run(d, &args, true);
}

#[test]
fn unknown_support_does_not_imply_unique_fragments() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    fixture(d);
    run(d, &["qc", "--input", "k", "--out", "qc"], true);
    assert!(
        fs::read_to_string(d.join("qc/cells.tsv"))
            .unwrap()
            .contains("x\t1\t1\tNA\t")
    );
    let args = [
        "import-fragments",
        "--input",
        "f",
        "--out",
        "strict",
        "--sample",
        "s",
        "--library",
        "l",
        "--reference",
        "r",
        "--deduplication",
        "collapsed",
    ];
    fs::write(d.join("f"), "c\t1\t2\tx\t1\nc\t1\t2\tx\t1\n").unwrap();
    run(d, &args, false);
    run(
        d,
        &[
            "import-fragments",
            "--input",
            "f",
            "--out",
            "unknown",
            "--sample",
            "s",
            "--library",
            "l",
            "--reference",
            "r",
        ],
        true,
    );
    run(
        d,
        &[
            "matrix",
            "--input",
            "unknown",
            "--type",
            "peaks",
            "--features",
            "p",
            "--out",
            "forged",
            "--deduplication",
            "collapsed",
        ],
        false,
    );
    fs::write(d.join("f"), "c\t1\t2\tx\t2\n").unwrap();
    run(d, &args, true);
    run(
        d,
        &[
            "filter-cells",
            "--input",
            "strict",
            "--out",
            "kept",
            "--min-fragments",
            "1",
        ],
        true,
    );
    assert_eq!(
        fs::read(d.join("strict")).unwrap(),
        fs::read(d.join("kept")).unwrap()
    );
    run(d, &["qc", "--input", "strict", "--out", "q2"], true);
    assert!(
        fs::read_to_string(d.join("q2/cells.tsv"))
            .unwrap()
            .contains("x\t1\t2\t0.5\t")
    );
}

#[test]
fn shared_reference_checks_include_consensus_genes_and_qc() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    fixture(d);
    fs::write(d.join("sizes"), "c\t9\nmt\t100\n").unwrap();
    fs::write(d.join("aliases"), "chrC\tc\n").unwrap();
    fs::write(d.join("genes"), "chrC\t0\t9\tgene\t0\t+\n").unwrap();
    run(
        d,
        &[
            "gene-activity",
            "--input",
            "k",
            "--sizes",
            "sizes",
            "--genes",
            "genes",
            "--contig-aliases",
            "aliases",
            "--out",
            "gene",
        ],
        true,
    );
    run(
        d,
        &[
            "qc",
            "--input",
            "k",
            "--out",
            "qc",
            "--mitochondrial-contigs",
            "typo",
        ],
        false,
    );
    run(
        d,
        &[
            "qc",
            "--input",
            "k",
            "--out",
            "qc",
            "--mitochondrial-contigs",
            "mt",
            "--sizes",
            "sizes",
        ],
        true,
    );
    run(
        d,
        &[
            "consensus-peaks",
            "--input",
            "A=p",
            "--input",
            "B=./p",
            "--out",
            "bias",
        ],
        false,
    );
}

#[test]
fn matrix_readers_apply_the_same_sparse_limits() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fixture(d);
    for opt in ["--max-entries", "--max-axis", "--max-axis-len"] {
        run(
            d,
            &["tfidf", "--input", "m", "--out", "too-big", opt, "1"],
            false,
        );
    }
    run(
        d,
        &[
            "tfidf",
            "--input",
            "m",
            "--out",
            "fits",
            "--max-entries",
            "2",
            "--max-axis",
            "2",
        ],
        true,
    );
    run(
        d,
        &[
            "lsi",
            "--input",
            "fits",
            "--out",
            "too-big",
            "--max-entries",
            "1",
        ],
        false,
    );
}

#[test]
fn relabelling_identical_observations_cannot_create_independent_replicates() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fixture(d);
    run(
        d,
        &[
            "import-fragments",
            "--input",
            "f",
            "--out",
            "other",
            "--sample",
            "s2",
            "--library",
            "l2",
            "--reference",
            "r",
        ],
        true,
    );
    run(
        d,
        &[
            "matrix",
            "--input",
            "other",
            "--type",
            "peaks",
            "--features",
            "p",
            "--out",
            "renamed",
        ],
        true,
    );
    run(
        d,
        &[
            "merge-matrices",
            "--input",
            "A=m",
            "--input",
            "B=renamed",
            "--out",
            "merged",
        ],
        false,
    );
}

#[test]
fn technical_libraries_keep_one_sample_and_distinct_cell_labels() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fixture(d);
    fs::write(d.join("g"), "c\t2\t3\tx\t1\n").unwrap();
    run(
        d,
        &[
            "import-fragments",
            "--input",
            "g",
            "--out",
            "k2",
            "--sample",
            "s",
            "--library",
            "l2",
            "--reference",
            "r",
        ],
        true,
    );
    run(
        d,
        &[
            "matrix",
            "--input",
            "k2",
            "--type",
            "peaks",
            "--features",
            "p",
            "--out",
            "second",
        ],
        true,
    );
    run(
        d,
        &[
            "merge-matrices",
            "--input",
            "A=m",
            "--input",
            "B=second",
            "--out",
            "merged",
        ],
        true,
    );
    assert!(
        fs::read_to_string(d.join("merged/cells.tsv"))
            .unwrap()
            .contains("B:x\ts\tx\tl2\tB\n")
    );
    run(
        d,
        &[
            "pseudobulk",
            "--input",
            "merged/counts",
            "--metadata",
            "merged/cells.tsv",
            "--out",
            "groups",
        ],
        true,
    );
    let groups = fs::read_to_string(d.join("groups/groups.tsv")).unwrap();
    assert_eq!(groups.lines().count(), 2);
    assert!(groups.ends_with("\ts\t3\n"));
}

#[test]
fn exhausting_matrix_scratch_space_leaves_no_partial_output() {
    let temp = tempfile::tempdir().unwrap();
    let d = temp.path();
    fixture(d);
    run(
        d,
        &[
            "matrix",
            "--input",
            "k",
            "--type",
            "peaks",
            "--features",
            "p",
            "--out",
            "partial",
            "--max-spool-bytes",
            "1",
        ],
        false,
    );
    assert!(!d.join("partial").exists());
    run(
        d,
        &[
            "matrix",
            "--input",
            "k",
            "--type",
            "peaks",
            "--features",
            "p",
            "--out",
            "bounded",
            "--max-spool-bytes",
            "1024",
            "--threads",
            "2",
            "--max-workers",
            "1",
        ],
        true,
    );
}
