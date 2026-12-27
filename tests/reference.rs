use std::{fs, path::Path, process::Command};

fn cli(root: &Path, args: &[&str], ok: bool) -> String {
    let result = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert_eq!(
        result.status.success(),
        ok,
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn dictionary_changes_disjoint_contigs_and_bounds_fail_before_publication() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    for (name, body) in [
        ("f", "chr1\t0\t2\tA\t1\n"),
        ("sizes", "chr1\t4\n"),
        ("fa", ">chr1\nCGAT\n"),
        ("other", "chr1\t5\n"),
        ("peaks", "1\t0\t2\n"),
        ("map", "1\tchr1\n"),
    ] {
        fs::write(root.join(name), body).unwrap();
    }
    cli(
        root,
        &[
            "import-fragments",
            "--input",
            "f",
            "--output",
            "cache",
            "--sample",
            "s",
            "--library",
            "l",
            "--reference",
            "r",
            "--reference-fasta",
            "fa",
            "--sizes",
            "sizes",
        ],
        true,
    );
    let info = cli(root, &["inspect", "--input", "cache"], true);
    assert!(info.contains("sequence_sha256") && info.contains("sizes_sha256"));
    cli(
        root,
        &["qc", "--input", "cache", "--out", "qc", "--sizes", "other"],
        false,
    );
    cli(
        root,
        &["qc", "--input", "cache", "--out", "qc", "--peaks", "peaks"],
        false,
    );
    assert!(!root.join("qc").exists());
    let mut args = vec![
        "matrix",
        "--input",
        "cache",
        "--features",
        "peaks",
        "--type",
        "peaks",
        "--out",
        "mex",
    ];
    cli(root, &args, false);
    args.extend(["--contig-aliases", "map", "--sizes", "sizes"]);
    cli(root, &args, true);
    assert_eq!(
        fs::read_to_string(root.join("mex/peaks.bed")).unwrap(),
        "chr1\t0\t2\n"
    );
    fs::write(root.join("peaks"), "1\t0\t5\n").unwrap();
    args[8] = "overflow";
    cli(root, &args, false);
    assert!(!root.join("overflow").exists());
}
