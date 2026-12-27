use std::{fs, path::Path, process::Command};

fn cli(root: &Path, args: &[&str], ok: bool) {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert_eq!(
        output.status.success(),
        ok,
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn merge_checks_count_units_sequence_and_ordered_axes_before_publication() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    for (name, text) in [
        ("sizes", "chr1\t6\n"),
        ("a.fa", ">chr1\nATCGAT\n"),
        ("b.fa", ">chr1\nATCGAC\n"),
        ("f", "chr1\t0\t3\tx\t3\n"),
        ("bed", "chr1\t0\t3\tp1\nchr1\t3\t5\tp2\n"),
    ] {
        fs::write(root.join(name), text).unwrap();
    }
    for (sample, fasta) in [("a", "a.fa"), ("b", "b.fa")] {
        cli(
            root,
            &[
                "import-fragments",
                "--input",
                "f",
                "--output",
                sample,
                "--sample",
                sample,
                "--library",
                "lib",
                "--reference",
                "same",
                "--coordinates",
                "tn5-adjusted",
                "--sizes",
                "sizes",
                "--reference-fasta",
                fasta,
            ],
            true,
        );
    }
    for (cache, method, dir) in [
        ("a", "fragment", "raw"),
        ("a", "coverage", "bases"),
        ("a", "insertion", "cuts"),
        ("a", "fragment", "weighted"),
        ("a", "fragment", "dedup"),
        ("b", "fragment", "other"),
    ] {
        let mut args = vec![
            "matrix",
            "--type",
            "peaks",
            "--features",
            "bed",
            "--input",
            cache,
            "--out",
            dir,
            "--counting",
            method,
        ];
        if dir == "dedup" {
            args.extend(["--deduplication", "collapsed"]);
        }
        if dir == "weighted" {
            args.push("--weight-by-support");
        }
        cli(root, &args, true);
    }
    for dir in ["bases", "cuts", "weighted", "other", "dedup"] {
        cli(
            root,
            &[
                "merge-matrices",
                "--input",
                "a=raw",
                "--input",
                &format!("b={dir}"),
                "--out",
                "merged",
            ],
            false,
        );
        assert!(!root.join("merged").exists());
    }
    cli(root, &["tfidf", "--input", "raw", "--out", "tf"], true);
    let meta = |dir: &str| -> serde_json::Value {
        serde_json::from_slice(&fs::read(root.join(dir).join("matrix_metadata.json")).unwrap())
            .unwrap()
    };
    assert_eq!(meta("tf")["matrix_state"], "normalized");
    assert_eq!(meta("tf")["provenance"], meta("raw")["provenance"]);
    assert_eq!(meta("raw")["provenance"]["sources"][0]["sample"], "a");
    let params = root.join("tf/tfidf_parameters.tsv");
    fs::write(
        &params,
        fs::read_to_string(&params)
            .unwrap()
            .replace("10000", "5000"),
    )
    .unwrap();
    cli(
        root,
        &["lsi", "--input", "tf", "--components", "1", "--out", "bad"],
        false,
    );
    fs::write(root.join("raw/peaks.bed"), "chr1\t3\t5\nchr1\t0\t3\n").unwrap();
    cli(
        root,
        &["tfidf", "--input", "raw", "--out", "reordered"],
        false,
    );
    fs::rename(root.join("raw/matrix_metadata.json"), root.join("saved")).unwrap();
    let args = ["merge-matrices", "--input", "a=raw", "--out", "legacy"];
    cli(root, &args, false);
    cli(root, &[&args[..], &["--allow-legacy"]].concat(), true);
}
