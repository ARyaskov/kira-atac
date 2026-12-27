use std::{fs, path::Path, process::Command};

fn run(root: &Path, args: &[&str], expected_error: Option<&str>) {
    let outcome = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&outcome.stderr);
    if let Some(expected) = expected_error {
        assert!(
            !outcome.status.success() && stderr.contains(expected),
            "{args:?} {stderr}"
        );
    } else {
        assert!(outcome.status.success(), "{args:?} {stderr}");
    }
}

#[test]
fn normalized_and_lsi_inputs_are_bound_to_the_source_counts() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    fs::write(root.join("peaks"), "c\t0\t3\nc\t3\t7\n").unwrap();
    for (source, records) in [
        ("a", "c\t0\t2\tA\t1\nc\t4\t6\tB\t1\n"),
        ("b", "c\t0\t2\tA\t1\nc\t1\t3\tA\t1\nc\t4\t6\tB\t1\n"),
    ] {
        fs::write(root.join("fragments"), records).unwrap();
        run(
            root,
            &[
                "import-fragments",
                "--input",
                "fragments",
                "--output",
                source,
                "--sample",
                "s",
                "--library",
                "l",
                "--reference",
                "r",
                "--coordinates",
                "tn5-adjusted",
            ],
            None,
        );
        run(
            root,
            &[
                "matrix",
                "--input",
                source,
                "--type",
                "peaks",
                "--features",
                "peaks",
                "--counting",
                "insertion",
                "--out",
                &format!("{source}-raw"),
            ],
            None,
        );
    }
    run(
        root,
        &[
            "matrix",
            "--input",
            "a",
            "--type",
            "peaks",
            "--features",
            "peaks",
            "--counting",
            "fragment",
            "--out",
            "fragment",
        ],
        None,
    );
    run(root, &["tfidf", "--input", "a-raw", "--out", "norm"], None);
    for (input, dest, error) in [
        (
            "fragment",
            "wrong-unit",
            Some("incompatible assay provenance"),
        ),
        ("b-raw", "projected", None),
    ] {
        run(
            root,
            &[
                "tfidf",
                "--input",
                input,
                "--idf",
                "norm/tfidf_parameters.tsv",
                "--out",
                dest,
            ],
            error,
        );
    }
    run(
        root,
        &[
            "lsi",
            "--input",
            "norm",
            "--components",
            "1",
            "--out",
            "lsi",
        ],
        None,
    );
    run(
        root,
        &[
            "interchange",
            "--from",
            "kira-mex",
            "--to",
            "h5ad",
            "--input",
            "b-raw",
            "--out",
            "wrong-tfidf.h5ad",
            "--tfidf",
            "norm",
        ],
        Some("exact raw counts"),
    );
    run(
        root,
        &[
            "interchange",
            "--from",
            "kira-mex",
            "--to",
            "h5ad",
            "--input",
            "b-raw",
            "--out",
            "wrong-lsi.h5ad",
            "--lsi",
            "lsi",
        ],
        Some("recorded input or output provenance"),
    );
    let path = root.join("lsi/embeddings.tsv");
    let original = fs::read_to_string(&path).unwrap();
    fs::write(&path, format!("{original}\n")).unwrap();
    run(
        root,
        &[
            "interchange",
            "--from",
            "kira-mex",
            "--to",
            "h5ad",
            "--input",
            "a-raw",
            "--out",
            "altered-lsi.h5ad",
            "--lsi",
            "lsi",
        ],
        Some("recorded input or output provenance"),
    );
    for path in [
        "wrong-unit",
        "wrong-tfidf.h5ad",
        "wrong-lsi.h5ad",
        "altered-lsi.h5ad",
    ] {
        assert!(!root.join(path).exists());
    }
}
