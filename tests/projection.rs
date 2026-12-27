use std::{fs, process::Command};
#[test]
fn projection_freezes_idf_aligns_peaks_and_checks_intervals() {
    let d = tempfile::tempdir().unwrap();
    let root = d.path();
    let call = |args: &[&str], ok: bool| {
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
    };
    fs::write(
        root.join("f"),
        "c\t0\t2\tA\t1\nc\t4\t6\tB\t1\nc\t4\t5\tB\t1\n",
    )
    .unwrap();
    call(
        &[
            "import-fragments",
            "--input",
            "f",
            "--out",
            "c",
            "--sample",
            "s",
            "--library",
            "l",
            "--reference",
            "ref",
        ],
        true,
    );
    for (name, bed) in [
        ("ref", "c\t0\t2\tp\nc\t4\t6\tq\n"),
        ("query", "c\t4\t6\tq\nc\t0\t2\tp\n"),
        ("bad", "c\t4\t7\tq\nc\t0\t2\tp\n"),
    ] {
        fs::write(root.join("bed"), bed).unwrap();
        call(
            &[
                "matrix",
                "--type",
                "peaks",
                "--input",
                "c",
                "--out",
                name,
                "--features",
                "bed",
            ],
            true,
        );
    }
    call(
        &[
            "fit-lsi",
            "--input",
            "ref",
            "--model",
            "m.kmp",
            "--method",
            "signac-4",
            "--components",
            "2",
        ],
        true,
    );
    for name in ["ref", "query", "bad"] {
        call(
            &[
                "project",
                "--input",
                name,
                "--model",
                "m.kmp",
                "--out",
                &format!("{name}-lsi"),
            ],
            name != "bad",
        );
    }
    let scores = fs::read_to_string(root.join("ref-lsi/embeddings.tsv")).unwrap();
    assert_eq!(
        scores,
        fs::read_to_string(root.join("query-lsi/embeddings.tsv")).unwrap()
    );
    // Both rows have fitted IDF times counts equal to two. Check invariant norms even for tied singular values.
    for row in scores.lines().skip(1) {
        let norm: f64 = row
            .split('\t')
            .skip(1)
            .map(|x| x.parse::<f64>().unwrap().powi(2))
            .sum();
        assert!((norm - 4.).abs() < 1e-10);
    }
    assert!(!root.join("bad-lsi").exists());
}
