use std::{fs, process::Command};
#[test]
fn ordered_batch_queries_reuse_one_snapshot_and_retain_multiplicity() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let a = "chr1\t1\t3\tA\t1\n";
    let b = "chr1\t2\t5\tB\t2\n";
    fs::write(root.join("f"), format!("{b}{a}")).unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args(args)
            .output()
            .unwrap()
    };
    assert!(
        run(&[
            "import-fragments",
            "--input",
            "f",
            "--output",
            "c",
            "--sample",
            "s",
            "--library",
            "l",
            "--reference",
            "r"
        ])
        .status
        .success()
    );
    for (kind, list, want) in [
        (
            "--regions",
            "chr1\t3\t4\nchr1\t1\t3\n",
            format!("{b}{a}{b}"),
        ),
        ("--barcodes", "B\nnone\nB\nA\n", format!("{b}{b}{a}")),
    ] {
        fs::write(root.join("list"), list).unwrap();
        let result = run(&["query", "--input", "c", kind, "list", "--output", "-"]);
        assert_eq!(String::from_utf8(result.stdout).unwrap(), want);
    }
    assert!(
        !run(&[
            "query",
            "--input",
            "c",
            "--regions",
            "list",
            "--barcode",
            "A",
            "--output",
            "-"
        ])
        .status
        .success()
    );
}
