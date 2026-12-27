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
