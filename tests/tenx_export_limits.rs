use flate2::{Compression, write::GzEncoder};
use std::{fs::File, io::Write, process::Command};

#[test]
fn paired_arc_export_checks_combined_dimensions() {
    let dir = tempfile::tempdir().unwrap();
    for (name, body) in [
        ("barcodes.tsv.gz", "A\nB\n"),
        (
            "features.tsv.gz",
            "c:0-2\tc:0-2\tPeaks\tc\t0\t2\ng\tg\tGene Expression\tc\t0\t1\n",
        ),
        (
            "matrix.mtx.gz",
            "%%MatrixMarket matrix coordinate integer general\n2 2 3\n1 1 5\n1 2 7\n2 2 11\n",
        ),
    ] {
        let mut file = GzEncoder::new(
            File::create(dir.path().join(name)).unwrap(),
            Compression::default(),
        );
        file.write_all(body.as_bytes()).unwrap();
        file.finish().unwrap();
    }
    let command = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(dir.path())
            .args(args)
            .output()
            .unwrap()
    };
    let imported = command(&[
        "import-matrix",
        "--input",
        ".",
        "--format",
        "10x-arc",
        "--out",
        "counts",
        "--sample",
        "s",
        "--library",
        "l",
        "--reference",
        "r",
    ]);
    assert!(
        imported.status.success(),
        "{}",
        String::from_utf8_lossy(&imported.stderr)
    );
    let export = |profile, out| {
        command(&[
            "export-matrix",
            "--input",
            "counts",
            "--format",
            profile,
            "--out",
            out,
            "--max-entries",
            "2",
        ])
    };
    let full = export("10x-arc", "paired");
    assert!(!full.status.success());
    assert!(String::from_utf8_lossy(&full.stderr).contains("combined ARC matrix exceeds"));
    assert!(!dir.path().join("paired").exists());
    let atac = export("10x-atac", "peak-only");
    assert!(
        atac.status.success(),
        "{}",
        String::from_utf8_lossy(&atac.stderr)
    );
}
