use flate2::{Compression, write::GzEncoder};
use kira_atac::normalization::read_mex;
use std::{fs, io::Write, process::Command};

#[test]
fn arc_preserves_rna_only_barcodes_and_checks_coordinates() {
    let td = tempfile::tempdir().unwrap();
    let root = td.path();
    let gz = |name: &str, body: &str| {
        let mut f = GzEncoder::new(
            fs::File::create(root.join(name)).unwrap(),
            Compression::default(),
        );
        f.write_all(body.as_bytes()).unwrap();
        f.finish().unwrap();
    };
    let run = |args: &[&str], ok: bool| {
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
    gz(
        "matrix.mtx.gz",
        "%%MatrixMarket matrix coordinate integer general\n3 2 3\n1 1 4\n2 2 9007199254740993\n3 1 7\n",
    );
    gz("barcodes.tsv.gz", "A\nB\n");
    let features = "c:0-2\tc:0-2\tPeaks\tc\t0\t2\nENSG01.1\tGENE\tGene Expression\tc\t1\t2\nc:4-8\tc:4-8\tPeaks\tc\t4\t8\n";
    gz("features.tsv.gz", features);
    let import = |source: &str, format: &str, out: &str, ok: bool| {
        run(
            &[
                "import-matrix",
                "--input",
                source,
                "--out",
                out,
                "--sample",
                "s",
                "--library",
                "l",
                "--reference",
                "r",
                "--format",
                format,
            ],
            ok,
        )
    };
    import(".", "10x-arc", "kira", true);
    let counts = read_mex(&root.join("kira")).unwrap();
    assert_eq!(counts.barcodes(), ["A", "B"]);
    assert_eq!(counts.values(), [4, 7]);
    assert_eq!(counts.column_offsets(), [0, 2, 2]);
    for (mode, dest) in [("10x-arc", "arc"), ("10x-atac", "atac")] {
        run(
            &[
                "export-matrix",
                "--input",
                "kira",
                "--out",
                dest,
                "--format",
                mode,
            ],
            true,
        );
        import(dest, mode, &format!("{dest}-restored"), true);
        assert_eq!(
            counts,
            read_mex(&root.join(format!("{dest}-restored"))).unwrap()
        );
    }
    let rna = kira_scio::Reader::new(root.join("arc-restored/gex/matrix.mtx.gz"))
        .with_ensembl_stripping(false)
        .read_typed::<u64>()
        .unwrap();
    assert_eq!(rna.matrix.values(), [9007199254740993]);
    assert_eq!(rna.metadata.gene_ids, ["ENSG01.1"]);
    gz(
        "kira/gex/features.tsv.gz",
        "ENSG01.1\tGENE\tGene Expression\n",
    );
    run(
        &[
            "export-matrix",
            "--input",
            "kira",
            "--format",
            "10x-arc",
            "--out",
            "invalid",
        ],
        false,
    );
    assert!(!root.join("invalid").exists());
    gz("features.tsv.gz", &features.replace("c\t0\t2", "c\t1\t2"));
    import(".", "10x-arc", "bad", false);
    assert!(!root.join("bad").exists());
}
