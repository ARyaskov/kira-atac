use std::{fs, io::Write, path::Path, process::Command};

use flate2::{Compression, write::GzEncoder};

fn gzip(path: &Path, text: &str) {
    let mut file = GzEncoder::new(fs::File::create(path).unwrap(), Compression::default());
    file.write_all(text.as_bytes()).unwrap();
    file.finish().unwrap();
}

#[test]
fn permutation_prefilter_preserves_full_depth_and_bh_family() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let counts = root.join("pseudobulk/counts");
    fs::create_dir_all(&counts).unwrap();
    fs::write(
        counts.join("peaks.bed"),
        "chr1\t0\t1\tsignal\nchr1\t2\t3\trare\n",
    )
    .unwrap();
    gzip(
        &counts.join("features.tsv.gz"),
        "signal\tsignal\tPeaks\nrare\trare\tPeaks\n",
    );
    gzip(&counts.join("barcodes.tsv.gz"), "g1\ng2\ng3\ng4\n");
    gzip(
        &counts.join("matrix.mtx.gz"),
        "%%MatrixMarket matrix coordinate integer general\n2 4 6\n1 1 4\n1 2 4\n1 3 4\n2 3 3\n1 4 4\n2 4 3\n",
    );
    fs::write(
        root.join("pseudobulk/groups.tsv"),
        "group_id\tsample_id\tcell_count\ng1\ts1\t10\ng2\ts2\t10\ng3\ts3\t10\ng4\ts4\t10\n",
    )
    .unwrap();
    fs::write(
        root.join("samples.tsv"),
        "sample_id\tcondition\ns1\tA\ns2\tA\ns3\tB\ns4\tB\n",
    )
    .unwrap();

    let output = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args([
            "differential",
            "--allow-legacy",
            "--input",
            "pseudobulk",
            "--metadata",
            "samples.tsv",
            "--contrast",
            "condition,A,B",
            "--min-total-count",
            "8",
            "--out",
            "-",
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let rows: Vec<_> = text.lines().skip(1).collect();
    assert_eq!(rows.len(), 1);
    let fields: Vec<_> = rows[0].split('\t').collect();
    assert_eq!(fields[0], "signal");
    let value = |field: usize| fields[field].parse::<f64>().unwrap();
    let expected = (1.0 + 1_000_000.0_f64).log2() - (1.0 + 4.0 * 1_000_000.0_f64 / 7.0).log2();
    assert!((value(5) - expected).abs() < 1e-12);
    assert!((value(6) - 1.0 / 3.0).abs() < 1e-12);
    assert_eq!(value(6), value(7));

    let all_features = |threads: &str, budget: &str| {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args([
                "differential",
                "--allow-legacy",
                "--input",
                "pseudobulk",
                "--metadata",
                "samples.tsv",
                "--contrast",
                "condition,A,B",
                "--permutation-threads",
                threads,
                "--permutations",
                budget,
                "--seed",
                "841",
                "--out",
                "-",
            ])
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        result.stdout
    };
    for budget in ["6", "5"] {
        assert_eq!(all_features("1", budget), all_features("2", budget));
    }
}
