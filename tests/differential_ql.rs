use std::{fmt::Write as _, fs, io::Write, path::Path, process::Command};

use flate2::{Compression, write::GzEncoder};

fn gzip(path: &Path, text: &str) {
    let mut file = GzEncoder::new(fs::File::create(path).unwrap(), Compression::default());
    file.write_all(text.as_bytes()).unwrap();
    file.finish().unwrap();
}

#[test]
fn fixed_nb_ql_matches_r_reference_and_marks_boundary_fit() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let counts = root.join("pseudobulk/counts");
    fs::create_dir_all(&counts).unwrap();
    fs::write(
        counts.join("peaks.bed"),
        "chr1\t0\t1\tsignal\nchr1\t1\t2\tboundary\n",
    )
    .unwrap();
    gzip(
        &counts.join("features.tsv.gz"),
        "signal\tsignal\tPeaks\nboundary\tboundary\tPeaks\n",
    );
    let mut ids = String::new();
    let mut groups = String::from("group_id\tsample_id\tcell_count\n");
    let mut samples = String::from("sample_id\tcondition\texposure\n");
    let mut matrix = String::from("%%MatrixMarket matrix coordinate integer general\n2 8 12\n");
    for (index, count) in [16, 24, 18, 22, 72, 88, 76, 84].into_iter().enumerate() {
        let i = index + 1;
        let condition = if i <= 4 { "A" } else { "B" };
        writeln!(ids, "g{i}").unwrap();
        writeln!(groups, "g{i}\ts{i}\t10").unwrap();
        writeln!(samples, "s{i}\t{condition}\t10").unwrap();
        writeln!(matrix, "1 {i} {count}").unwrap();
        if i > 4 {
            writeln!(matrix, "2 {i} 5").unwrap();
        }
    }
    gzip(&counts.join("barcodes.tsv.gz"), &ids);
    gzip(&counts.join("matrix.mtx.gz"), &matrix);
    fs::write(root.join("pseudobulk/groups.tsv"), groups).unwrap();
    fs::write(root.join("samples.tsv"), samples).unwrap();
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
            "condition,B,A",
            "--method",
            "negative-binomial",
            "--dispersion",
            "0.1",
            "--exposure-column",
            "exposure",
            "--nb-test",
            "quasi-likelihood",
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
    let result = String::from_utf8(output.stdout).unwrap();
    let mut rows = result.lines().skip(1);
    let fit: Vec<_> = rows.next().unwrap().split('\t').collect();
    let boundary: Vec<_> = rows.next().unwrap().split('\t').collect();
    assert_eq!(fit[0], "signal");
    assert_eq!(fit[6], "converged");
    assert_eq!(fit[7], "quasi-likelihood");
    assert_eq!(fit[9], "1");
    assert_eq!(fit[10], "16");
    let p = fit[4].parse::<f64>().unwrap();
    // R MASS deviance difference followed by pf(F, 1, 16, lower.tail=FALSE).
    assert!((p - 6.514_607_486_313_24e-5).abs() < 1e-10);
    assert!((fit[5].parse::<f64>().unwrap() - 2.0 * p).abs() < 1e-12);
    assert_eq!(boundary[0], "boundary");
    assert_eq!(boundary[4], "NA");
    assert_eq!(boundary[6], "boundary-all-zero-condition");
    assert!(rows.next().is_none());
}
