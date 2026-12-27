use std::{fs, io::Write, path::Path, process::Command};

use flate2::{Compression, write::GzEncoder};

fn gzip(path: &Path, text: &str) {
    let mut file = GzEncoder::new(fs::File::create(path).unwrap(), Compression::default());
    file.write_all(text.as_bytes()).unwrap();
    file.finish().unwrap();
}

#[test]
fn normalization_uses_controls_and_external_exposure_for_both_models() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let counts = root.join("pseudobulk/counts");
    fs::create_dir_all(&counts).unwrap();
    fs::write(
        counts.join("peaks.bed"),
        "chr1\t0\t1\tleft\nchr1\t1\t2\tstable\nchr1\t2\t3\tright\nchr1\t3\t4\tvariable\n",
    )
    .unwrap();
    gzip(
        &counts.join("features.tsv.gz"),
        "left\tleft\tPeaks\nstable\tstable\tPeaks\nright\tright\tPeaks\nvariable\tvariable\tPeaks\n",
    );
    gzip(&counts.join("barcodes.tsv.gz"), "g1\ng2\ng3\ng4\n");
    gzip(
        &counts.join("matrix.mtx.gz"),
        "%%MatrixMarket matrix coordinate integer general\n4 4 16\n1 1 1\n2 1 2\n3 1 3\n4 1 2\n1 2 2\n2 2 4\n3 2 6\n4 2 4\n1 3 3\n2 3 6\n3 3 9\n4 3 60\n1 4 4\n2 4 8\n3 4 12\n4 4 80\n",
    );
    fs::write(
        root.join("pseudobulk/groups.tsv"),
        "group_id\tsample_id\tcell_count\ng1\ts1\t10\ng2\ts2\t10\ng3\ts3\t10\ng4\ts4\t10\n",
    )
    .unwrap();
    fs::write(
        root.join("samples.tsv"),
        "sample_id\tcondition\texp\ns1\tA\t1\ns2\tA\t2\ns3\tB\t3\ns4\tB\t4\n",
    )
    .unwrap();
    fs::write(root.join("stable.txt"), "stable\nright\nleft\n").unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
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
                "--out",
                "-",
            ])
            .args(args)
            .output()
            .unwrap()
    };
    for (args, exposure_scale, description) in [
        (vec!["--exposure-column", "exp"], 1.0_f64, "external:exp"),
        (
            vec![
                "--normalization",
                "median-ratio",
                "--normalization-features",
                "stable.txt",
            ],
            6.0,
            "median-ratio:stable-features",
        ),
        (
            vec![
                "--normalization",
                "tmm",
                "--normalization-features",
                "stable.txt",
            ],
            6.0,
            "tmm:stable-features",
        ),
    ] {
        let cli_args = [args.as_slice(), &["--design-out", "design.tsv"]].concat();
        let output = run(&cli_args);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let result = String::from_utf8(output.stdout).unwrap();
        let stable = result
            .lines()
            .find(|row| row.starts_with("stable\t"))
            .unwrap();
        let fields: Vec<_> = stable.split('\t').collect();
        assert!((fields[5].parse::<f64>().unwrap()).abs() < 1e-12);
        assert_eq!(fields[6].parse::<f64>().unwrap(), 1.0);
        let design = fs::read_to_string(root.join("design.tsv")).unwrap();
        for (index, row) in design.lines().skip(1).enumerate() {
            let fields: Vec<_> = row.split('\t').collect();
            let expected = exposure_scale * (index + 1) as f64;
            assert!((fields[6].parse::<f64>().unwrap() / expected - 1.0).abs() < 1e-12);
            assert_eq!(fields[7], description);
        }
        fs::remove_file(root.join("design.tsv")).unwrap();
    }
    let nb = run(&[
        "--method",
        "negative-binomial",
        "--dispersion",
        "0.1",
        "--exposure-column",
        "exp",
    ]);
    assert!(
        nb.status.success(),
        "{}",
        String::from_utf8_lossy(&nb.stderr)
    );
    let nb_result = String::from_utf8(nb.stdout).unwrap();
    let stable = nb_result
        .lines()
        .find(|row| row.starts_with("stable\t"))
        .unwrap();
    assert!(
        stable
            .split('\t')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
            .abs()
            < 1e-8
    );

    let conflict = run(&[
        "--exposure-column",
        "exp",
        "--normalization-features",
        "stable.txt",
    ]);
    assert!(!conflict.status.success());
    assert!(
        String::from_utf8_lossy(&conflict.stderr).contains("external exposures cannot be combined")
    );
}
