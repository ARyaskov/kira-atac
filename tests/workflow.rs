use flate2::read::MultiGzDecoder;
use std::{
    fs::{self, File},
    io::Read,
    path::Path,
    process::{Command, Output},
};

fn cli(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .args(args)
        .output()
        .unwrap()
}

fn success(args: &[&str]) -> String {
    let output = cli(args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn path(path: &Path) -> &str {
    path.to_str().unwrap()
}

fn gzip_text(path: &Path) -> String {
    let mut result = String::new();
    MultiGzDecoder::new(File::open(path).unwrap())
        .read_to_string(&mut result)
        .unwrap();
    result
}

#[test]
fn fragment_cache_to_named_sparse_counts_and_qc() {
    let directory = tempfile::tempdir().unwrap();
    let fragments = directory.path().join("fragments.tsv");
    let cache = directory.path().join("test.katac");
    let peaks = directory.path().join("peaks.bed");
    let mex = directory.path().join("mex");
    let qc = directory.path().join("qc");

    fs::write(
        &fragments,
        "# Synthetic unsorted fragments\nchr1\t10\t20\tB\t2\nchr1\t0\t10\tA\t3\nchr1\t9\t12\tA\t1\n",
    )
    .unwrap();
    fs::write(
        &peaks,
        "chr1\t0\t10\tleft\nchr1\t11\t19\tright\nchr1\t8\t12\tnested\n",
    )
    .unwrap();

    success(&[
        "import-fragments",
        "--input",
        path(&fragments),
        "--output",
        path(&cache),
        "--sample",
        "sample-1",
        "--library",
        "library-1",
        "--reference",
        "synthetic-v1",
        "--coordinates",
        "tn5-adjusted",
    ]);
    assert!(success(&["inspect", "--input", path(&cache)]).contains("sample\tsample-1"));
    assert_eq!(
        success(&[
            "query",
            "--input",
            path(&cache),
            "--output",
            "-",
            "--contig",
            "chr1",
            "--start",
            "10",
            "--end",
            "11",
        ]),
        "chr1\t9\t12\tA\t1\nchr1\t10\t20\tB\t2\n"
    );
    assert_eq!(
        success(&[
            "query",
            "--input",
            path(&cache),
            "--output",
            "-",
            "--barcode",
            "A"
        ]),
        "chr1\t0\t10\tA\t3\nchr1\t9\t12\tA\t1\n"
    );

    success(&[
        "matrix",
        "--input",
        path(&cache),
        "--features",
        path(&peaks),
        "--type",
        "peaks",
        "--counting",
        "insertion",
        "--out",
        path(&mex),
    ]);
    assert_eq!(gzip_text(&mex.join("barcodes.tsv.gz")), "A\nB\n");
    assert_eq!(
        gzip_text(&mex.join("features.tsv.gz")),
        "left\tleft\tPeaks\nright\tright\tPeaks\nnested\tnested\tPeaks\n"
    );
    assert_eq!(
        gzip_text(&mex.join("matrix.mtx.gz")),
        "%%MatrixMarket matrix coordinate integer general\n3 2 4\n1 1 3\n2 1 1\n3 1 3\n3 2 1\n"
    );

    success(&[
        "qc",
        "--input",
        path(&cache),
        "--out",
        path(&qc),
        "--peaks",
        path(&peaks),
    ]);
    let report = fs::read_to_string(qc.join("cells.tsv")).unwrap();
    let mut lines = report.lines();
    let headers = lines.next().unwrap().split('\t').collect::<Vec<_>>();
    let mut cells = lines.map(|line| {
        let values = line.split('\t').collect::<Vec<_>>();
        headers
            .iter()
            .copied()
            .zip(values)
            .collect::<std::collections::HashMap<_, _>>()
    });
    let a = cells.next().unwrap();
    let b = cells.next().unwrap();
    assert_eq!(a["barcode"], "A");
    assert_eq!(b["barcode"], "B");
    assert_eq!(a["fragment_frip"].parse::<f64>().unwrap(), 1.0);
    assert_eq!(b["insertion_frip"].parse::<f64>().unwrap(), 0.5);
}

#[test]
fn unavailable_coordinate_state_and_bad_barcode_fail_without_named_output() {
    let directory = tempfile::tempdir().unwrap();
    let fragments = directory.path().join("fragments.tsv");
    let cache = directory.path().join("unknown.katac");
    let output = directory.path().join("output.tsv");
    let whitelist = directory.path().join("whitelist.tsv");
    let coverage = directory.path().join("coverage.bedgraph");
    fs::write(&fragments, "chr1\t0\t5\tAAAA-1\t1\nchr1\t4\t7\tAAAC-1\t2\n").unwrap();
    fs::write(&whitelist, "AAAA\nAACC\n").unwrap();

    success(&[
        "import-fragments",
        "--input",
        path(&fragments),
        "--output",
        path(&cache),
        "--sample",
        "s",
        "--library",
        "l",
        "--reference",
        "r",
    ]);
    let result = cli(&[
        "coverage",
        "--input",
        path(&cache),
        "--output",
        path(&coverage),
        "--mode",
        "insertion",
    ]);
    assert!(!result.status.success());
    assert!(!coverage.exists());

    let result = cli(&[
        "barcode-correct",
        "--input",
        path(&fragments),
        "--output",
        path(&output),
        "--whitelist",
        path(&whitelist),
    ]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("Ambiguous"));
    assert!(!output.exists());
}

#[test]
fn pipeline_retains_named_cells_and_writes_sparse_normalization() {
    let root = tempfile::tempdir().unwrap();
    let fragments = root.path().join("fragments.tsv");
    let peaks = root.path().join("peaks.bed");
    let sizes = root.path().join("sizes.tsv");
    let out = root.path().join("output");
    fs::write(
        &fragments,
        "chr1\t0\t5\tAA\t1\nchr1\t6\t12\tAA\t1\nchr1\t1\t4\tBB\t1\n",
    )
    .unwrap();
    fs::write(&peaks, "chr1\t0\t6\tone\nchr1\t6\t16\ttwo\n").unwrap();
    fs::write(&sizes, "chr1\t16\n").unwrap();

    success(&[
        "run",
        "--fragments",
        path(&fragments),
        "--peaks",
        path(&peaks),
        "--sizes",
        path(&sizes),
        "--out",
        path(&out),
        "--sample",
        "s",
        "--library",
        "l",
        "--reference",
        "r",
        "--min-fragments",
        "2",
        "--tfidf",
        "--lsi-components",
        "1",
    ]);
    assert_eq!(gzip_text(&out.join("matrix/barcodes.tsv.gz")), "AA\n");
    assert_eq!(
        fs::read_to_string(out.join("qc/filtering_reasons.tsv")).unwrap(),
        "barcode\tstatus\nAA\tretained\nBB\tbelow_minimum_fragments\n"
    );
    assert!(
        gzip_text(&out.join("normalized/matrix.mtx.gz"))
            .starts_with("%%MatrixMarket matrix coordinate real general\n2 1 2\n")
    );
    assert!(
        fs::read_to_string(out.join("lsi/embeddings.tsv"))
            .unwrap()
            .contains("\nAA\t")
    );
}

#[test]
fn repeated_barcodes_stay_separate_through_sample_comparison() {
    let root = tempfile::tempdir().unwrap();
    let peaks = root.path().join("peaks.bed");
    fs::write(&peaks, "chr1\t0\t10\ta\nchr1\t10\t20\tb\n").unwrap();
    let merged = root.path().join("merged");
    let groups = root.path().join("groups");
    let samples = root.path().join("samples.tsv");
    let result = root.path().join("result.tsv");
    let mut arguments = vec![
        "merge-matrices".to_owned(),
        "--out".to_owned(),
        path(&merged).to_owned(),
    ];
    for (index, sample) in ["A", "B", "C", "D"].into_iter().enumerate() {
        let cache = root.path().join(format!("{sample}.katac"));
        let mex = root.path().join(sample);
        let input = root.path().join(format!("{sample}.tsv"));
        let fragments = if index < 2 {
            "chr1\t0\t2\tshared\t1\nchr1\t3\t4\tshared\t1\n"
        } else {
            "chr1\t10\t12\tshared\t1\nchr1\t13\t14\tshared\t1\n"
        };
        // Independent libraries can yield identical peak counts from distinct endpoints.
        let fragments = if index % 2 == 0 {
            fragments.to_owned()
        } else {
            fragments
                .replace("\t2\tshared", "\t3\tshared")
                .replace("\t12\tshared", "\t13\tshared")
        };
        fs::write(&input, fragments).unwrap();
        success(&[
            "import-fragments",
            "--input",
            path(&input),
            "--output",
            path(&cache),
            "--sample",
            sample,
            "--library",
            "l",
            "--reference",
            "r",
        ]);
        success(&[
            "matrix",
            "--input",
            path(&cache),
            "--type",
            "peaks",
            "--features",
            path(&peaks),
            "--out",
            path(&mex),
        ]);
        arguments.extend(["--input".to_owned(), format!("{sample}={}", path(&mex))]);
    }
    success(&arguments.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(
        fs::read_to_string(merged.join("cells.tsv")).unwrap(),
        "barcode\tsample_id\toriginal_barcode\tlibrary_id\tnamespace\nA:shared\tA\tshared\tl\tA\nB:shared\tB\tshared\tl\tB\nC:shared\tC\tshared\tl\tC\nD:shared\tD\tshared\tl\tD\n"
    );
    success(&[
        "pseudobulk",
        "--input",
        path(&merged.join("counts")),
        "--metadata",
        path(&merged.join("cells.tsv")),
        "--out",
        path(&groups),
    ]);
    fs::write(
        &samples,
        "sample_id\tcondition\nD\tcontrol\nA\ttreated\nC\tcontrol\nB\ttreated\n",
    )
    .unwrap();
    success(&[
        "differential",
        "--input",
        path(&groups),
        "--metadata",
        path(&samples),
        "--contrast",
        "condition,treated,control",
        "--out",
        path(&result),
        "--completion-manifest",
        path(&groups.join("done.json")),
    ]);
    let marker: serde_json::Value =
        serde_json::from_slice(&fs::read(groups.join("done.json")).unwrap()).unwrap();
    assert_eq!(marker["status"], "complete");
    assert_eq!(marker["outputs"].as_array().unwrap().len(), 1);
    let members = fs::read_to_string(groups.join("members.tsv")).unwrap();
    assert_eq!(members.lines().count(), 5);
    assert!(members.contains("\tA:shared\n"));
    let missing = groups.join("unpublished");
    let failed = cli(&[
        "differential",
        "--input",
        path(&groups),
        "--metadata",
        path(&samples),
        "--contrast",
        "condition,treated,control",
        "--out",
        path(&result),
        "--counts-out",
        path(&missing),
        "--design-out",
        path(&groups.join("unused.tsv")),
        "--completion-manifest",
        path(&groups.join("failed.json")),
    ]);
    assert!(!groups.join("failed.json").exists());
    assert!(!failed.status.success());
    assert!(!missing.exists() && !groups.join("unused.tsv").exists());
    let table = groups.join("groups.tsv");
    let stale = fs::read_to_string(&table)
        .unwrap()
        .replace("\tA\t", "\tX\t");
    fs::write(&table, stale).unwrap();
    let failure = cli(&[
        "differential",
        "--input",
        path(&groups),
        "--metadata",
        path(&samples),
        "--contrast",
        "condition,treated,control",
        "--allow-legacy",
        "--out",
        "-",
    ]);
    assert!(!failure.status.success());
    assert!(String::from_utf8_lossy(&failure.stderr).contains("groups.tsv disagrees"));
    let result = fs::read_to_string(result).unwrap();
    for (name, line) in ["a", "b"].into_iter().zip(result.lines().skip(1)) {
        let columns = line.split('\t').collect::<Vec<_>>();
        assert_eq!(&columns[..3], &[name, "2", "2"]);
        assert!((columns[6].parse::<f64>().unwrap() - 1.0 / 3.0).abs() < 1e-12);
        assert_eq!(&columns[8..], &["exact", "6"]);
    }
    assert_eq!(result.lines().count(), 3);
}
