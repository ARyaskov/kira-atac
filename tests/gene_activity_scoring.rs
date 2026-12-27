use std::{fs, path::Path, process::Command};

fn cli(root: &Path, args: &[&str]) {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn gene_scores_use_unique_assignments_alternative_tss_and_links() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    fs::write(root.join("sizes.txt"), "chr1\t100\n").unwrap();
    fs::write(
        root.join("genes.bed"),
        "chr1\t10\t30\tleft\t0\t+\nchr1\t20\t50\tright\t0\t-\n",
    )
    .unwrap();
    fs::write(root.join("tss.bed"), "chr1\t24\t25\tleft\t0\t+\n").unwrap();
    fs::write(
        root.join("links.tsv"),
        "chr1\t60\t61\tleft\t0.25\nchr1\t60\t61\tleft\t0.5\n",
    )
    .unwrap();
    fs::write(
        root.join("fragments.tsv"),
        "chr1\t8\t26\tA\t1\nchr1\t49\t50\tB\t1\nchr1\t60\t61\tA\t1\n",
    )
    .unwrap();
    cli(
        root,
        &[
            "import-fragments",
            "--input",
            "fragments.tsv",
            "--out",
            "input.katac",
            "--sample",
            "sample",
            "--library",
            "library",
            "--reference",
            "fixture",
            "--sizes",
            "sizes.txt",
            "--coordinates",
            "tn5-adjusted",
        ],
    );
    let base = [
        "gene-activity",
        "--input",
        "input.katac",
        "--genes",
        "genes.bed",
        "--sizes",
        "sizes.txt",
        "--upstream",
        "4",
    ];
    cli(root, &[base.as_slice(), &["--out", "legacy"]].concat());
    let counts = fs::read_to_string(root.join("legacy/activity.mtx")).unwrap();
    assert_eq!(
        counts.lines().next(),
        Some("%%MatrixMarket matrix coordinate integer general")
    );

    let weighted = [
        "--counting",
        "insertion",
        "--decay-bases",
        "10",
        "--alternative-tss",
        "tss.bed",
        "--peak-gene-links",
        "links.tsv",
    ];
    for (name, mode) in [("reject", "discard"), ("divide", "split")] {
        cli(
            root,
            &[
                base.as_slice(),
                weighted.as_slice(),
                &["--out", name, "--ambiguous-cuts", mode],
            ]
            .concat(),
        );
        let matrix = fs::read_to_string(root.join(name).join("activity.mtx")).unwrap();
        let mut lines = matrix.lines();
        assert_eq!(
            lines.next(),
            Some("%%MatrixMarket matrix coordinate real general")
        );
        assert_eq!(
            lines.next(),
            Some(if mode == "discard" { "2 2 2" } else { "2 2 3" })
        );
        let mut observed = [[0.0; 2]; 2];
        for entry in lines {
            let fields: Vec<_> = entry.split_whitespace().collect();
            let gene = fields[0].parse::<usize>().unwrap() - 1;
            let cell = fields[1].parse::<usize>().unwrap() - 1;
            observed[gene][cell] = fields[2].parse::<f64>().unwrap();
        }
        let linked_left = (-0.2_f64).exp() + (-3.6_f64).exp();
        let (assigned_left, assigned_right) = if mode == "discard" {
            (0.0, 0.0)
        } else {
            ((-0.1_f64).exp() * 0.5, (-2.4_f64).exp() * 0.5)
        };
        assert!((observed[0][0] - linked_left - assigned_left).abs() < 1e-12);
        assert!((observed[1][0] - assigned_right).abs() < 1e-12);
        assert_eq!(observed[0][1], 0.0);
        assert_eq!(observed[1][1], 2.0);
        assert_eq!(
            fs::read_to_string(root.join(name).join("barcodes.tsv")).unwrap(),
            "A\nB\n"
        );
        let metadata = fs::read_to_string(root.join(name).join("activity_metadata.json")).unwrap();
        assert!(metadata.contains("weighted_tn5_insertions"));
        assert!(metadata.contains(mode));
    }

    fs::write(root.join("aliases.tsv"), "1\tchr1\n").unwrap();
    for file in ["genes.bed", "tss.bed", "links.tsv"] {
        let content = fs::read_to_string(root.join(file))
            .unwrap()
            .replace("chr1\t", "1\t");
        let header = if file == "links.tsv" {
            "contig\tstart\tend\tgene_id\tweight\n"
        } else {
            ""
        };
        fs::write(root.join(file), format!("{header}{content}")).unwrap();
    }
    cli(
        root,
        &[
            base.as_slice(),
            weighted.as_slice(),
            &[
                "--out",
                "translated",
                "--ambiguous-cuts",
                "split",
                "--contig-aliases",
                "aliases.tsv",
            ],
        ]
        .concat(),
    );
    for file in ["activity.mtx", "barcodes.tsv", "gene_regions.bed"] {
        assert_eq!(
            fs::read(root.join("translated").join(file)).unwrap(),
            fs::read(root.join("divide").join(file)).unwrap(),
        );
    }
}
