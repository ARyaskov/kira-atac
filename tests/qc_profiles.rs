use std::{fs, process::Command};
#[test]
fn signac_boundary_and_zero_flank_are_explicitly_opt_in() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let run = |args: &[&str]| {
        let r = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args(args)
            .output()
            .unwrap();
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    };
    fs::write(root.join("f"), "c\t3000\t3147\tA\t1\nc\t3950\t3951\tB\t1\n").unwrap();
    fs::write(root.join("sizes"), "c\t7000\n").unwrap();
    fs::write(root.join("tss"), "c\t3000\t3001\tt\t0\t+\n").unwrap();
    run(&[
        "import-fragments",
        "--input",
        "f",
        "--out",
        "c",
        "--reference",
        "r",
        "--sample",
        "s",
        "--library",
        "l",
        "--coordinates",
        "tn5-adjusted",
    ]);
    fs::write(root.join("cohort"), "B\n").unwrap();
    run(&[
        "qc",
        "--qc-profile",
        "signac-fast",
        "--input",
        "c",
        "--tss",
        "tss",
        "--sizes",
        "sizes",
        "--tss-cohort",
        "cohort",
        "--out",
        "selected",
    ]);
    let text = fs::read_to_string(root.join("selected/cells.tsv")).unwrap();
    let row = text.lines().nth(1).unwrap().split('\t').collect::<Vec<_>>();
    assert!((row[23].parse::<f64>().unwrap() - 200. / 1001.).abs() < 1e-10);
    assert_eq!(row[24], "true");
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(root.join("selected/summary.json")).unwrap()).unwrap();
    assert_eq!(summary["tss_cohort_size"], 1);
    for name in ["native", "signac-fast", "archr"] {
        run(&[
            "qc",
            "--qc-profile",
            name,
            "--input",
            "c",
            "--tss",
            "tss",
            "--sizes",
            "sizes",
            "--out",
            name,
        ]);
        let output = fs::read_to_string(root.join(name).join("cells.tsv")).unwrap();
        let summary: serde_json::Value =
            serde_json::from_slice(&fs::read(root.join(name).join("summary.json")).unwrap())
                .unwrap();
        assert_eq!(summary["qc_profile"], name);
        let start = match name {
            "signac-fast" => 901,
            "archr" => 1901,
            _ => 900,
        };
        assert_eq!(summary["tss_windows"]["flank_start"], start);
        let fields: Vec<_> = output.lines().nth(1).unwrap().split('\t').collect();
        let names: Vec<_> = output.lines().next().unwrap().split('\t').collect();
        let get = |s: &str| fields[names.iter().position(|&x| x == s).unwrap()];
        if name == "signac-fast" {
            assert_eq!(get("mononucleosome_fragments"), "0");
            assert!((get("tss_enrichment").parse::<f64>().unwrap() - 400. / 1001.).abs() < 1e-10);
        } else {
            assert_eq!(get("mononucleosome_fragments"), "1");
            assert_eq!(get("tss_enrichment"), "NA");
        }
    }
}

#[test]
fn archr_tss_uses_a_density_floor_and_collapses_unstranded_sites() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let run = |args: &[&str]| {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args(args)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    };
    fs::write(root.join("sizes"), "c\t10000\n").unwrap();
    fs::write(root.join("peaks.bed"), "c\t3900\t4100\tcenter\n").unwrap();
    fs::write(
        root.join("tss.bed"),
        "c\t4000\t4001\ta\t0\t+\nc\t4000\t4001\tb\t0\t-\n",
    )
    .unwrap();
    // A contributes two center cuts without flank cuts. B has two center
    // cuts and 40 flank cuts from 20 distinct rows.
    let mut fragments = String::from("c\t3999\t4002\tA\t1\nc\t4000\t4002\tB\t1\n");
    for i in 0..20 {
        fragments.push_str(&format!("c\t{}\t{}\tB\t1\n", 6000 - 2 * i, 6001 - 2 * i));
    }
    fs::write(root.join("f"), fragments).unwrap();
    run(&[
        "import-fragments",
        "--input",
        "f",
        "--out",
        "cache",
        "--sample",
        "s",
        "--library",
        "l",
        "--reference",
        "r",
        "--coordinates",
        "tn5-adjusted",
    ]);
    for profile in ["archr", "archr-tss"] {
        run(&[
            "qc",
            "--qc-profile",
            profile,
            "--input",
            "cache",
            "--tss",
            "tss.bed",
            "--sizes",
            "sizes",
            "--out",
            profile,
        ]);
    }
    run(&[
        "run",
        "--fragments",
        "f",
        "--sample",
        "s",
        "--library",
        "l",
        "--reference",
        "r",
        "--coordinates",
        "tn5-adjusted",
        "--tss",
        "tss.bed",
        "--sizes",
        "sizes",
        "--peaks",
        "peaks.bed",
        "--qc-profile",
        "archr-tss",
        "--out",
        "workflow",
    ]);
    let legacy = fs::read_to_string(root.join("archr/cells.tsv")).unwrap();
    let scored = fs::read_to_string(root.join("archr-tss/cells.tsv")).unwrap();
    let rows = scored
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let field = |name| rows[0].iter().position(|value| *value == name).unwrap();
    assert_eq!(
        legacy
            .lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .nth(field("tss_enrichment")),
        Some("NA")
    );
    assert_eq!(rows[1][field("tss_center_insertions")], "2");
    assert_eq!(rows[2][field("tss_flank_insertions")], "40");
    assert_eq!(rows[1][field("tss_enrichment")], "0.198");
    assert_eq!(rows[2][field("tss_enrichment")], "0.099");
    let workflow = fs::read_to_string(root.join("workflow/qc/cells.tsv")).unwrap();
    let workflows_rows = workflow
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>());
    for (expected, actual) in rows.iter().zip(workflows_rows) {
        for name in [
            "barcode",
            "tss_center_insertions",
            "tss_flank_insertions",
            "tss_enrichment",
        ] {
            assert_eq!(expected[field(name)], actual[field(name)]);
        }
    }
}
