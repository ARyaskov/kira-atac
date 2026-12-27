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
