use std::{fs, process::Command};

#[test]
fn physical_well_calibration_is_library_scoped_and_conservative_at_ties() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let header = "library\tbarcode\tnuclear_pairs\n";
    fs::write(root.join("controls"), format!("{header}a\tx\t0\nb\tx\t9\n")).unwrap();
    let run = |target: &str, dest: &str| {
        fs::write(root.join("in"), format!("{header}{target}")).unwrap();
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args([
                "call-wells",
                "--input",
                "in",
                "--empty-wells",
                "controls",
                "--out",
                dest,
            ])
            .output()
            .unwrap()
    };
    for bad in [
        "",
        "a\tx\t10\n",
        "c\tx\t1\nc\tx\t2\n",
        "c\tx\t10\nd\ty\t20\n",
        "c\tx\t1.5\n",
    ] {
        assert!(!run(bad, "bad").status.success());
        assert!(!root.join("bad").exists());
    }
    let out = run("c\tz\t0\nc\tx\t10\nc\ty\t9\n", "out");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(root.join("out/barcodes.tsv")).unwrap(),
        "x\n"
    );
    let rows = fs::read_to_string(root.join("out/well_decisions.tsv")).unwrap();
    assert!(rows.contains("c\ty\t9\tfalse\nc\tz\t0\tfalse\n"));
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(root.join("out/well_selection.json")).unwrap()).unwrap();
    assert_eq!(summary["empty_wells"], 2);
    assert_eq!(summary["observed_wells"], 3);
    assert_eq!(summary["selected_wells"], 1);
}
