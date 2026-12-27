use std::{fs, process::Command};
#[test]
fn bgzf_indexes_are_queryable_at_half_open_boundaries() {
    if ["bgzip", "tabix"]
        .iter()
        .any(|cmd| Command::new(cmd).arg("--version").output().is_err())
    {
        eprintln!("HTSlib utilities unavailable");
        return;
    }
    let d = tempfile::tempdir().unwrap();
    let root = d.path();
    let run = |index: &str, out: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(root)
            .args([
                "index-fragments",
                "--input",
                "in",
                "--output",
                out,
                "--index",
                index,
            ])
            .output()
            .unwrap()
    };
    fs::write(
        root.join("in"),
        "#assembly=test\nc\t0\t10\tA\t1\nc\t10\t11\tB\t2\n",
    )
    .unwrap();
    for kind in ["tbi", "csi"] {
        let out = format!("{kind}.gz");
        let r = run(kind, &out);
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        let result = Command::new("tabix")
            .current_dir(root)
            .args(["-h", &out, "c:11-11"])
            .output()
            .unwrap();
        assert_eq!(result.stdout, b"#assembly=test\nc\t10\t11\tB\t2\n");
        assert!(!run(kind, &out).status.success());
    }
    fs::write(root.join("in"), "c\t10\t11\tB\t2\nc\t0\t10\tA\t1\n").unwrap();
    assert!(!run("tbi", "bad.gz").status.success());
    assert!(!root.join("bad.gz").exists() && !root.join("bad.gz.tbi").exists());
}
