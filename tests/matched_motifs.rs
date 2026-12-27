use std::{
    collections::BTreeMap, fmt::Write as _, fs, io::Write as _, path::Path, process::Command,
};

use kira_atac::Result;

const HEADER: &str = "peak_id\tgc\twidth\taccessibility\tmappability\tpromoter\n";

fn example(root: &Path, reversed: bool) -> Result<()> {
    let mut ids = Vec::new();
    let mut features = Vec::new();
    let mut selected = Vec::new();
    let mut occurrences = Vec::new();
    for index in 0..32 {
        let id = format!("peak-{index:02}");
        let covariates = match index {
            0..4 => "0.81\t220\t120\t0.89\t1",
            4..8 => "0.82\t240\t121\t0.88\t1",
            8 => "0.11\t240\t121\t0.88\t1",
            9 => "0.82\t800\t121\t0.88\t1",
            10 => "0.82\t240\t4\t0.88\t1",
            11 => "0.82\t240\t121\t0.28\t1",
            _ => "0.82\t240\t121\t0.88\t0",
        };
        features.push(format!("{id}\t{covariates}\n"));
        if index < 4 {
            selected.push(id.clone());
            occurrences.push(format!("{id}\tenriched\n"));
        }
        if index < 8 {
            occurrences.push(format!("{id}\tconfounded\n"));
        }
        if index == 12 {
            occurrences.push(format!("{id}\toutside\n"));
        }
        ids.push(id);
    }
    if reversed {
        ids.reverse();
        features.reverse();
        selected.reverse();
        occurrences.reverse();
    }
    fs::write(root.join("background"), ids.join("\n"))?;
    fs::write(root.join("selected"), selected.join("\n"))?;
    fs::write(
        root.join("covariates"),
        format!("{HEADER}{}", features.concat()),
    )?;
    fs::write(
        root.join("occurrences"),
        format!("peak_id\tmotif_id\n{}", occurrences.concat()),
    )?;
    Ok(())
}

fn run(directory: &Path, out: &str, extra: &[&str], expected: bool) -> Result<String> {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(directory)
        .args([
            "motif-enrichment",
            "--background",
            "background",
            "--selected",
            "selected",
            "--occurrences",
            "occurrences",
            "--out",
            out,
        ])
        .args(extra)
        .output()?;
    assert_eq!(
        output.status.success(),
        expected,
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(String::from_utf8_lossy(&output.stderr).into_owned())
}

fn rows(contents: &str) -> BTreeMap<&str, Vec<&str>> {
    contents
        .lines()
        .filter(|line| !line.starts_with('#'))
        .skip(1)
        .map(|line| {
            let mut columns = line.split('\t');
            (columns.next().unwrap(), columns.collect())
        })
        .collect()
}

#[test]
fn conditional_enrichment_detects_signal_and_controls_five_covariates() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path();
    example(path, false)?;
    run(path, "classic", &[], true)?;
    let classic_output = fs::read_to_string(path.join("classic"))?;
    let classic = rows(&classic_output);
    assert!((classic["confounded"][4].parse::<f64>().unwrap() - 70.0 / 35_960.0).abs() < 1e-14);
    let matched = [
        "--peak-covariates",
        "covariates",
        "--permutations",
        "19999",
        "--seed",
        "81",
    ];
    run(
        path,
        "matched",
        &[&matched[..], &["--balance-out", "balance"]].concat(),
        true,
    )?;
    let output = fs::read_to_string(path.join("matched"))?;
    let balance = fs::read_to_string(path.join("balance"))?;
    let result = rows(&output);
    assert_eq!(result["confounded"], ["8", "4", "8", "4", "1", "1"]);
    assert_eq!(result["outside"], ["8", "4", "0", "0", "1", "1"]);
    // Exact enumeration of choosing four labels among eight matched peaks
    // gives one successful labeling out of 70. Allow Monte Carlo error.
    let estimate = result["enriched"][4].parse::<f64>().unwrap();
    let exact = 1.0 / 70.0;
    assert!((estimate - exact).abs() < 0.004);
    assert_eq!(
        result["enriched"][5].parse::<f64>().unwrap(),
        estimate * 3.0
    );
    let summary = rows(&balance);
    assert_eq!(&summary["gc"][..4], ["4", "28", "4", "1"]);
    assert_eq!(summary["promoter"][4], "1");
    assert!((summary["promoter"][5].parse::<f64>().unwrap() - 8.0 / 28.0).abs() < 1e-14);
    assert_eq!(summary["promoter"][6], "1");
    assert_eq!(summary["promoter"][8], "0");
    example(path, true)?;
    run(
        path,
        "reordered",
        &[&matched[..], &["--balance-out", "reordered_balance"]].concat(),
        true,
    )?;
    assert_eq!(fs::read_to_string(path.join("reordered"))?, output);
    assert_eq!(fs::read_to_string(path.join("reordered_balance"))?, balance);
    Ok(())
}

#[test]
fn missing_duplicate_or_incomparable_covariates_fail_before_creating_outputs() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path();
    example(path, false)?;
    let parameters = [
        "--peak-covariates",
        "covariates",
        "--balance-out",
        "balance",
    ];
    let covariates = path.join("covariates");
    let original = fs::read_to_string(&covariates)?;
    fs::write(
        &covariates,
        original.lines().take(32).collect::<Vec<_>>().join("\n"),
    )?;
    assert!(run(path, "result", &parameters, false)?.contains("missing covariates"));
    fs::write(&covariates, &original)?;
    writeln!(
        fs::OpenOptions::new().append(true).open(&covariates)?,
        "peak-00\t0.81\t220\t120\t0.89\t1"
    )?;
    assert!(run(path, "result", &parameters, false)?.contains("duplicate covariates"));
    fs::write(&covariates, original.replace("0.81\t220", "0.99\t220"))?;
    assert!(run(path, "result", &parameters, false)?.contains("no matched control"));
    assert!(!path.join("result").exists());
    assert!(!path.join("balance").exists());
    Ok(())
}

#[test]
fn permutations_preserve_each_stratums_selected_count() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let root = directory.path();
    let mut features = String::from(HEADER);
    let mut ids = String::new();
    let mut occurrences = String::from("peak_id\tmotif_id\n");
    let mut selected = String::new();
    for index in 0..11 {
        let peak = format!("peak-{index:02}");
        let gc = if index < 5 { "0.20" } else { "0.80" };
        writeln!(&mut ids, "{peak}").unwrap();
        writeln!(&mut features, "{peak}\t{gc}\t200\t120\t0.85\t0").unwrap();
        if [0, 5, 6, 7].contains(&index) {
            writeln!(&mut selected, "{peak}").unwrap();
            writeln!(&mut occurrences, "{peak}\tenriched").unwrap();
        }
    }
    fs::write(root.join("background"), ids)?;
    fs::write(root.join("selected"), selected)?;
    fs::write(root.join("occurrences"), occurrences)?;
    fs::write(root.join("covariates"), features)?;
    run(
        root,
        "result",
        &[
            "--peak-covariates",
            "covariates",
            "--permutations",
            "49999",
            "--seed",
            "93",
        ],
        true,
    )?;
    let output = fs::read_to_string(root.join("result"))?;
    let estimate = rows(&output)["enriched"][4].parse::<f64>().unwrap();
    // The exact conditional probability is (1 / 5) * (1 / 20) = 0.01.
    // Uniformly pooling all eleven peaks gives 1 / 330 instead.
    assert!((estimate - 0.01).abs() < 0.002);
    Ok(())
}

#[test]
fn declared_motif_panel_counts_zero_hit_hypotheses_in_both_tests() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path();
    example(path, false)?;
    fs::write(
        path.join("occurrences"),
        "peak_id\tmotif_id\npeak-00\tx\npeak-01\tx\npeak-02\tx\npeak-03\tx\n",
    )?;
    fs::write(path.join("panel"), "x\ny\nz\n")?;
    for (mode, extra) in [
        ("classic", &[][..]),
        (
            "matched",
            &["--peak-covariates", "covariates", "--permutations", "19999"][..],
        ),
    ] {
        run(
            path,
            mode,
            &[extra, &["--motif-universe", "panel"]].concat(),
            true,
        )?;
        let result = fs::read_to_string(path.join(mode))?;
        let rows = rows(&result);
        assert_eq!(rows.len(), 3);
        assert_eq!(&rows["y"][2..], ["0", "0", "1", "1"]);
        assert_eq!(&rows["z"][2..], ["0", "0", "1", "1"]);
        let p = rows["x"][4].parse::<f64>().unwrap();
        let q = rows["x"][5].parse::<f64>().unwrap();
        assert!(p < 0.03 && (q - 3.0 * p).abs() < 1e-14);
    }
    fs::write(path.join("panel"), "clear\n")?;
    assert!(
        run(path, "outside", &["--motif-universe", "panel"], false)?.contains("outside the panel")
    );
    assert!(!path.join("outside").exists());
    Ok(())
}

#[test]
fn balance_distinguishes_different_constant_groups_from_equal_constants() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path();
    fs::write(path.join("background"), "s1\ns2\nc1\nc2\n")?;
    fs::write(path.join("selected"), "s1\ns2\n")?;
    fs::write(path.join("occurrences"), "peak_id\tmotif_id\ns1\tx\n")?;
    fs::write(
        path.join("covariates"),
        format!(
            "{HEADER}s1\t0.21\t200\t1\t0.85\t0\ns2\t0.21\t200\t1\t0.85\t0\nc1\t0.29\t200\t1\t0.85\t0\nc2\t0.29\t200\t1\t0.85\t0\n"
        ),
    )?;
    run(
        path,
        "result",
        &[
            "--peak-covariates",
            "covariates",
            "--balance-out",
            "balance",
        ],
        true,
    )?;
    let result = fs::read_to_string(path.join("balance"))?;
    let report = rows(&result);
    assert_eq!(&report["gc"][7..9], ["NA", "NA"]);
    assert!((report["gc"][10].parse::<f64>().unwrap() + 0.08).abs() < 1e-14);
    assert_eq!(
        &report["gc"][11..],
        ["different_constants", "different_constants"]
    );
    assert_eq!(
        &report["promoter"][11..],
        ["equal_constants", "equal_constants"]
    );
    Ok(())
}
