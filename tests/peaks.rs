use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

use kira_atac::{
    cache::{Cache, CacheMetadata},
    fragment::{CoordinateState, Fragment},
};
use tempfile::{TempDir, tempdir};

struct Fixture {
    dir: TempDir,
}

impl Fixture {
    fn new(sizes: &str, fragments: Vec<Fragment>) -> Self {
        let fixture = Self {
            dir: tempdir().unwrap(),
        };
        fixture.write("genome.sizes", sizes);
        Cache::write_new(
            fixture.path("sample.katac"),
            &CacheMetadata {
                sample: "sample".into(),
                library: "library".into(),
                reference: "test".into(),
                coordinate_state: CoordinateState::Tn5Adjusted,
            },
            &fragments,
        )
        .unwrap();
        fixture
    }

    fn write(&self, name: &str, contents: &str) {
        fs::write(self.path(name), contents).unwrap();
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    fn peaks(&self, output: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(self.dir.path())
            .args([
                "call-peaks",
                "--input",
                "sample.katac",
                "--sizes",
                "genome.sizes",
                "--bin-size",
                "100",
                "--out",
                output,
            ])
            .args(args)
            .output()
            .unwrap()
    }

    fn result(&self, output: &str, args: &[&str]) -> String {
        let result = self.peaks(output, args);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr),
        );
        fs::read_to_string(self.path(output)).unwrap()
    }
}

fn fragment(barcode: String, start: u64, end: u64) -> Fragment {
    Fragment {
        contig: String::from("chr1"),
        start,
        end,
        barcode,
        // Insertion calls count fragment rows, even when support is greater than one.
        support: 9,
        strand: None,
    }
}

#[test]
fn local_peak_uses_callable_exposure_and_keeps_tested_and_refined_coordinates_separate() {
    let barcodes: Vec<_> = (0..20).map(|i| format!("chosen{i}")).collect();
    let mut fragments: Vec<_> = barcodes
        .iter()
        .map(|barcode| fragment(barcode.clone(), 200, 202))
        .collect();
    // Distinct rows in the selected cells where both endpoints are masked.
    fragments.extend(
        barcodes
            .iter()
            .map(|barcode| fragment(barcode.clone(), 224, 227)),
    );
    // A separate population with as many accessible insertions at a different locus.
    fragments.extend((0..20).map(|i| fragment(format!("other{i}"), 700, 702)));
    let fixture = Fixture::new("chr1\t1000\n", fragments);
    fixture.write("cells.tsv", &format!("{}\n", barcodes.join("\n")));
    fixture.write("blacklist.bed", "chr1\t220\t240\nchr1\t900\t1000\n");
    fixture.write("unmappable.bed", "chr1\t230\t245\n");

    let output = fixture.result(
        "local.bed",
        &[
            "--method",
            "local",
            "--background-radius",
            "100,200",
            "--blacklist",
            "blacklist.bed",
            "--unmappable",
            "unmappable.bed",
            "--barcodes",
            "cells.tsv",
        ],
    );
    let lines: Vec<_> = output.lines().collect();
    assert_eq!(lines.len(), 1, "{output}");
    let fields: Vec<_> = lines[0].split('\t').collect();
    assert_eq!(&fields[..5], &["chr1", "200", "202", "chr1:200-300", "40"]);
    assert_eq!(&fields[7..], &["200", "200", "300"]);

    // The merged mask removes 25 bases from the bin and its neighborhood.
    // At the limiting radius all 20 observations of either class fall in
    // the bin, so the exact binomial tail is simply (75/275)^20.
    let p = 2.0 * (75.0_f64 / 275.0).powi(20);
    let h9 = (1..=9).map(|i| 1.0 / f64::from(i)).sum::<f64>();
    let q = p * 9.0 * h9;
    assert!((fields[5].parse::<f64>().unwrap() / p - 1.0).abs() < 1e-12);
    assert!((fields[6].parse::<f64>().unwrap() / q - 1.0).abs() < 1e-12);
}

#[test]
fn local_test_rejects_a_high_rate_shared_with_nearby_flanks() {
    let fragments = (0..5)
        .flat_map(|bin| {
            (0..100).map(move |i| {
                fragment(
                    format!("cell{i}"),
                    300 + 100 * bin + 2 * (i % 50),
                    302 + 100 * bin + 2 * (i % 50),
                )
            })
        })
        .collect();
    let fixture = Fixture::new("chr1\t1000\nchr2\t9000\n", fragments);

    let implicit = fixture.result("default.bed", &[]);
    let explicit = fixture.result("fixed.bed", &["--method", "fixed-bin"]);
    assert_eq!(implicit, explicit);
    assert!(
        implicit
            .lines()
            .any(|line| line.starts_with("chr1\t500\t600\tchr1:500-600\t200\t")),
    );
    // At 100 bp the center and both flanks have identical insertion rates.
    // The 400 bp neighborhood alone would call the middle bin enriched.
    let small_and_large = fixture.result(
        "local.bed",
        &["--method", "local", "--background-radius", "100,400"],
    );
    assert!(
        !small_and_large
            .lines()
            .any(|line| line.split('\t').nth(3) == Some("chr1:500-600")),
    );
    let large_only = fixture.result(
        "large.bed",
        &["--method", "local", "--background-radius", "400"],
    );
    assert!(
        large_only
            .lines()
            .any(|line| line.split('\t').nth(3) == Some("chr1:500-600")),
    );
}

#[test]
fn local_peak_inputs_fail_for_inapplicable_options_missing_barcodes_and_wrong_contigs() {
    let fixture = Fixture::new("chr1\t1000\n", vec![fragment("known".into(), 90, 100)]);
    fixture.write("cells.tsv", "absent\n");
    fixture.write("mask.bed", "chr2\t10\t20\n");
    for (args, message) in [
        (&["--blacklist", "mask.bed"][..], "require --method local"),
        (
            &["--method", "local", "--blacklist", "mask.bed"][..],
            "outside the supplied genome",
        ),
        (
            &["--method", "local", "--barcodes", "cells.tsv"][..],
            "absent from cache",
        ),
    ] {
        let output = fixture.peaks("invalid.bed", args);
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains(message));
        assert!(!fixture.path("invalid.bed").exists());
    }
}

#[test]
fn local_peak_weights_apply_after_masks_and_use_the_two_endpoint_exposures() {
    let fragments = (0..20)
        .map(|i| fragment(format!("cell{i}"), 200, 202))
        .collect();
    let fixture = Fixture::new("chr1\t1000\n", fragments);
    fixture.write("mask.bed", "chr1\t220\t240\n");
    fixture.write(
        "weights.tsv",
        "chr1\t0\t200\t1\nchr1\t200\t300\t3\t5\nchr1\t300\t1000\t1\n",
    );
    let args = &[
        "--method",
        "local",
        "--background-radius",
        "100",
        "--background-weights",
        "weights.tsv",
        "--blacklist",
        "mask.bed",
    ];
    let output = fixture.result("weighted.bed", args);
    let fields: Vec<_> = output.trim_end().split('\t').collect();
    assert_eq!(&fields[..5], ["chr1", "200", "202", "chr1:200-300", "40"]);
    // The left endpoint sees 80 * 3 exposure units in the unmasked part
    // of the tested bin and 200 in the flanks. All 20 events are in the
    // bin, so the one-sided bound is the exact binomial tail p^20.
    // The right endpoint has a greater mass fraction and a larger tail.
    let p = 2.0 * (240.0_f64 / 440.0).powi(20);
    let q = p * 10.0 * (1..=10).map(|i| 1.0 / f64::from(i)).sum::<f64>();
    assert!((fields[5].parse::<f64>().unwrap() / p - 1.0).abs() < 1e-12);
    assert!((fields[6].parse::<f64>().unwrap() / q - 1.0).abs() < 1e-12);

    fixture.write(
        "weights.tsv",
        "chr1\t0\t200\t1\nchr1\t200\t300\t3000\nchr1\t300\t1000\t1\n",
    );
    assert!(fixture.result("higher_background.bed", args).is_empty());

    fixture.write("weights.tsv", "chr1\t0\t200\t1\nchr1\t201\t1000\t1\n");
    let failed = fixture.peaks("invalid_weights.bed", args);
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("without gaps or overlaps"));
    assert!(!fixture.path("invalid_weights.bed").exists());
}

#[test]
fn tested_boundaries_keep_the_same_summit_and_inference() {
    let fragments = (0..20)
        .map(|i| fragment(format!("cell{i}"), 200, 202))
        .collect();
    let fixture = Fixture::new("chr1\t1000\n", fragments);
    let refined = fixture.result("refined.bed", &["--method", "local"]);
    let tested = fixture.result(
        "tested.bed",
        &["--method", "local", "--peak-boundaries", "tested"],
    );
    let a: Vec<_> = refined.trim_end().split('\t').collect();
    let b: Vec<_> = tested.trim_end().split('\t').collect();
    assert_eq!(&a[..3], ["chr1", "200", "202"]);
    assert_eq!(&b[..3], ["chr1", "200", "300"]);
    assert_eq!(&a[3..], &b[3..]);
}

#[test]
fn local_blocks_include_flanking_endpoints_without_duplicate_calls() {
    let mut fragments = Vec::new();
    for i in 0..25 {
        fragments.push(fragment(format!("a{i}"), 9, 702));
        fragments.push(fragment(format!("b{i}"), 200, 201));
        fragments.push(fragment(format!("c{i}"), 299, 301));
    }
    let fixture = Fixture::new("chr1\t1000\n", fragments);
    fixture.write("mask.bed", "chr1\t239\t299\nchr1\t699\t700\n");
    fixture.write(
        "weights.tsv",
        "chr1\t0\t250\t1\t3\nchr1\t250\t430\t3\nchr1\t430\t1000\t1\n",
    );
    let common = [
        "--method",
        "local",
        "--background-radius",
        "100,208",
        "--background-weights",
        "weights.tsv",
        "--blacklist",
        "mask.bed",
        "--max-q",
        "1",
        "--min-insertions",
        "1",
    ];
    let all = fixture.result(
        "full.bed",
        &[&common[..], &["--local-block-bins", "100"]].concat(),
    );
    let one = fixture.result(
        "blocks.bed",
        &[&common[..], &["--local-block-bins", "1"]].concat(),
    );
    assert_eq!(one, all);
    let ids: Vec<_> = one
        .lines()
        .map(|row| row.split('\t').nth(3).unwrap())
        .collect();
    assert_eq!(
        ids,
        ["chr1:0-100", "chr1:200-300", "chr1:300-400", "chr1:700-800"]
    );
}

#[test]
fn grouped_adjusted_input_matches_global_cache_family_and_rejects_split_contigs() {
    let mut rows = Vec::new();
    let mut text = String::new();
    for chrom in ["chr2", "chr1"] {
        for i in 0..24 {
            let mut f = fragment(format!("c{i}"), 200, 202);
            f.contig = chrom.into();
            rows.push(f);
            text.push_str(&format!("{chrom}\t200\t202\tc{i}\t9\n"));
        }
    }
    let fixture = Fixture::new("chr1\t1000\nchr2\t1000\n", rows);
    fixture.write("selected","c0\nc1\nc2\nc3\nc4\nc5\nc6\nc7\nc8\nc9\nc10\nc11\nc12\nc13\nc14\nc15\nc16\nc17\nc18\nc19\n");
    let opts = [
        "--method",
        "local",
        "--barcodes",
        "selected",
        "--peak-boundaries",
        "tested",
    ];
    let expected = fixture.result("cache.bed", &opts);
    assert_eq!(expected.lines().count(), 2);
    fixture.write("raw.tsv", &text);
    let raw = |dest: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-atac"))
            .current_dir(fixture.dir.path())
            .args([
                "call-peaks",
                "--input",
                "raw.tsv",
                "--adjusted-fragments",
                "--sizes",
                "genome.sizes",
                "--bin-size",
                "100",
                "--out",
                dest,
            ])
            .args(opts)
            .output()
            .unwrap()
    };
    let output = raw("direct.bed");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        fs::read_to_string(fixture.path("direct.bed")).unwrap(),
        expected
    );
    fixture.write("raw.tsv", &format!("{text}chr2\t1\t2\tc0\t1\n"));
    assert!(!raw("bad.bed").status.success());
    assert!(!fixture.path("bad.bed").exists());
}

#[test]
fn calibrated_background_tail_is_shared_by_cache_and_stream_callers() {
    let fragments = (0..30)
        .map(|i| {
            let start = if i < 20 { 410 } else { 250 };
            fragment(format!("cell{i:02}"), start, start + 2)
        })
        .collect::<Vec<_>>();
    let text = fragments
        .iter()
        .map(|row| {
            format!(
                "chr1\t{}\t{}\t{}\t{}\n",
                row.start, row.end, row.barcode, row.support,
            )
        })
        .collect::<String>();
    let fixture = Fixture::new("chr1\t1000\n", fragments);
    fixture.write("adjusted.tsv", &text);
    let base = [
        "--method",
        "local",
        "--background-radius",
        "200",
        "--peak-boundaries",
        "tested",
    ];
    let nominal = fixture.result(
        "nominal.bed",
        &[base.as_slice(), &["--max-q", "0.01"]].concat(),
    );
    assert!(
        nominal
            .lines()
            .any(|line| line.starts_with("chr1\t400\t500\t"))
    );
    let adjusted = ["--background-rho", "0.05"];
    let corrected = fixture.result(
        "corrected.bed",
        &[base.as_slice(), &["--max-q", "0.01"], &adjusted].concat(),
    );
    assert!(corrected.is_empty());

    let options = [base.as_slice(), &["--max-q", "1"], &adjusted].concat();
    let cached = fixture.result("cached.bed", &options);
    let row = cached
        .lines()
        .find(|line| line.starts_with("chr1\t400\t500\t"))
        .unwrap();
    let fields: Vec<_> = row.split('\t').collect();
    let observed: f64 = fields[5].parse().unwrap();
    // Direct beta-binomial PMF sum for N=30, X>=20, a=3.8, b=15.2,
    // doubled for the two endpoint classes.
    assert!((observed - 0.001_292_001_778_120_186_4).abs() < 1e-14);
    let output = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(fixture.dir.path())
        .args([
            "call-peaks",
            "--input",
            "adjusted.tsv",
            "--adjusted-fragments",
            "--sizes",
            "genome.sizes",
            "--bin-size",
            "100",
            "--out",
            "grouped.bed",
        ])
        .args(&options)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        fs::read_to_string(fixture.path("grouped.bed")).unwrap(),
        cached
    );

    for rho in ["NaN", "-0.01", "1"] {
        let output = fixture.peaks(
            "invalid.bed",
            &[base.as_slice(), &["--background-rho", rho]].concat(),
        );
        assert!(!output.status.success());
        assert!(!fixture.path("invalid.bed").exists());
    }
}

#[test]
fn background_bounds_reserve_error_and_check_radius_coverage() {
    let fragments = (0..60)
        .map(|i| {
            let start = if i < 55 { 410 } else { 250 };
            fragment(format!("cell{i:02}"), start, start + 2)
        })
        .collect::<Vec<_>>();
    let text = fragments
        .iter()
        .map(|row| {
            format!(
                "chr1\t{}\t{}\t{}\t{}\n",
                row.start, row.end, row.barcode, row.support
            )
        })
        .collect::<String>();
    let fixture = Fixture::new("chr1\t1000\n", fragments);
    fixture.write("adjusted.tsv", &text);
    let bounds = "bin_size\t100\nradius\tleft_rho_upper\tright_rho_upper\n300\t0.02\t0.08\n200\t0.02\t0.08\n";
    fixture.write("bounds.tsv", &format!("calibration_error\t0\n{bounds}"));
    let base = [
        "--method",
        "local",
        "--background-radius",
        "200,300",
        "--max-q",
        "0.05",
        "--peak-boundaries",
        "tested",
        "--background-rho-bounds",
        "bounds.tsv",
    ];
    let conditional = fixture.result("conditional.bed", &base);
    fixture.write("bounds.tsv", &format!("calibration_error\t0.02\n{bounds}"));
    let unconditional = fixture.result("unconditional.bed", &base);
    let peak = |bed: &str| {
        let cols = bed
            .lines()
            .find(|line| line.starts_with("chr1\t400\t500\t"))
            .unwrap()
            .split('\t')
            .collect::<Vec<_>>();
        (
            cols[5].parse::<f64>().unwrap(),
            cols[6].parse::<f64>().unwrap(),
        )
    };
    let (p, q) = peak(&conditional);
    let (adjusted_p, adjusted_q) = peak(&unconditional);
    assert_eq!(p, adjusted_p);
    assert!((adjusted_q - (0.02 + 0.98 * q)).abs() < 1e-14);
    let output = Command::new(env!("CARGO_BIN_EXE_kira-atac"))
        .current_dir(fixture.dir.path())
        .args([
            "call-peaks",
            "--input",
            "adjusted.tsv",
            "--adjusted-fragments",
            "--sizes",
            "genome.sizes",
            "--bin-size",
            "100",
            "--out",
            "bounded-stream.bed",
        ])
        .args(base)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        fs::read_to_string(fixture.path("bounded-stream.bed")).unwrap(),
        unconditional
    );

    fixture.write("bounds.tsv", "calibration_error\t0.02\nbin_size\t100\nradius\tleft_rho_upper\tright_rho_upper\n200\t1\t1\n300\t1\t1\n");
    let empty = fixture.peaks("empty.bed", &base);
    assert!(empty.status.success());
    assert!(String::from_utf8_lossy(&empty.stderr).contains("check background transfer"));
    assert!(fs::read(fixture.path("empty.bed")).unwrap().is_empty());
    for invalid in ["NaN", "0.05", "1"] {
        fixture.write(
            "bounds.tsv",
            &format!("calibration_error\t{invalid}\n{bounds}"),
        );
        let output = fixture.peaks("invalid.bed", &base);
        assert!(!output.status.success());
        assert!(!fixture.path("invalid.bed").exists());
    }
    for rows in [
        "200\t0.02\t0.08\n",
        "200\t0.02\t0.08\n200\t0.02\t0.08\n",
        "200\t0.02\t0.08\n300\tNaN\t0.08\n",
        "200\t0.02\t0.08\n300\t0.02\t0.08\n400\t0.02\t0.08\n",
    ] {
        fixture.write(
            "bounds.tsv",
            &format!("calibration_error\t0.02\nbin_size\t100\nradius\tleft_rho_upper\tright_rho_upper\n{rows}"),
        );
        let output = fixture.peaks("invalid.bed", &base);
        assert!(!output.status.success());
        assert!(!fixture.path("invalid.bed").exists());
    }
}
