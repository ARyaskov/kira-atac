//! Assay-specific plate calibration with measured, deliberately empty wells.
use crate::{Error, Result, fragment::valid_identifier};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufWriter, Write},
    path::Path,
};

fn invalid(msg: &str) -> Error {
    Error::Invalid(msg.into())
}

fn depths(reader: impl BufRead, limit: usize) -> Result<BTreeMap<(String, String), u64>> {
    let mut lines = reader.lines();
    if lines.next().transpose()?.as_deref() != Some("library\tbarcode\tnuclear_pairs") {
        return Err(invalid(
            "expected library, barcode and nuclear_pairs columns",
        ));
    }
    let mut rows = BTreeMap::new();
    for (i, line) in lines.enumerate() {
        crate::resources::checkpoint(i)?;
        if i >= limit {
            return Err(invalid("well table exceeds axis limit"));
        }
        let line = line?;
        let mut fields = line.split('\t');
        let library = fields.next().unwrap_or_default();
        let barcode = fields.next().unwrap_or_default();
        let depth = fields
            .next()
            .and_then(|s| s.parse::<u64>().ok())
            .ok_or_else(|| invalid("invalid nuclear pair count"))?;
        if !valid_identifier(library)
            || !valid_identifier(barcode)
            || fields.next().is_some()
            || rows
                .insert((library.to_owned(), barcode.to_owned()), depth)
                .is_some()
        {
            return Err(invalid("invalid or duplicate well identifier"));
        }
    }
    if rows.is_empty() {
        return Err(invalid("empty well table"));
    }
    Ok(rows)
}

/// Keep all target wells in the denominator. Ties with any maximum-depth
/// negative control are excluded. Never treat read FRiP as fragment FRiP.
pub fn call_wells(
    target: impl BufRead,
    controls: impl BufRead,
    directory: &Path,
    limit: usize,
) -> Result<()> {
    let negatives = depths(controls, limit)?;
    let rows = depths(target, limit)?;
    let libraries: BTreeSet<_> = negatives.keys().map(|(library, _)| library).collect();
    let library = &rows.first_key_value().expect("nonempty target").0.0;
    if libraries.contains(library) || rows.keys().any(|(id, _)| id != library) {
        return Err(invalid(
            "provide one target library absent from the controls",
        ));
    }
    let maximum = *negatives.values().max().expect("nonempty controls");
    let mut decisions = BufWriter::new(File::create(directory.join("well_decisions.tsv"))?);
    let mut barcodes = BufWriter::new(File::create(directory.join("barcodes.tsv"))?);
    writeln!(
        decisions,
        "library\tbarcode\tnuclear_pairs\tabove_empty_maximum"
    )?;
    let mut count = 0;
    for ((_, name), depth) in &rows {
        let keep = *depth > maximum;
        writeln!(decisions, "{library}\t{name}\t{depth}\t{keep}")?;
        if keep {
            writeln!(barcodes, "{name}")?;
            count += 1;
        }
    }
    decisions.flush()?;
    barcodes.flush()?;
    let summary = serde_json::json!({
        "method":"strict_empty_well_maximum","library":library,
        "control_libraries":libraries,"empty_wells":negatives.len(),
        "maximum_empty_nuclear_pairs":maximum,"observed_wells":rows.len(),
        "selected_wells":count,"exchangeable_null_rank_floor":1.0/(negatives.len() as f64+1.0)
    });
    std::fs::write(
        directory.join("well_selection.json"),
        format!("{summary}\n"),
    )?;
    eprintln!("warning: plate depth selection does not establish occupancy, singlet status or FDR");
    Ok(())
}
