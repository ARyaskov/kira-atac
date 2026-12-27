//! Apply frozen thresholds without re-estimating them on the target library.
use super::CellQc;
use crate::{Error, Result, fragment::valid_identifier};
use std::{fs::File, path::Path};

#[derive(serde::Deserialize, serde::Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Model {
    schema_version: u32,
    training_library: String,
    label_source: String,
    minimum_hits: u64,
    minimum_frip_percent: u32,
    training_cells: u64,
    training_background: u64,
    training_fpr_upper: f64,
    maximum_fpr: f64,
    confidence: f64,
}

impl Model {
    pub(super) fn load(path: &Path, target: Option<&str>) -> Result<Self> {
        let model: Self = serde_json::from_reader(std::io::BufReader::new(File::open(path)?))
            .map_err(|e| Error::Invalid(format!("invalid cell calibration: {e}")))?;
        let probability = |x: f64| x > 0.0 && x < 1.0;
        if model.schema_version != 1
            || !valid_identifier(&model.training_library)
            || !valid_identifier(&model.label_source)
            || model.minimum_hits == 0
            || model.minimum_frip_percent > 100
            || model.training_cells == 0
            || model.training_background == 0
            || !probability(model.confidence)
            || !probability(model.maximum_fpr)
            || !probability(model.training_fpr_upper)
            || model.training_fpr_upper > model.maximum_fpr
        {
            return Err(Error::Invalid(
                "invalid thresholds or provenance in cell calibration".into(),
            ));
        }
        if !target.is_some_and(|id| valid_identifier(id) && id != model.training_library) {
            return Err(Error::Invalid(
                "cell calibration requires a distinct application library".into(),
            ));
        }
        Ok(model)
    }

    pub(super) fn accepts(&self, cell: &CellQc) -> bool {
        cell.fragments_in_peaks.is_some_and(|hits| {
            hits >= self.minimum_hits
                && u128::from(hits) * 100
                    >= u128::from(self.minimum_frip_percent) * u128::from(cell.fragments)
        })
    }
}
