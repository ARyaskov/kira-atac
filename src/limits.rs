//! Shared sparse matrix input limits across the CLI.
use super::*;

#[derive(Args, Clone, Copy)]
pub(super) struct ResourceLimits {
    /// Maximum number of stored entries per imported matrix.
    #[arg(long, global = true, default_value_t = 100_000_000)]
    max_entries: usize,
    /// Maximum length of either imported axis.
    #[arg(
        long,
        global = true,
        alias = "max-axis-len",
        default_value_t = 10_000_000
    )]
    max_axis: usize,
}
impl ResourceLimits {
    pub(super) fn read(self) -> Result<kira_scio::ReadLimits> {
        if self.max_entries == 0 || self.max_axis == 0 {
            return Err(invalid("matrix entry and axis limits must be positive"));
        }
        Ok(kira_scio::ReadLimits {
            max_entries: self.max_entries,
            max_axis_len: self.max_axis,
            ..Default::default()
        })
    }
}
