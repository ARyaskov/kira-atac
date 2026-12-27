//! Shared sparse matrix input limits across the CLI.
use super::*;

#[derive(Args, Clone, Copy)]
pub(super) struct ResourceLimits {
    /// Fail at checkpoints when process peak RSS exceeds this many bytes (macOS/Linux).
    #[arg(long, global = true)]
    max_rss_bytes: Option<u64>,
    /// Cap cumulative scratch bytes across sort, cache, matrix and score stages.
    #[arg(long, global = true)]
    max_temp_bytes: Option<u64>,
    /// Cap each ordered Matrix Market scratch body, in bytes.
    #[arg(long, global = true)]
    max_spool_bytes: Option<u64>,
    /// Cap configured sorting and LSI workspace budgets, in bytes.
    #[arg(long, global = true)]
    memory_budget: Option<usize>,
    /// Cap matrix and differential worker pools.
    #[arg(long, global = true)]
    max_workers: Option<usize>,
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
    pub(super) fn spool(self, blocks: matrix::Blocks) -> matrix::SpoolOptions {
        matrix::SpoolOptions {
            blocks,
            max_bytes: self.max_spool_bytes.unwrap_or(u64::MAX),
        }
    }
    pub(super) fn memory(self, value: usize) -> usize {
        value.min(self.memory_budget.unwrap_or(usize::MAX))
    }
    pub(super) fn apply(self, cmd: &mut Command) -> Result<()> {
        if self.max_rss_bytes == Some(0)
            || self.max_temp_bytes == Some(0)
            || self.max_workers == Some(0)
            || self.memory_budget == Some(0)
            || self.max_spool_bytes == Some(0)
        {
            return Err(invalid("resource limits must be positive"));
        }
        kira_atac::resources::configure_rss(self.max_rss_bytes)?;
        kira_atac::resources::configure_scratch(self.max_temp_bytes);
        let workers = self.max_workers.unwrap_or(usize::MAX);
        match cmd {
            Command::Run(o) => {
                o.blocks.threads = o.blocks.threads.min(workers);
                o.stream.sort_memory = self.memory(o.stream.sort_memory);
            }
            Command::Matrix { blocks, .. } => blocks.threads = blocks.threads.min(workers),
            Command::Differential { design, .. } => {
                design.permutation_threads = design.permutation_threads.min(workers)
            }
            Command::Fragments { policy, .. } => {
                policy.alignment_sort_memory = self.memory(policy.alignment_sort_memory)
            }
            Command::ImportFragments { stream, .. } => {
                stream.sort_memory = self.memory(stream.sort_memory)
            }
            Command::SortFragments(o) | Command::Dedup(o) => o.run_bytes = self.memory(o.run_bytes),
            Command::Lsi { memory_limit, .. }
            | Command::FitLsi { memory_limit, .. }
            | Command::Project { memory_limit, .. } => *memory_limit = self.memory(*memory_limit),
            _ => {}
        }
        Ok(())
    }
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
