//! Process-local scratch accounting shared by all CLI stages and workers.
use std::io;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

static REMAINING: AtomicU64 = AtomicU64::new(u64::MAX);

/// Set once by the CLI before dispatch. Library users have no quota by default.
#[doc(hidden)]
pub fn configure_scratch(bytes: Option<u64>) {
    REMAINING.store(bytes.unwrap_or(u64::MAX), Relaxed);
}

/// Charge logical bytes before writing. Deleted spills do not replenish the
/// budget, so concurrent writers and multi-pass merges share one upper bound.
pub(crate) fn charge(bytes: u64) -> io::Result<()> {
    let mut old = REMAINING.load(Relaxed);
    while old != u64::MAX {
        let next = old
            .checked_sub(bytes)
            .ok_or_else(|| io::Error::other("scratch writes exceed --max-temp-bytes"))?;
        match REMAINING.compare_exchange_weak(old, next, Relaxed, Relaxed) {
            Ok(_) => break,
            Err(current) => old = current,
        }
    }
    Ok(())
}
