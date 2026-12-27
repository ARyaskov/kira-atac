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

static MAX_RSS: AtomicU64 = AtomicU64::new(u64::MAX);

/// Configure the peak-resident-set guard before starting the command.
#[doc(hidden)]
pub fn configure_rss(bytes: Option<u64>) -> io::Result<()> {
    MAX_RSS.store(bytes.unwrap_or(u64::MAX), Relaxed);
    check_rss()
}

#[cfg(any(target_os = "macos", target_os = "linux"))]
fn peak_bytes() -> io::Result<u64> {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // SAFETY: getrusage writes one rusage to the supplied aligned pointer.
    // On failure the storage is never read.
    let usage = unsafe {
        if libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) != 0 {
            return Err(io::Error::last_os_error());
        }
        usage.assume_init()
    };
    let raw = u64::try_from(usage.ru_maxrss).map_err(io::Error::other)?;
    Ok(if cfg!(target_os = "linux") {
        raw.saturating_mul(1024)
    } else {
        raw
    })
}

#[cfg(not(any(target_os = "macos", target_os = "linux")))]
fn peak_bytes() -> io::Result<u64> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "--max-rss-bytes requires Linux or macOS",
    ))
}

/// Check historical peak usage, including allocations already released.
/// Checkpoints allow ordinary error unwinding and temporary-file cleanup.
#[inline]
pub fn check_rss() -> io::Result<()> {
    let limit = MAX_RSS.load(Relaxed);
    if limit != u64::MAX {
        let peak = peak_bytes()?;
        if peak > limit {
            return Err(io::Error::other(format!(
                "peak RSS {peak} exceeds --max-rss-bytes {limit}"
            )));
        }
    }
    Ok(())
}

#[inline]
pub(crate) fn checkpoint(index: usize) -> io::Result<()> {
    if index.is_multiple_of(4096) {
        check_rss()?;
    }
    Ok(())
}
