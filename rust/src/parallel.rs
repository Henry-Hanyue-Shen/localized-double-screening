//! Bounded parallel cell work for Algorithm 1 and the adaptive searches.
use std::sync::atomic::{AtomicUsize, Ordering};
static LIMIT: AtomicUsize = AtomicUsize::new(0);
/// Set the worker budget, at most twelve, for the numerical algorithms.
pub fn set_threads(n: usize) {
    assert!((1..=12).contains(&n));
    LIMIT.store(n, Ordering::Relaxed);
}
/// Default worker count: min(12, available), including the calling thread.
pub fn threads() -> usize {
    let n = LIMIT.load(Ordering::Relaxed);
    if n > 0 {
        n
    } else {
        std::thread::available_parallelism()
            .map_or(1, usize::from)
            .min(12)
    }
}
/// Apply independent cell calculations with deterministic output order (Algorithm 1).
pub fn map<T: Send, F: Fn(usize) -> T + Sync>(n: usize, f: F) -> Vec<T> {
    if n == 0 {
        return Vec::new();
    }
    let workers = threads().min(n);
    let chunk = n.div_ceil(workers);
    std::thread::scope(|scope| {
        let f = &f;
        let mut jobs = Vec::new();
        for first in (chunk..n).step_by(chunk) {
            jobs.push(
                scope.spawn(move || (first..(first + chunk).min(n)).map(f).collect::<Vec<_>>()),
            );
        }
        let mut out = (0..chunk.min(n)).map(f).collect::<Vec<_>>();
        for job in jobs {
            out.extend(job.join().expect("numerical worker failed"));
        }
        out
    })
}
