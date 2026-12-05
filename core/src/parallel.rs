//! Independent work side by side, with results that do not depend on the
//! threads.
//!
//! Much of compilation is several candidates computed from the same input
//! and compared at the end: SABRE's layout trials, the direct pipeline and
//! the one through CX for CZ devices, the logical circuit with and without a
//! Pauli network on a chip. None reads another's result, so they can run on
//! different cores. Each helper here returns the results in the order of the
//! work, as a loop would, so that the caller's choice among them (the first
//! of the cheapest, the first error) is the same as before and the output
//! does not depend on which thread finished first. On WebAssembly, which has
//! no threads, the work runs one after the other.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

/// `f(0)`, …, `f(n - 1)`, in that order, computed on up to as many threads
/// as there are cores. Each thread takes the next index until none is left,
/// as the costs of the items differ.
pub fn map_ordered<R: Send>(n: usize, f: impl Fn(usize) -> R + Sync) -> Vec<R> {
    let threads = std::thread::available_parallelism().map_or(1, |t| t.get());
    if n < 2 || threads < 2 || cfg!(target_arch = "wasm32") {
        return (0..n).map(f).collect();
    }
    let next = AtomicUsize::new(0);
    let (f, next) = (&f, &next);
    let mut done: Vec<(usize, R)> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads.min(n))
            .map(|_| {
                scope.spawn(move || {
                    let mut out = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= n {
                            break;
                        }
                        out.push((i, f(i)));
                    }
                    out
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("a worker thread"))
            .collect()
    });
    done.sort_unstable_by_key(|&(i, _)| i);
    done.into_iter().map(|(_, r)| r).collect()
}

/// `f` of each of `items`, in their order, computed (side by side, as
/// [`map_ordered`]) only for the first of each group of items that are
/// `same`, and cloned for the others. `f` must be a function of its item
/// alone, so that the result is what computing every item would give;
/// `same` should be at least as strict as that needs.
///
/// For items that are all known before any is computed, such as the
/// routed jobs of a device compilation, which two routings, or a routing
/// and a chip network, can leave equal; [`Shared`] serves items whose keys
/// are made side by side.
pub fn map_distinct<T: Sync, R: Send + Clone>(
    items: &[T],
    same: impl Fn(&T, &T) -> bool,
    f: impl Fn(&T) -> R + Sync,
) -> Vec<R> {
    // For each item, the position of its group among the distinct items.
    let mut distinct: Vec<usize> = Vec::new();
    let group: Vec<usize> = items
        .iter()
        .enumerate()
        .map(|(i, item)| {
            distinct
                .iter()
                .position(|&d| same(&items[d], item))
                .unwrap_or_else(|| {
                    distinct.push(i);
                    distinct.len() - 1
                })
        })
        .collect();
    let results = map_ordered(distinct.len(), |k| f(&items[distinct[k]]));
    group.into_iter().map(|k| results[k].clone()).collect()
}

/// Results shared between work items running side by side: an item whose
/// key is `same` as one already seen takes that key's result, waiting for
/// it if another thread is still computing it, instead of computing it
/// again. As with [`map_distinct`], the result must be a function of the
/// key alone; then what each item gets does not depend on which thread
/// came first. Unlike [`map_distinct`], it needs no barrier between making
/// the keys and computing the results: in the chip network's trials,
/// synthesizing every trial before routing any left cores idle on the
/// slowest syntheses, and held-out Hamiltonians, whose trials seldom
/// repeat, took 1.08× as long.
pub struct Shared<K, R> {
    entries: Mutex<Vec<Entry<K, R>>>,
}

/// A key and its result, once computed.
type Entry<K, R> = Arc<(K, OnceLock<R>)>;

impl<K, R: Clone> Shared<K, R> {
    pub fn new() -> Self {
        Shared {
            entries: Mutex::new(Vec::new()),
        }
    }

    /// The result for `key`: `f(key)`, computed by the first item with a
    /// key `same` as it, and cloned for the others.
    pub fn get(&self, key: K, same: impl Fn(&K, &K) -> bool, f: impl FnOnce(&K) -> R) -> R {
        let entry = {
            let mut entries = self.entries.lock().expect("shared results");
            match entries.iter().find(|e| same(&e.0, &key)) {
                Some(entry) => entry.clone(),
                None => {
                    let entry = Arc::new((key, OnceLock::new()));
                    entries.push(entry.clone());
                    entry
                }
            }
        };
        entry.1.get_or_init(|| f(&entry.0)).clone()
    }
}

impl<K, R: Clone> Default for Shared<K, R> {
    fn default() -> Self {
        Self::new()
    }
}

/// [`join`] if `parallel`, else `a()` then `b()` on this thread: for work
/// too small to pay for a thread.
pub fn join_if<A: Send, B: Send>(
    parallel: bool,
    a: impl FnOnce() -> A + Send,
    b: impl FnOnce() -> B + Send,
) -> (A, B) {
    if parallel { join(a, b) } else { (a(), b()) }
}

/// `a()` and `b()`, `b` on a second thread while `a` runs on this one.
pub fn join<A: Send, B: Send>(
    a: impl FnOnce() -> A + Send,
    b: impl FnOnce() -> B + Send,
) -> (A, B) {
    if cfg!(target_arch = "wasm32") {
        return (a(), b());
    }
    std::thread::scope(|scope| {
        let b = scope.spawn(b);
        let a = a();
        (a, b.join().expect("a worker thread"))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn results_come_in_the_order_of_the_work() {
        // Uneven costs, so that threads finish out of order.
        let out = map_ordered(64, |i| {
            let mut x = i as u64;
            for _ in 0..(64 - i) * 2000 {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
            }
            (i, x)
        });
        assert_eq!(out.len(), 64);
        for (k, &(i, _)) in out.iter().enumerate() {
            assert_eq!(i, k);
        }
        assert!(map_ordered(0, |i| i).is_empty());
        assert_eq!(map_ordered(1, |i| i + 7), vec![7]);
    }

    #[test]
    fn distinct_items_are_computed_once_and_shared_in_order() {
        let calls = AtomicUsize::new(0);
        let items = [3, 1, 3, 4, 1, 5, 9, 3];
        let out = map_distinct(
            &items,
            |a, b| a == b,
            |&x| {
                calls.fetch_add(1, Ordering::Relaxed);
                x * 10
            },
        );
        assert_eq!(out, items.iter().map(|x| x * 10).collect::<Vec<_>>());
        // 3, 1, 4, 5 and 9: once each.
        assert_eq!(calls.load(Ordering::Relaxed), 5);
        // Grouped by the item's parity: every item gets its group's first
        // result.
        let out = map_distinct(&items, |a, b| a % 2 == b % 2, |&x| x);
        assert_eq!(out, vec![3, 3, 3, 4, 3, 3, 3, 3]);
        assert!(map_distinct(&[] as &[u8], |a, b| a == b, |&x| x).is_empty());
    }

    #[test]
    fn shared_results_are_computed_once_per_key() {
        let calls = AtomicUsize::new(0);
        let shared: Shared<u64, u64> = Shared::new();
        // Many items on many threads, few distinct keys, slow results: the
        // items of one key overlap in time.
        let out = map_ordered(64, |i| {
            shared.get(
                (i % 5) as u64,
                |a, b| a == b,
                |&k| {
                    calls.fetch_add(1, Ordering::Relaxed);
                    let mut x = k;
                    for _ in 0..200_000 {
                        x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
                    }
                    x
                },
            )
        });
        assert_eq!(calls.load(Ordering::Relaxed), 5);
        for (i, &x) in out.iter().enumerate() {
            assert_eq!(x, out[i % 5]);
        }
    }

    #[test]
    fn join_returns_both_results_in_place() {
        let (a, b) = join(|| "a".repeat(3), || (1..=10).sum::<i32>());
        assert_eq!((a.as_str(), b), ("aaa", 55));
    }
}
