// Block-list partial-sort data structure D (Lemma 3.3).
//
// Lazy dedup is now epoch-based: best_value[v] holds the current best for v,
// and best_epoch[v] == current_epoch indicates "live in this PartialSort".
// reset() bumps current_epoch — old entries become naturally stale without
// touching the array. This eliminates the FxHashMap and lets us pool
// PartialSort instances by recursion level without per-reset clear cost.

use crate::graph::{Vertex, Weight};
use std::collections::VecDeque;

#[derive(Debug)]
struct Block {
    entries: Vec<(Vertex, Weight)>,
    max_value: Weight,
    min_value: Weight,
    sorted: bool,
}

impl Block {
    fn from_sorted(entries: Vec<(Vertex, Weight)>) -> Self {
        let min_value = entries.first().map(|e| e.1).unwrap_or(f64::INFINITY);
        let max_value = entries.last().map(|e| e.1).unwrap_or(f64::NEG_INFINITY);
        Self { entries, max_value, min_value, sorted: true }
    }

    fn new_singleton(v: Vertex, x: Weight) -> Self {
        Self { entries: vec![(v, x)], max_value: x, min_value: x, sorted: true }
    }

    fn ensure_sorted(&mut self) {
        if !self.sorted {
            self.entries.sort_by(|a, b| a.1.total_cmp(&b.1));
            self.sorted = true;
        }
    }
}

pub struct PartialSort {
    pub m: usize,
    pub b: Weight,
    blocks: VecDeque<Block>,
    /// Per-vertex current best value (only valid when best_epoch matches).
    best_value: Vec<Weight>,
    /// Per-vertex epoch tag. == current_epoch means "live in this instance".
    best_epoch: Vec<u32>,
    current_epoch: u32,
    /// Count of live entries (for O(1) is_empty).
    live_count: usize,
}

impl PartialSort {
    /// Create a fresh PartialSort sized for n vertices. Use reset() to
    /// re-parameterize for each BMSSP call.
    pub fn with_n(n: usize) -> Self {
        Self {
            m: 1,
            b: f64::INFINITY,
            blocks: VecDeque::new(),
            best_value: vec![0.0; n],
            best_epoch: vec![0u32; n],
            current_epoch: 0,
            live_count: 0,
        }
    }

    /// Compatibility wrapper for tests that don't have access to n.
    pub fn initialize(m: usize, b: Weight) -> Self {
        // Tests use small graphs; size 1024 is plenty.
        let mut s = Self::with_n(1024);
        s.reset(m, b);
        s
    }

    /// Reset for reuse. Bumps epoch so prior entries become stale.
    pub fn reset(&mut self, m: usize, b: Weight) {
        self.m = m.max(1);
        self.b = b;
        self.blocks.clear();
        self.live_count = 0;
        self.current_epoch = self.current_epoch.wrapping_add(1);
        if self.current_epoch == 0 {
            for e in self.best_epoch.iter_mut() { *e = 0; }
            self.current_epoch = 1;
        }
    }

    pub fn is_empty(&self) -> bool {
        self.live_count == 0
    }


    #[inline]
    fn is_live(&self, v: Vertex, x: Weight) -> bool {
        self.best_epoch[v as usize] == self.current_epoch
            && self.best_value[v as usize] == x
    }

    #[inline]
    fn current_best(&self, v: Vertex) -> Option<Weight> {
        if self.best_epoch[v as usize] == self.current_epoch {
            Some(self.best_value[v as usize])
        } else {
            None
        }
    }

    #[inline]
    fn mark(&mut self, v: Vertex, x: Weight) {
        if self.best_epoch[v as usize] != self.current_epoch {
            self.live_count += 1;
        }
        self.best_value[v as usize] = x;
        self.best_epoch[v as usize] = self.current_epoch;
    }

    #[inline]
    fn unmark(&mut self, v: Vertex) {
        if self.best_epoch[v as usize] == self.current_epoch {
            self.live_count -= 1;
            self.best_epoch[v as usize] = self.current_epoch.wrapping_sub(1);
        }
    }

    #[inline(always)]
    pub fn insert(&mut self, v: Vertex, x: Weight) {
        if x >= self.b { return; }
        if let Some(old) = self.current_best(v) {
            if old <= x { return; }
        }
        self.mark(v, x);

        if self.blocks.is_empty() {
            self.blocks.push_back(Block::new_singleton(v, x));
            return;
        }

        let target = match self.blocks.binary_search_by(|blk| {
            blk.max_value.total_cmp(&x)
        }) {
            Ok(i) => i,
            Err(i) => i.min(self.blocks.len() - 1),
        };

        let blk = &mut self.blocks[target];
        blk.entries.push((v, x));
        if x > blk.max_value { blk.max_value = x; }
        if x < blk.min_value { blk.min_value = x; }
        blk.sorted = false;

        if blk.entries.len() > self.m {
            self.split_block(target);
        }
    }

    fn split_block(&mut self, i: usize) {
        // Take ownership of the block to split.
        let mut blk = self.blocks.remove(i).expect("split target must exist");
        blk.ensure_sorted();
        let half = blk.entries.len() / 2;
        let right = blk.entries.split_off(half);
        let left_block = Block::from_sorted(blk.entries);
        let right_block = Block::from_sorted(right);
        self.blocks.insert(i, left_block);
        self.blocks.insert(i + 1, right_block);
    }

    pub fn batch_prepend(&mut self, items: &[(Vertex, Weight)]) {
        if items.is_empty() { return; }
        let mut filtered: Vec<(Vertex, Weight)> = Vec::with_capacity(items.len());
        for &(v, x) in items {
            if x >= self.b { continue; }
            if let Some(old) = self.current_best(v) {
                if old <= x { continue; }
            }
            self.mark(v, x);
            filtered.push((v, x));
        }
        if filtered.is_empty() { return; }

        filtered.sort_by(|a, b| a.1.total_cmp(&b.1));

        // Push new blocks (smallest first) to the front in reverse so that the
        // lowest-value chunk ends up at the head.
        for chunk in filtered.chunks(self.m).rev() {
            self.blocks.push_front(Block::from_sorted(chunk.to_vec()));
        }
    }

    /// Pull into a caller-provided buffer (cleared on entry). Returns threshold.
    pub fn pull_into(&mut self, out: &mut Vec<Vertex>) -> Weight {
        out.clear();

        while !self.blocks.is_empty() && out.len() < self.m {
            self.blocks.front_mut().unwrap().ensure_sorted();
            let blk = self.blocks.front_mut().unwrap();

            let mut consumed = 0usize;
            for &(v, x) in blk.entries.iter() {
                consumed += 1;
                if !(self.best_epoch[v as usize] == self.current_epoch
                    && self.best_value[v as usize] == x)
                {
                    continue;
                }
                out.push(v);
                self.live_count -= 1;
                self.best_epoch[v as usize] = self.current_epoch.wrapping_sub(1);
                if out.len() >= self.m { break; }
            }
            blk.entries.drain(..consumed);

            if blk.entries.is_empty() {
                self.blocks.pop_front();
            } else {
                blk.min_value = blk.entries.first().unwrap().1;
                blk.max_value = blk.entries.last().unwrap().1;
            }
        }

        self.peek_min().unwrap_or(self.b)
    }

    /// Convenience: pull into a fresh Vec. Used by tests.
    pub fn pull(&mut self) -> (Vec<Vertex>, Weight) {
        let mut out = Vec::with_capacity(self.m);
        let threshold = self.pull_into(&mut out);
        (out, threshold)
    }

    fn peek_min(&self) -> Option<Weight> {
        for blk in &self.blocks {
            let mut block_min: Option<Weight> = None;
            for &(v, x) in &blk.entries {
                if self.best_epoch[v as usize] == self.current_epoch
                    && self.best_value[v as usize] == x
                {
                    block_min = Some(match block_min {
                        Some(m) => if x.total_cmp(&m).is_lt() { x } else { m },
                        None => x,
                    });
                }
            }
            if let Some(m) = block_min { return Some(m); }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pull_returns_smallest_m() {
        let mut d = PartialSort::initialize(3, 100.0);
        d.insert(0, 5.0);
        d.insert(1, 1.0);
        d.insert(2, 9.0);
        d.insert(3, 3.0);
        d.insert(4, 2.0);
        let (s, thr) = d.pull();
        assert_eq!(s.len(), 3);
        let mut s_sorted = s.clone();
        s_sorted.sort();
        assert_eq!(s_sorted, vec![1, 3, 4]);
        assert_eq!(thr, 5.0);
    }

    #[test]
    fn insert_dedup_keeps_smaller() {
        let mut d = PartialSort::initialize(2, 100.0);
        d.insert(0, 10.0);
        d.insert(0, 5.0);
        d.insert(0, 7.0);
        let (s, _) = d.pull();
        assert_eq!(s, vec![0]);
        assert!(d.is_empty());
    }

    #[test]
    fn batch_prepend_works() {
        let mut d = PartialSort::initialize(3, 100.0);
        d.insert(0, 50.0);
        d.insert(1, 60.0);
        d.batch_prepend(&[(2, 5.0), (3, 10.0)]);
        let (s, thr) = d.pull();
        let mut sorted = s.clone();
        sorted.sort();
        assert_eq!(sorted, vec![0, 2, 3]);
        assert_eq!(thr, 60.0);
    }

    #[test]
    fn pull_below_m() {
        let mut d = PartialSort::initialize(5, 100.0);
        d.insert(0, 1.0);
        d.insert(1, 2.0);
        let (s, thr) = d.pull();
        assert_eq!(s.len(), 2);
        assert_eq!(thr, 100.0);
        assert!(d.is_empty());
    }

    #[test]
    fn insert_above_b_dropped() {
        let mut d = PartialSort::initialize(3, 10.0);
        d.insert(0, 15.0);
        d.insert(1, 5.0);
        let (s, _) = d.pull();
        assert_eq!(s, vec![1]);
    }

    #[test]
    fn many_inserts_split_blocks() {
        let mut d = PartialSort::initialize(4, 1000.0);
        for i in 0..50u32 {
            d.insert(i, i as f64);
        }
        let mut last = -1.0;
        let mut total = 0;
        loop {
            let (s, _) = d.pull();
            if s.is_empty() { break; }
            for &v in &s {
                let x = v as f64;
                assert!(x > last);
                last = x;
            }
            total += s.len();
            if total >= 50 { break; }
        }
        assert_eq!(total, 50);
    }

    #[test]
    fn batch_prepend_chunks_correctly() {
        let mut d = PartialSort::initialize(3, 1000.0);
        d.insert(100, 100.0);
        let items: Vec<(Vertex, Weight)> = (0..10u32).map(|i| (i, i as f64 * 0.1)).collect();
        d.batch_prepend(&items);
        let (s, _) = d.pull();
        let mut sorted = s.clone();
        sorted.sort();
        assert_eq!(sorted, vec![0, 1, 2]);
    }

    #[test]
    fn reset_makes_old_entries_stale() {
        let mut d = PartialSort::initialize(3, 100.0);
        d.insert(0, 5.0);
        d.insert(1, 7.0);
        d.reset(3, 100.0);
        assert!(d.is_empty());
        d.insert(0, 9.0);
        let (s, _) = d.pull();
        assert_eq!(s, vec![0]);
    }
}
