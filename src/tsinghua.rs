// Duan-Mao-Mao-Shu-Yin (arXiv:2504.17033) — O(m log^{2/3} n) deterministic SSSP.
//
// Three pieces:
//   - find_pivots  (Algorithm 1)
//   - base_case    (Algorithm 2, l = 0)
//   - bmssp        (Algorithm 3, l > 0; recursive)
//
// Buffer-reuse design: every n-sized scratch array (in_w, parent, in_next,
// visited, u_seen) lives on the Solver. Per-call resets walk only the dirty
// vertices (the W or u_total list), not the whole array. u_seen uses an
// epoch counter so each BMSSP call is distinguishable without resetting.

use crate::dstruct::PartialSort;
use crate::graph::{Csr, Vertex, Weight, INF};
use std::cmp::Ordering;
use std::collections::BinaryHeap;


#[derive(Copy, Clone, PartialEq)]
struct HeapItem { d: Weight, v: Vertex }
impl Eq for HeapItem {}
impl PartialOrd for HeapItem {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> { Some(self.cmp(o)) }
}
impl Ord for HeapItem {
    fn cmp(&self, o: &Self) -> Ordering {
        o.d.total_cmp(&self.d).then_with(|| o.v.cmp(&self.v))
    }
}

pub struct Solver<'a> {
    g: &'a Csr,
    d_hat: Vec<Weight>,
    k: usize,
    t: usize,

    // Scratch — sized n once at construction, reset by walking dirty lists.
    in_w: Vec<bool>,
    parent: Vec<Vertex>,
    in_next: Vec<bool>,
    visited: Vec<bool>,

    // Per-bmssp-call membership via epochs. u_seen[v] == call_epoch means v
    // is in this call's u_total. Each BMSSP invocation gets a fresh epoch;
    // distinct calls (parent vs child, sibling iterations) don't collide.
    u_seen: Vec<u32>,
    next_epoch: u32,

    // Tree-counting scratch in find_pivots: epoch-based S membership and
    // root-count, sized n. Avoids per-call HashMap allocations.
    s_marked: Vec<u32>,
    root_count: Vec<u32>,
    s_marked_epoch: u32,

    // Reusable BinaryHeap for base_case (cleared between calls).
    heap_buf: BinaryHeap<HeapItem>,

    // Per-recursion-level PartialSort instances. Each has n-sized scratch
    // arrays; reset() between calls bumps an epoch so prior entries are
    // treated as stale without touching the arrays.
    dstruct_per_level: Vec<PartialSort>,
    k_set_pool: Vec<Vec<(Vertex, Weight)>>,
    // Unified pool of Vec<Vertex>: used for u_total, find_pivots' w/frontier/
    // next/pivots, and d_struct's pull buffer. Pop on take, push on give-back.
    vec_pool: Vec<Vec<Vertex>>,
}

impl<'a> Solver<'a> {
    pub fn new(g: &'a Csr) -> Self {
        let n = g.n;
        let log2_n = (n.max(2) as f64).log2();
        let k = (log2_n.cbrt().floor() as usize).max(1);
        let t = (log2_n.powf(2.0 / 3.0).floor() as usize).max(1);
        Self {
            g,
            d_hat: vec![INF; n],
            k, t,
            in_w: vec![false; n],
            parent: (0..n as u32).collect(),
            in_next: vec![false; n],
            visited: vec![false; n],
            u_seen: vec![0u32; n],
            next_epoch: 1,
            s_marked: vec![0u32; n],
            root_count: vec![0u32; n],
            s_marked_epoch: 0,
            heap_buf: BinaryHeap::new(),
            dstruct_per_level: Vec::new(),
            k_set_pool: Vec::new(),
            vec_pool: Vec::new(),
        }
    }

    #[inline]
    fn vec_take(&mut self) -> Vec<Vertex> {
        self.vec_pool.pop().map(|mut v| { v.clear(); v }).unwrap_or_default()
    }

    #[inline]
    fn vec_give(&mut self, v: Vec<Vertex>) {
        self.vec_pool.push(v);
    }

    pub fn solve(g: &'a Csr, src: Vertex) -> Vec<Weight> {
        let mut s = Self::new(g);
        s.d_hat[src as usize] = 0.0;
        let log2_n = (g.n.max(2) as f64).log2();
        let levels = ((log2_n / s.t as f64).ceil() as usize).max(1);
        s.bmssp(levels, INF, &[src]);
        s.d_hat
    }


    /// FindPivots (Algorithm 1).
    #[inline(always)]
    fn find_pivots(&mut self, b: Weight, s: &[Vertex]) -> (Vec<Vertex>, Vec<Vertex>) {
        let k = self.k;
        let cap = k.saturating_mul(s.len());

        let mut w = self.vec_take();
        w.extend_from_slice(s);
        for &v in &w {
            self.in_w[v as usize] = true;
            self.parent[v as usize] = v;
        }

        let mut frontier = self.vec_take();
        frontier.extend_from_slice(s);

        let mut early_exit = false;
        for _round in 0..k {
            let mut next = self.vec_take();
            for &u in &frontier {
                let du = self.d_hat[u as usize];
                if du >= b { continue; }
                let start = self.g.head[u as usize] as usize;
                let end = self.g.head[u as usize + 1] as usize;
                let edges_slice = &self.g.edges[start..end];
                for i in 0..(end - start) {
                    let (v, wt) = unsafe { *edges_slice.get_unchecked(i) };
                    let nd = du + wt;
                    if nd <= self.d_hat[v as usize] && nd < b {
                        self.d_hat[v as usize] = nd;
                        self.parent[v as usize] = u;
                        if !self.in_w[v as usize] {
                            self.in_w[v as usize] = true;
                            w.push(v);
                        }
                        if !self.in_next[v as usize] {
                            self.in_next[v as usize] = true;
                            next.push(v);
                        }
                    }
                }
            }
            for &v in &next { self.in_next[v as usize] = false; }
            if w.len() > cap {
                early_exit = true;
                self.vec_give(next);
                self.vec_give(frontier);
                break;
            }
            if next.is_empty() {
                self.vec_give(next);
                break;
            }
            self.vec_give(frontier);
            frontier = next;
        }
        // After loop, frontier may still need to be given back (if loop ran with normal completion).
        if !early_exit {
            // Already given back inside loop iteration that broke or completed
        }

        let mut pivots = self.vec_take();
        if early_exit {
            pivots.extend_from_slice(s);
        } else {
            // Tree size from each u ∈ S via parent-chain walk: pivot iff ≥ k.
            // Use epoch-based membership for S; root_count indexed by vertex.
            self.s_marked_epoch = self.s_marked_epoch.wrapping_add(1);
            if self.s_marked_epoch == 0 {
                for x in self.s_marked.iter_mut() { *x = 0; }
                self.s_marked_epoch = 1;
            }
            let s_epoch = self.s_marked_epoch;
            for &u in s {
                self.s_marked[u as usize] = s_epoch;
                self.root_count[u as usize] = 1;
            }
            for &v in &w {
                if self.s_marked[v as usize] == s_epoch { continue; }
                let mut x = v;
                while self.parent[x as usize] != x {
                    let p = self.parent[x as usize];
                    if self.s_marked[p as usize] == s_epoch { x = p; break; }
                    x = p;
                }
                if self.s_marked[x as usize] == s_epoch {
                    self.root_count[x as usize] = self.root_count[x as usize].saturating_add(1);
                }
            }
            let k_u = k as u32;
            for &u in s {
                if self.root_count[u as usize] >= k_u {
                    pivots.push(u);
                }
            }
            for &u in s { self.root_count[u as usize] = 0; }
        };

        // Reset scratch by walking dirty list.
        for &v in &w {
            self.in_w[v as usize] = false;
            self.parent[v as usize] = v;
        }

        (pivots, w)
    }

    /// BaseCase (Algorithm 2). S must be a singleton.
    #[inline(always)]
    fn base_case(&mut self, b: Weight, s: &[Vertex]) -> (Weight, Vec<Vertex>) {
        debug_assert_eq!(s.len(), 1);
        let x = s[0];
        let k = self.k;

        let mut u_set: Vec<Vertex> = vec![x];
        self.visited[x as usize] = true;

        // Reuse the heap buffer (cleared, capacity preserved).
        self.heap_buf.clear();
        let dx = self.d_hat[x as usize];
        if dx < b {
            for (v, wt) in self.g.neighbors(x) {
                let nd = dx + wt;
                if nd <= self.d_hat[v as usize] && nd < b {
                    self.d_hat[v as usize] = nd;
                    self.heap_buf.push(HeapItem { d: nd, v });
                }
            }
        }

        while u_set.len() < k + 1 {
            let Some(HeapItem { d: du, v: u }) = self.heap_buf.pop() else { break; };
            if self.visited[u as usize] { continue; }
            if du > self.d_hat[u as usize] { continue; }
            if du >= b { continue; }
            self.visited[u as usize] = true;
            u_set.push(u);
            if u_set.len() >= k + 1 { break; }
            for (v, wt) in self.g.neighbors(u) {
                let nd = du + wt;
                if nd <= self.d_hat[v as usize] && nd < b {
                    self.d_hat[v as usize] = nd;
                    self.heap_buf.push(HeapItem { d: nd, v });
                }
            }
        }

        let result = if u_set.len() <= k {
            let mut keep = self.vec_take();
            keep.extend_from_slice(&u_set);
            (b, keep)
        } else {
            let mut u_dh: Vec<(Vertex, Weight)> = u_set.iter()
                .map(|&v| (v, self.d_hat[v as usize])).collect();
            u_dh.sort_by(|a, b| a.1.total_cmp(&b.1));
            let b_prime = u_dh[k].1;
            let mut kept = self.vec_take();
            for (v, _) in u_dh.into_iter().take(k) { kept.push(v); }
            (b_prime, kept)
        };

        // Reset visited by walking u_set.
        for &v in &u_set { self.visited[v as usize] = false; }

        result
    }

    /// BMSSP (Algorithm 3).
    fn bmssp(&mut self, l: usize, b: Weight, s: &[Vertex]) -> (Weight, Vec<Vertex>) {
        if l == 0 {
            return self.base_case(b, s);
        }

        let (p, w_set) = self.find_pivots(b, s);

        let m = pow2_clamped((l - 1) * self.t);
        // Borrow the per-level PartialSort. mem::replace avoids the borrow
        // checker complaint while letting us mutate self for recursion.
        while self.dstruct_per_level.len() <= l {
            self.dstruct_per_level.push(PartialSort::with_n(self.g.n));
        }
        let mut d_struct = std::mem::replace(
            &mut self.dstruct_per_level[l],
            PartialSort::with_n(0),
        );
        d_struct.reset(m, b);
        for &x in &p {
            d_struct.insert(x, self.d_hat[x as usize]);
        }

        // Acquire fresh epoch for u_seen membership.
        let my_epoch = self.next_epoch;
        self.next_epoch = self.next_epoch.wrapping_add(1);
        if self.next_epoch == 0 {
            // Wraparound: reset all u_seen and start over.
            for e in self.u_seen.iter_mut() { *e = 0; }
            self.next_epoch = 1;
        }

        let mut u_total = self.vec_take();
        let mut current_b_prime: Weight = if p.is_empty() {
            b
        } else {
            p.iter().map(|&x| self.d_hat[x as usize]).fold(f64::INFINITY, f64::min)
        };

        let workload_cap = self.k.saturating_mul(pow2_clamped(l * self.t));
        let mut early_break = false;

        let mut s_i = self.vec_take();
        while u_total.len() < workload_cap && !d_struct.is_empty() {
            let b_i = d_struct.pull_into(&mut s_i);
            if s_i.is_empty() { break; }

            let (b_prime_i, u_i) = self.bmssp(l - 1, b_i, &s_i);
            current_b_prime = b_prime_i;

            for &v in &u_i {
                if self.u_seen[v as usize] != my_epoch {
                    self.u_seen[v as usize] = my_epoch;
                    u_total.push(v);
                }
            }

            let mut k_set = self.k_set_pool.pop().unwrap_or_default();
            k_set.clear();

            for &u in &u_i {
                let du = self.d_hat[u as usize];
                let start = self.g.head[u as usize] as usize;
                let end = self.g.head[u as usize + 1] as usize;
                let edges_slice = &self.g.edges[start..end];
                for i in 0..(end - start) {
                    let (v, wt) = unsafe { *edges_slice.get_unchecked(i) };
                    if self.u_seen[v as usize] == my_epoch { continue; }
                    let nd = du + wt;
                    if nd <= self.d_hat[v as usize] {
                        self.d_hat[v as usize] = nd;
                        if nd >= b_i && nd < b {
                            d_struct.insert(v, nd);
                        } else if nd >= b_prime_i && nd < b_i {
                            k_set.push((v, nd));
                        }
                    }
                }
            }

            for &x in &s_i {
                if self.u_seen[x as usize] == my_epoch { continue; }
                let dx = self.d_hat[x as usize];
                if dx >= b_prime_i && dx < b_i {
                    k_set.push((x, dx));
                }
            }
            d_struct.batch_prepend(&k_set);
            self.k_set_pool.push(k_set);
            self.vec_give(u_i);

            if u_total.len() > workload_cap {
                early_break = true;
                break;
            }
        }
        self.vec_give(s_i);

        let final_b_prime = if early_break {
            current_b_prime
        } else {
            current_b_prime.min(b)
        };

        for &x in &w_set {
            if self.d_hat[x as usize] < final_b_prime
                && self.u_seen[x as usize] != my_epoch
            {
                self.u_seen[x as usize] = my_epoch;
                u_total.push(x);
            }
        }
        self.vec_give(p);
        self.vec_give(w_set);

        self.dstruct_per_level[l] = d_struct;
        (final_b_prime, u_total)
    }
}

fn pow2_clamped(e: usize) -> usize {
    if e >= 62 { usize::MAX / 2 } else { 1usize << e }
}

pub fn tsinghua_sssp(g: &Csr, src: Vertex) -> Vec<Weight> {
    Solver::solve(g, src)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dijkstra::dijkstra;
    use crate::graph::random_sparse;

    #[test]
    fn matches_dijkstra_tiny() {
        let g = Csr::from_edges(4, &[
            (0,1,1.0), (0,2,4.0), (1,2,2.0), (2,3,1.0), (1,3,5.0),
        ]);
        assert_eq!(tsinghua_sssp(&g, 0), dijkstra(&g, 0));
    }

    #[test]
    fn matches_dijkstra_random_small() {
        for seed in 0..10u64 {
            let g = random_sparse(50, 4, 0.1, 1.0, seed);
            let a = tsinghua_sssp(&g, 0);
            let b = dijkstra(&g, 0);
            assert_eq!(a.len(), b.len());
            for i in 0..a.len() {
                assert!(approx_eq(a[i], b[i]),
                    "mismatch seed={} v={} tsinghua={} dijkstra={}", seed, i, a[i], b[i]);
            }
        }
    }

    fn approx_eq(a: Weight, b: Weight) -> bool {
        if a.is_infinite() && b.is_infinite() { return true; }
        (a - b).abs() < 1e-9
    }
}
