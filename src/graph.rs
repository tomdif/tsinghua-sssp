use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

pub type Vertex = u32;
pub type Weight = f64;

pub const INF: Weight = f64::INFINITY;

/// True Compressed Sparse Row with edges packed as (Vertex, Weight) pairs.
/// Packing improves cache behavior: one cache line fetch yields both target
/// and weight for an edge, vs. two separate fetches with separate arrays.
#[derive(Clone)]
pub struct Csr {
    pub n: usize,
    pub m: usize,
    pub head: Vec<u32>,
    /// Edges as (target, weight) pairs. Length m. Layout: 4 bytes vertex + 8 bytes weight = 16 bytes (with alignment).
    pub edges: Vec<(Vertex, Weight)>,
    /// Legacy compatibility: separate to/w arrays (computed from edges).
    pub to: Vec<Vertex>,
    pub w: Vec<Weight>,
}

impl Csr {
    pub fn from_edges(n: usize, edges_in: &[(Vertex, Vertex, Weight)]) -> Self {
        let m = edges_in.len();
        let mut head = vec![0u32; n + 1];
        for &(u, _, wt) in edges_in {
            assert!(wt >= 0.0, "edge weights must be non-negative");
            head[u as usize + 1] += 1;
        }
        for i in 1..=n { head[i] += head[i - 1]; }
        let mut edges = vec![(0u32, 0.0f64); m];
        let mut to = vec![0u32; m];
        let mut w = vec![0.0f64; m];
        let mut cursor = head.clone();
        for &(u, v, wt) in edges_in {
            let idx = cursor[u as usize] as usize;
            edges[idx] = (v, wt);
            to[idx] = v;
            w[idx] = wt;
            cursor[u as usize] += 1;
        }
        Csr { n, m, head, edges, to, w }
    }

    #[inline]
    pub fn neighbors(&self, u: Vertex) -> NbrIter<'_> {
        let s = self.head[u as usize] as usize;
        let e = self.head[u as usize + 1] as usize;
        NbrIter { g: self, i: s, end: e }
    }
}

pub struct NbrIter<'a> {
    g: &'a Csr,
    i: usize,
    end: usize,
}

impl<'a> Iterator for NbrIter<'a> {
    type Item = (Vertex, Weight);
    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.i >= self.end { return None; }
        let r = self.g.edges[self.i];
        self.i += 1;
        Some(r)
    }
}

pub fn random_sparse(n: usize, max_deg: usize, w_lo: Weight, w_hi: Weight, seed: u64) -> Csr {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut edges = Vec::with_capacity(n * max_deg / 2);
    for u in 0..n {
        let d = rng.gen_range(1..=max_deg);
        for _ in 0..d {
            let v = rng.gen_range(0..n) as Vertex;
            if v == u as Vertex { continue; }
            let wt = rng.gen_range(w_lo..w_hi);
            edges.push((u as Vertex, v, wt));
        }
    }
    Csr::from_edges(n, &edges)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csr_basic() {
        let g = Csr::from_edges(3, &[(0,1,1.0), (0,2,2.0), (1,2,3.0)]);
        let mut e0: Vec<_> = g.neighbors(0).collect();
        e0.sort_by(|a,b| a.0.cmp(&b.0));
        assert_eq!(e0, vec![(1,1.0), (2,2.0)]);
        assert_eq!(g.neighbors(2).count(), 0);
    }
}
