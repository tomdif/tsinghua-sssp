use crate::graph::{Csr, Vertex, Weight, INF};
use std::cmp::Ordering;
use std::collections::BinaryHeap;

#[derive(Copy, Clone, PartialEq)]
struct HeapItem {
    d: Weight,
    v: Vertex,
}
impl Eq for HeapItem {}
impl PartialOrd for HeapItem {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> { Some(self.cmp(o)) }
}
impl Ord for HeapItem {
    fn cmp(&self, o: &Self) -> Ordering {
        // min-heap by distance
        o.d.partial_cmp(&self.d).unwrap_or(Ordering::Equal)
            .then_with(|| o.v.cmp(&self.v))
    }
}

/// Standard binary-heap Dijkstra. O(m + n log n) on sparse graphs (lazy deletion).
pub fn dijkstra(g: &Csr, src: Vertex) -> Vec<Weight> {
    let mut d = vec![INF; g.n];
    d[src as usize] = 0.0;
    let mut h = BinaryHeap::new();
    h.push(HeapItem { d: 0.0, v: src });
    while let Some(HeapItem { d: du, v: u }) = h.pop() {
        if du > d[u as usize] { continue; }
        for (v, w) in g.neighbors(u) {
            let nd = du + w;
            if nd < d[v as usize] {
                d[v as usize] = nd;
                h.push(HeapItem { d: nd, v });
            }
        }
    }
    d
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::random_sparse;

    #[test]
    fn dijkstra_smoke() {
        let g = Csr::from_edges(4, &[
            (0,1,1.0), (0,2,4.0), (1,2,2.0), (2,3,1.0), (1,3,5.0),
        ]);
        let d = dijkstra(&g, 0);
        assert_eq!(d, vec![0.0, 1.0, 3.0, 4.0]);
    }

    #[test]
    fn dijkstra_random_runs() {
        let g = random_sparse(200, 4, 0.1, 1.0, 42);
        let d = dijkstra(&g, 0);
        assert!(d[0] == 0.0);
    }
}
