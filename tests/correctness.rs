//! Stress tests: verify Tsinghua's distances exactly match Dijkstra's across a
//! broad range of graph sizes, densities, and seeds.

use tsinghua_sssp::{
    dijkstra::dijkstra,
    graph::{random_sparse, Csr, Vertex, Weight},
    tsinghua::tsinghua_sssp,
};

fn approx_eq(a: Weight, b: Weight) -> bool {
    if a.is_infinite() && b.is_infinite() { return true; }
    if a.is_infinite() != b.is_infinite() { return false; }
    let scale = a.abs().max(b.abs()).max(1.0);
    (a - b).abs() <= 1e-9 * scale
}

fn check(name: &str, g: &Csr, src: Vertex) {
    let a = tsinghua_sssp(g, src);
    let b = dijkstra(g, src);
    assert_eq!(a.len(), b.len(), "{}: length mismatch", name);
    for i in 0..a.len() {
        assert!(approx_eq(a[i], b[i]),
            "{}: v={} tsinghua={} dijkstra={}", name, i, a[i], b[i]);
    }
}

#[test]
fn fuzz_small_graphs() {
    for &n in &[10usize, 50, 200] {
        for &deg in &[2usize, 4, 8] {
            for seed in 0..30u64 {
                let g = random_sparse(n, deg, 0.1, 1.0, seed);
                check(&format!("n={} deg={} seed={}", n, deg, seed), &g, 0);
            }
        }
    }
}

#[test]
fn fuzz_medium_graphs() {
    for &n in &[1_000usize, 5_000] {
        for &deg in &[2usize, 4, 16] {
            for seed in 0..5u64 {
                let g = random_sparse(n, deg, 0.1, 1.0, seed);
                check(&format!("n={} deg={} seed={}", n, deg, seed), &g, 0);
            }
        }
    }
}

#[test]
fn fuzz_large_sparse_graph() {
    let g = random_sparse(50_000, 4, 0.1, 1.0, 12345);
    check("n=50k deg=4", &g, 0);
}

#[test]
fn handles_disconnected_vertices() {
    // Vertex 4 isolated; should remain at INF.
    let g = Csr::from_edges(5, &[(0,1,1.0), (1,2,2.0), (2,3,3.0)]);
    check("disconnected", &g, 0);
}

#[test]
fn handles_self_loops_and_multi_edges() {
    let g = Csr::from_edges(4, &[
        (0,0,5.0),     // self-loop
        (0,1,1.0),
        (0,1,3.0),    // duplicate edge, longer
        (1,2,2.0),
        (1,2,2.5),    // duplicate edge
        (2,3,1.0),
    ]);
    check("self+multi", &g, 0);
}

#[test]
fn handles_zero_weight_edges() {
    let g = Csr::from_edges(5, &[
        (0,1,0.0), (1,2,0.0), (2,3,1.0), (3,4,0.0), (0,4,5.0),
    ]);
    check("zero-weights", &g, 0);
}

#[test]
fn fuzz_with_zero_weights() {
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    let mut rng = ChaCha8Rng::seed_from_u64(0xBEEF);
    for trial in 0..20 {
        let n = 200;
        let mut edges = Vec::new();
        for u in 0..n as Vertex {
            let d = rng.gen_range(1..=4);
            for _ in 0..d {
                let v = rng.gen_range(0..n) as Vertex;
                if v == u { continue; }
                // 30% zero-weight, rest uniform
                let w = if rng.gen_bool(0.3) { 0.0 } else { rng.gen_range(0.1..1.0) };
                edges.push((u, v, w));
            }
        }
        let g = Csr::from_edges(n, &edges);
        check(&format!("zeros trial={}", trial), &g, 0);
    }
}
