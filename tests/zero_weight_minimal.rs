use tsinghua_sssp::{
    dijkstra::dijkstra,
    graph::{Csr, Vertex, Weight},
    tsinghua::tsinghua_sssp,
};

fn approx_eq(a: Weight, b: Weight) -> bool {
    if a.is_infinite() && b.is_infinite() { return true; }
    if a.is_infinite() != b.is_infinite() { return false; }
    let scale = a.abs().max(b.abs()).max(1.0);
    (a - b).abs() <= 1e-9 * scale
}

fn check(name: &str, g: &Csr) {
    let a = tsinghua_sssp(g, 0);
    let b = dijkstra(g, 0);
    let mut bad = vec![];
    for i in 0..g.n {
        if !approx_eq(a[i], b[i]) {
            bad.push((i, a[i], b[i]));
        }
    }
    if !bad.is_empty() {
        eprintln!("--- {} ({} mismatches) ---", name, bad.len());
        for (i, ai, bi) in &bad { eprintln!("  v={} tsinghua={} dijkstra={}", i, ai, bi); }
        panic!("{}: {} mismatches", name, bad.len());
    }
}

#[test]
fn long_path_beats_short_direct() {
    // Direct edge 0→3 w=10. Indirect 0→1→2→3 with all-zero weights.
    let g = Csr::from_edges(4, &[
        (0, 3, 10.0),
        (0, 1, 0.0),
        (1, 2, 0.0),
        (2, 3, 0.0),
    ]);
    check("0->3 indirect zeros wins", &g);
}

#[test]
fn n_doesnt_grow_dist_should() {
    // Many vertices, mostly indirect via zero-weight chain
    let mut edges = vec![];
    for i in 0..50u32 {
        edges.push((i, i + 1, 0.0));
    }
    edges.push((0, 50, 100.0));  // direct expensive
    let g = Csr::from_edges(51, &edges);
    check("50-chain zeros vs direct", &g);
}

#[test]
fn larger_zero_chain() {
    // 200 vertices, chain w=0 + some random skips
    let mut edges = vec![];
    for i in 0..199u32 {
        edges.push((i, i + 1, 0.0));
    }
    // Add some long-distance edges with positive weight
    edges.push((0, 100, 5.0));
    edges.push((50, 199, 7.0));
    let g = Csr::from_edges(200, &edges);
    check("200-chain", &g);
}

#[test]
fn shrunk_zero_fuzz_repro() {
    // Greedy-shrunk failing case from fuzz_with_zero_weights seed=0xBEEF.
    // Single path 0→14→8→11→12→9→7→6→3→10→5→2→13→4→1 with several zero-weight links.
    let g = Csr::from_edges(16, &[
        (2, 13, 0.0),
        (3, 10, 0.7204027335827817),
        (14, 15, 0.0),
        (0, 14, 0.20807903516473594),
        (14, 8, 0.0),
        (13, 4, 0.3112698346288394),
        (12, 9, 0.6732723892125518),
        (11, 12, 0.15421722982192237),
        (10, 5, 0.5857386532202035),
        (9, 7, 0.6222712722437133),
        (8, 11, 0.8502046794948123),
        (7, 6, 0.9616381034805075),
        (6, 3, 0.12548117903898112),
        (5, 2, 0.0),
        (4, 1, 0.0),
    ]);
    let a = tsinghua_sssp(&g, 0);
    let b = dijkstra(&g, 0);
    eprintln!("v | dijkstra | tsinghua");
    for i in 0..g.n {
        eprintln!("{:2} | {:>10} | {:>10}", i, b[i], a[i]);
    }
    check("shrunk", &g);
}

#[test]
fn diamond_with_zero() {
    // 0 -> 1 (w=10)
    // 0 -> 2 (w=0)
    // 2 -> 1 (w=0)  → so 1 is reachable at d=0 via 2, not d=10 direct
    let g = Csr::from_edges(3, &[
        (0, 1, 10.0),
        (0, 2, 0.0),
        (2, 1, 0.0),
    ]);
    check("diamond", &g);
}
