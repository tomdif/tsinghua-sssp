use std::time::Instant;
use tsinghua_sssp::{
    dijkstra::dijkstra,
    graph::random_sparse,
    tsinghua::Solver,
};

fn main() {
    let g = random_sparse(1_000_000, 4, 0.1, 1.0, 0xC01D);
    println!("graph: n={} m={}", g.n, g.m);

    let _ = Solver::solve(&g, 0);
    let _ = dijkstra(&g, 0);

    let mut t_dij = std::time::Duration::ZERO;
    for _ in 0..3 {
        let t = Instant::now();
        let _ = dijkstra(&g, 0);
        t_dij += t.elapsed();
    }
    println!("dijkstra: {:?} (avg of 3)", t_dij / 3);

    let (_d, fp, base, dops, relax, bmssp_n, base_n, fp_n, d_l1, d_l2p) = Solver::solve_with_diag(&g, 0);
    let total = fp + base + dops + relax;
    let pct = |dur: std::time::Duration| 100.0 * dur.as_secs_f64() / total.as_secs_f64();
    println!("\ntsinghua diagnostic breakdown:");
    println!("  bmssp calls: {}", bmssp_n);
    println!("  find_pivots: {} calls, {:?} ({:.1}%)", fp_n, fp, pct(fp));
    println!("  base_case:   {} calls, {:?} ({:.1}%)", base_n, base, pct(base));
    println!("  d_struct:    {:?} ({:.1}%)  [l=1: {:?}, l>=2: {:?}]", dops, pct(dops), d_l1, d_l2p);
    println!("  relax loop:  {:?} ({:.1}%)", relax, pct(relax));
    println!("  measured:    {:?}", total);

    let mut t_tsh = std::time::Duration::ZERO;
    for _ in 0..3 {
        let t = Instant::now();
        let _ = Solver::solve(&g, 0);
        t_tsh += t.elapsed();
    }
    println!("\ntsinghua: {:?} (avg of 3)", t_tsh / 3);
    println!("ratio: {:.2}x", (t_tsh.as_secs_f64() / 3.0) / (t_dij.as_secs_f64() / 3.0));
}
