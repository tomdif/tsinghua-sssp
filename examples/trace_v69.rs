// Reproduce the failing case in isolation, with tracing on accesses to v=69.
use tsinghua_sssp::{
    dijkstra::dijkstra,
    graph::{random_sparse, Vertex, Weight},
    tsinghua::tsinghua_sssp,
};

fn main() {
    let g = random_sparse(1_000, 4, 0.1, 1.0, 0);
    let v = 69u32;
    println!("=== v={} incoming edges ===", v);
    for u in 0..g.n as u32 {
        for (target, wt) in g.neighbors(u) {
            if target == v {
                println!("  ({}, {}, {})", u, target, wt);
            }
        }
    }
    let a = tsinghua_sssp(&g, 0);
    let b = dijkstra(&g, 0);
    println!("\nv={}: tsinghua={} dijkstra={}", v, a[v as usize], b[v as usize]);
    println!("d[43] tsinghua={} dijkstra={}", a[43], b[43]);
    println!("d[271] tsinghua={} dijkstra={}", a[271], b[271]);
}
