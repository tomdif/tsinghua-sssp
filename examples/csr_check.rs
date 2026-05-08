use tsinghua_sssp::graph::{random_sparse, Csr, Vertex, Weight};

fn main() {
    let g = random_sparse(1_000, 4, 0.1, 1.0, 0);
    println!("n={} m={}", g.n, g.m);

    // Count edges to v=69 by walking ALL outgoing edges of all vertices.
    let mut count_to_69 = 0;
    let mut seen_pairs = Vec::new();
    for u in 0..g.n as u32 {
        for (target, wt) in g.neighbors(u) {
            if target == 69 {
                count_to_69 += 1;
                seen_pairs.push((u, wt));
            }
        }
    }
    println!("Edges to v=69 found via neighbors(): {}", count_to_69);
    for &(u, wt) in &seen_pairs {
        println!("  {} -> 69 wt={}", u, wt);
    }

    // Also dump head and a sample of to/w arrays.
    println!("\nhead.len() = {}", g.head.len());
    println!("First 5 head values: {:?}", &g.head[..5]);
    println!("Last 5 head values: {:?}", &g.head[g.head.len()-5..]);
    println!("to.len() = {}, w.len() = {}", g.to.len(), g.w.len());

    // Walk to[] manually and count target=69.
    let mut manual_count = 0;
    for &t in g.to.iter() {
        if t == 69 { manual_count += 1; }
    }
    println!("Manual scan of to[] for 69: {}", manual_count);
}
