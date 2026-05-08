use tsinghua_sssp::{
    dijkstra::dijkstra,
    graph::random_sparse,
    tsinghua::tsinghua_sssp,
};

#[test]
#[ignore]
fn dump_failing_case() {
    let g = random_sparse(1000, 2, 0.1, 1.0, 0);
    let a = tsinghua_sssp(&g, 0);
    let b = dijkstra(&g, 0);
    let mut diffs = 0;
    for i in 0..g.n {
        if !approx_eq(a[i], b[i]) {
            if diffs < 20 {
                println!("DIFF v={} tsinghua={} dijkstra={}", i, a[i], b[i]);
            }
            diffs += 1;
        }
    }
    println!("Total mismatches: {} / {}", diffs, g.n);
    let log2_n = (1000f64).log2();
    println!("  log2(n)={} k={} t={} L={}", log2_n,
        log2_n.cbrt().floor() as usize,
        log2_n.powf(2.0/3.0).floor() as usize,
        (log2_n / log2_n.powf(2.0/3.0).floor().max(1.0)).ceil() as usize);
    assert_eq!(diffs, 0, "{} mismatches", diffs);
}

#[test]
#[ignore]
fn dump_n20_seed_BEEF3() {
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    let n = 20usize;
    let mut rng = ChaCha8Rng::seed_from_u64(0xBEEF + 3);
    let mut edges = Vec::new();
    for u in 0..n as u32 {
        let d = rng.gen_range(1..=4);
        for _ in 0..d {
            let v = rng.gen_range(0..n) as u32;
            if v == u { continue; }
            let w = if rng.gen_bool(0.3) { 0.0 } else { rng.gen_range(0.1..1.0) };
            edges.push((u, v, w));
        }
    }
    println!("// n={} m={}", n, edges.len());
    println!("let g = Csr::from_edges({}, &[", n);
    for &(u, v, w) in &edges { println!("    ({}, {}, {}),", u, v, w); }
    println!("]);");
}

#[test]
#[ignore]
fn bisect_zero_fuzz() {
    // Find which trial hangs and at what n.
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    for &n in &[20usize, 50, 100, 150, 200] {
        for trial in 0..5u64 {
            let mut rng = ChaCha8Rng::seed_from_u64(0xBEEF + trial);
            let mut edges = Vec::new();
            for u in 0..n as u32 {
                let d = rng.gen_range(1..=4);
                for _ in 0..d {
                    let v = rng.gen_range(0..n) as u32;
                    if v == u { continue; }
                    let w = if rng.gen_bool(0.3) { 0.0 } else { rng.gen_range(0.1..1.0) };
                    edges.push((u, v, w));
                }
            }
            let g = tsinghua_sssp::graph::Csr::from_edges(n, &edges);
            eprintln!("starting n={} trial={}", n, trial);
            let a = tsinghua_sssp(&g, 0);
            let b = dijkstra(&g, 0);
            let mut diffs = 0;
            for i in 0..g.n { if !approx_eq(a[i], b[i]) { diffs += 1; } }
            eprintln!("  n={} trial={} diffs={}", n, trial, diffs);
        }
    }
}

#[test]
#[ignore]
fn dump_v69_failing_case() {
    let g = tsinghua_sssp::graph::random_sparse(1000, 4, 0.1, 1.0, 0);
    let a = tsinghua_sssp(&g, 0);
    let b = dijkstra(&g, 0);
    let v = 69;
    println!("v={} tsinghua={} dijkstra={}", v, a[v], b[v]);
    // Print all edges into v=69 and what d_hat the source has under each algorithm.
    let mut edges_in: Vec<(u32, f64)> = Vec::new();
    for u in 0..g.n as u32 {
        for (target, wt) in g.neighbors(u) {
            if target == v as u32 {
                edges_in.push((u, wt));
            }
        }
    }
    println!("Edges into v={}: {} edges", v, edges_in.len());
    for &(u, wt) in &edges_in {
        let cand_via_t = a[u as usize] + wt;
        let cand_via_d = b[u as usize] + wt;
        let mark_t = if (cand_via_t - a[v]).abs() < 1e-9 { "<-T" } else { "" };
        let mark_d = if (cand_via_d - b[v]).abs() < 1e-9 { "<-D" } else { "" };
        println!("  u={:4} wt={:.4} via_t={:.4}{} via_d={:.4}{}",
            u, wt, cand_via_t, mark_t, cand_via_d, mark_d);
    }
}

#[test]
#[ignore]
fn dump_zero_fuzz_failing() {
    // Reproduce trial=0 of fuzz_with_zero_weights and dump the edge list of a
    // shrunk failing graph (greedy edge-removal while keeping mismatch).
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    let mut rng = ChaCha8Rng::seed_from_u64(0xBEEF);
    let n = 200;
    let mut edges = Vec::new();
    for u in 0..n as u32 {
        let d = rng.gen_range(1..=4);
        for _ in 0..d {
            let v = rng.gen_range(0..n) as u32;
            if v == u { continue; }
            let w = if rng.gen_bool(0.3) { 0.0 } else { rng.gen_range(0.1..1.0) };
            edges.push((u, v, w));
        }
    }
    let g = tsinghua_sssp::graph::Csr::from_edges(n, &edges);
    let a = tsinghua_sssp(&g, 0);
    let b = dijkstra(&g, 0);
    let mut first_bad = None;
    for i in 0..g.n {
        if !approx_eq(a[i], b[i]) { first_bad = Some(i); break; }
    }
    let bad = first_bad.expect("expected mismatch");
    println!("First bad: v={} tsinghua={} dijkstra={}", bad, a[bad], b[bad]);
    println!("n={} m={} (with edges including dups/self-loops)", n, edges.len());

    // Greedy shrink: remove edges one at a time, keep removal if v={bad} still mismatches.
    let mut shrunk = edges.clone();
    let mut changed = true;
    while changed {
        changed = false;
        let mut i = 0;
        while i < shrunk.len() {
            let mut trial = shrunk.clone();
            trial.swap_remove(i);
            let g2 = tsinghua_sssp::graph::Csr::from_edges(n, &trial);
            let a2 = tsinghua_sssp(&g2, 0);
            let b2 = dijkstra(&g2, 0);
            if !approx_eq(a2[bad], b2[bad]) {
                shrunk = trial;
                changed = true;
            } else {
                i += 1;
            }
        }
    }
    println!("Shrunk to {} edges:", shrunk.len());
    let mut used = vec![false; n];
    used[0] = true;
    used[bad] = true;
    for &(u, v, _) in &shrunk { used[u as usize] = true; used[v as usize] = true; }
    let live: Vec<usize> = (0..n).filter(|&i| used[i]).collect();
    let mut idx = vec![usize::MAX; n];
    for (new_i, &old_i) in live.iter().enumerate() { idx[old_i] = new_i; }
    println!("// {} live vertices, src=0, target=v{} (orig={})", live.len(), idx[bad], bad);
    println!("let g = Csr::from_edges({}, &[", live.len());
    for &(u, v, w) in &shrunk {
        println!("    ({}, {}, {}),", idx[u as usize], idx[v as usize], w);
    }
    println!("]);");
    println!("// expected dijkstra dist to target = {}", b[bad]);
}

#[test]
#[ignore]
fn bisect_failure_n() {
    // Find smallest (n, deg) where Tsinghua diverges from Dijkstra.
    for &n in &[20usize, 50, 100, 200, 300, 400, 500, 700, 1000] {
        for &deg in &[2usize, 4] {
            for seed in 0..3u64 {
                let g = random_sparse(n, deg, 0.1, 1.0, seed);
                let a = tsinghua_sssp(&g, 0);
                let b = dijkstra(&g, 0);
                let mut diffs = 0;
                for i in 0..g.n {
                    if !approx_eq(a[i], b[i]) { diffs += 1; }
                }
                let log2_n = (n.max(2) as f64).log2();
                let k = log2_n.cbrt().floor() as usize;
                let t = log2_n.powf(2.0/3.0).floor() as usize;
                println!("n={:5} deg={} seed={} k={} t={} -> diffs={}", n, deg, seed, k, t, diffs);
            }
        }
    }
}

fn approx_eq(a: f64, b: f64) -> bool {
    if a.is_infinite() && b.is_infinite() { return true; }
    if a.is_infinite() != b.is_infinite() { return false; }
    let scale = a.abs().max(b.abs()).max(1.0);
    (a - b).abs() <= 1e-9 * scale
}
