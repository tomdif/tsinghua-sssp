use criterion::{criterion_group, criterion_main, Criterion};
use tsinghua_sssp::{dijkstra::dijkstra, graph::random_sparse, tsinghua::tsinghua_sssp};

fn bench_sssp(c: &mut Criterion) {
    // Edge sparsity = 4 (m ≈ 4n). This is where the asymptotic gap should
    // matter most: Dijkstra is O(m + n log n) = O(n log n), Tsinghua O(m log^{2/3} n)
    // = O(n log^{2/3} n). With our O(log N) per-op D-structure though, our
    // implementation is closer to O(m log n) per call — expect Dijkstra to win
    // until the asymptotic D-structure replacement.
    let sizes = [
        (1_000usize, 4usize),
        (10_000, 4),
        (100_000, 4),
        (1_000_000, 4),
        (100_000, 16),
        (1_000_000, 16),
    ];
    for &(n, deg) in &sizes {
        let g = random_sparse(n, deg, 0.1, 1.0, 0xC01D);
        let mut grp = c.benchmark_group(format!("n{}_d{}", n, deg));
        grp.sample_size(10);
        grp.bench_function("dijkstra", |b| b.iter(|| dijkstra(&g, 0)));
        grp.bench_function("tsinghua", |b| b.iter(|| tsinghua_sssp(&g, 0)));
        grp.finish();
    }
}

criterion_group!(benches, bench_sssp);
criterion_main!(benches);
