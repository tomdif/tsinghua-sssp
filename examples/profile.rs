use tsinghua_sssp::{graph::random_sparse, tsinghua::tsinghua_sssp};

fn main() {
    let g = random_sparse(1_000_000, 4, 0.1, 1.0, 0xC01D);
    // Many iterations so samply has plenty of samples.
    let mut acc = 0.0;
    for _ in 0..30 {
        let d = tsinghua_sssp(&g, 0);
        acc += d.iter().filter(|&&x| x.is_finite()).count() as f64;
    }
    println!("acc: {}", acc);
}
