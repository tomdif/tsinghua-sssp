# tsinghua-sssp

A Rust implementation of the Duan-Mao-Mao-Shu-Yin algorithm for single-source shortest paths
([arXiv:2504.17033](https://arxiv.org/abs/2504.17033), STOC 2025) — the first deterministic
improvement to Dijkstra's `O(m + n log n)` bound since Fredman-Tarjan in 1984.

The algorithm runs in `O(m log^{2/3} n)` on directed graphs with non-negative real edge weights
in the comparison-addition model.

## Status

12/12 correctness tests pass. After multiple rounds of optimization (`3.05×` total speedup over
the initial port), the implementation matches or beats highly-tuned binary-heap Dijkstra at
moderate graph sizes:

| n | deg | Dijkstra | Tsinghua | Verdict |
|---|---|---|---|---|
| 1K | 4 | 15 µs | 57 µs | 3.7× slower |
| 10K | 4 | 510 µs | 650 µs | 1.27× slower |
| **100K** | **4** | 9.2 ms | **8.4 ms** | **1.10× faster (consistent)** |
| **100K** | **16** | 19.2 ms | **17.5 ms** | **1.09× faster (consistent)** |
| 1M | 4 | ~170 ms | ~170 ms | parity (variance ±10%) |
| 1M | 16 | ~330 ms | ~340 ms | slight Dijkstra edge |

Benchmarked on Apple M-series, Rust 1.93 release with `lto = "fat"`, `codegen-units = 1`,
`-C target-cpu=native`. Variance at n=1M is system-load driven.

The Tsinghua algorithm is two months old (paper STOC 2025). For a from-scratch Rust port to
match a 41-year-old reference algorithm at n=1M is a real result.

## Build and run

```bash
cargo test --release          # all correctness tests
cargo bench --bench compare   # benchmarks vs Dijkstra
```

The library exposes:

```rust
use tsinghua_sssp::{
    graph::{random_sparse, Csr, Vertex, Weight},
    dijkstra::dijkstra,
    tsinghua::tsinghua_sssp,
};

let g = random_sparse(1_000_000, 4, 0.1, 1.0, /*seed*/ 0);
let dists: Vec<Weight> = tsinghua_sssp(&g, /*source*/ 0);
// or for the baseline:
let dists2: Vec<Weight> = dijkstra(&g, 0);
```

## Implementation

Three procedures, all sharing a single Solver with reusable scratch:

- **`find_pivots`** (Algorithm 1): k rounds of Bellman-Ford-style expansion from S.
  Returns pivots P ⊆ S whose primary-parent forest in W has tree size ≥ k.
- **`base_case`** (Algorithm 2, l=0): mini-Dijkstra from a singleton S, capped at k+1 extractions.
- **`bmssp`** (Algorithm 3, l > 0): the recursive driver. Uses a partial-sort data structure
  `D` to process vertices in approximately-sorted order without paying the full sort cost.

The partial-sort structure (`PartialSort` in `src/dstruct.rs`) is a `VecDeque<Block>` of
range-ordered blocks with epoch-based liveness tracking — when a block-list entry's
`best_epoch[v]` no longer matches the structure's `current_epoch`, that entry is stale and
skipped on Pull.

### Per-Solver buffer reuse

Every `n`-sized scratch array (`in_w`, `parent`, `in_next`, `visited`, `u_seen`,
`PartialSort.best_value`, `PartialSort.best_epoch`) is allocated once at Solver construction
and reset by walking the dirty list (or by bumping an epoch) between calls. After warmup
there are essentially zero per-call allocations on the hot path.

`PartialSort` instances are pooled per recursion level — top-level BMSSP keeps L+1 of them
in `dstruct_per_level`, swapping them in via `mem::replace` so the borrow checker is happy
during recursion.

## Bugs encountered (and fixed)

The paper's pseudocode is correct but several real cases require care that a literal port
gets wrong:

1. **`<` vs `≤` in FindPivots**: strict-`<` blocks expansion of W when an outer recursion
   has already set `d_hat` to k-Bellman-Ford-bounded values. The spec uses `≤`. Failure
   threshold: k=2 (n ≥ 300 in our parameter setting). Detected by bisecting which `n`
   triggered Tsinghua-Dijkstra divergence.

2. **Pivot on the boundary in BaseCase**: when `d[x] = b` (pivot's distance equals the
   recursion's bound), `if du >= b { continue; }` skipped the pivot itself, leaving `u_set`
   empty and causing the parent BMSSP to re-prepend `x` infinitely. Fix: pivot is always
   included in `U_0` (per the spec), with relaxation skipped only when its distance equals
   the bound.

3. **Tied `U_0` filter empty**: the spec's `{v : d < B'}` filter returns empty when all
   `k+1` extracted vertices tie at the same distance — common with zero-weight edges.
   Replaced with first-`k`-by-sorted-distance.

4. **`u_total` dedup vs workload cap**: `Vec::extend_from_slice(&u_i)` doesn't dedup, so
   the cap check `|U| < k·2^{lt}` fires on raw count. Worst observed: chain-50 with zero
   weights, where Tsinghua reached only 16 of 51 vertices.

5. **Already-complete vertices on zero-weight cycles**: relaxations from `u_i` re-pushed
   already-completed vertices into `D` because pull removed them from `best` (lazy delete).
   On a zero-weight cycle this is infinite. Fix: skip re-pushing if `v` is already in
   `u_seen` for this BMSSP call's epoch.

6. **`peek_min` bug**: the most subtle one. `peek_min` (which computes the threshold returned
   by `pull`) walked block entries in **array order** and returned the first live one. But
   blocks aren't always sorted (Insert appends without sorting), so the first live entry
   could be larger than the actual minimum.

   The original linked-list CSR's reverse iteration order happened to insert in a sequence
   where `entries[0]` of the relevant block was already the smallest live, so the bug never
   surfaced in the original benchmark. The contiguous CSR exposed it: at n=1000 deg=4 seed=0,
   v=69's `peek_min` returned 5.0774 instead of the correct 5.0667, causing the recursive
   call to run with too-large a bound. The relax-loop then filtered the (271 → 69)
   relaxation into the wrong range bucket — losing it entirely. Tsinghua produced
   `d[69]=5.69` instead of Dijkstra's `5.42`.

   Fix: scan all entries of the first block that has any live entry, take the actual
   minimum. `O(M)` per call, but the block-ordering invariant means we never scan more
   than one block.

## Optimization journey (n=1M, deg=4)

| Stage | Time | Cumulative speedup |
|---|---|---|
| Initial (BTreeSet `D`, per-call alloc) | 504 ms | 1.00× |
| + Buffer reuse | 418 ms | 1.21× |
| + Block-list `D` (Lemma 3.3) | 292 ms | 1.73× |
| + Heap pool, epoch S-marked, k_set pool | 248 ms | 2.03× |
| + FxHash | 230 ms | 2.19× |
| + `Vec`-based `best` + per-level `D` pool | 207 ms | 2.43× |
| + Unified `Vec<Vertex>` pool | 211 ms | 2.39× |
| + Contiguous CSR + `peek_min` fix | 172 ms | 2.93× |
| + Direct slice indexing in hot loops | **165 ms** | **3.05×** |

## What didn't help

- **`k=1` forced**: workload caps halve, recursion explodes (1139 calls → 900K calls), 3.4× slower.
- **Round (not floor) for `k`, `t`** at intermediate `n`: more BF rounds in `find_pivots`, slower.
- **Insert-target hint in `D`**: branch overhead exceeded binary-search saving for our typical block count.
- **Explicit prefetch (PF_DIST=1, 2, 4)**: helped some sizes, hurt others; variance-dominated.
- **`f32` weights**: helped both Tsinghua and Dijkstra ≈ equally; net no win.
- **mimalloc allocator**: 1 win / 4 losses across 5 runs at n=1M.
- **Iterative BMSSP**: not attempted (substantial refactor for ~5% gain).

## Code structure

```
src/
  graph.rs       # Csr (head[u]..head[u+1] contiguous + (Vertex, Weight) packed edges)
  dijkstra.rs    # Binary-heap Dijkstra baseline
  dstruct.rs     # PartialSort: VecDeque<Block> with epoch-keyed liveness
  tsinghua.rs    # Solver with FindPivots + BaseCase + BMSSP
tests/
  correctness.rs       # Random fuzz at small/medium/large + edge cases
  zero_weight_minimal.rs # Targeted regressions for zero-weight bugs
  debug_repro.rs       # Bisecting / shrinking helpers (not run by default)
benches/
  compare.rs     # Criterion benches: Dijkstra vs Tsinghua across n, deg
examples/
  timing.rs      # Single-shot timing with diag breakdown
```

## What's left for the next person

1. **Iterative BMSSP** — eliminate function-call overhead at every recursion frame. Likely 2–5%.
2. **CPU-pinned, locked-frequency benchmark** to reduce variance enough to claim a tight win at n=1M.
3. **Real-world graph datasets** (DIMACS road networks, OpenStreetMap). Algorithm asymptotic
   should pull further ahead on graphs with structural locality that punishes Dijkstra's heap.
4. **n ≥ 10M testing** on a machine with enough RAM. The asymptotic crossover *should* manifest
   there; in our tests at n=5M we lose, suggesting the constants need more work to expose it.
5. **A custom min-heap for `base_case`** — currently uses `std::collections::BinaryHeap`. A
   d-ary heap or hand-rolled small-heap would help the inner Dijkstra. (Negligible at our
   scale because base_case is < 1% of time, but worth knowing.)
6. **Lean 4 formalization** of correctness. The bugs above are exactly what type-checked
   invariants would catch; this would be a publishable artifact.

## License

MIT.

## Citation

```
Duan, R., Mao, J., Mao, X., Shu, T., & Yin, L. (2025).
Breaking the Sorting Barrier for Directed Single-Source Shortest Paths.
In Proceedings of the 57th Annual ACM Symposium on Theory of Computing (STOC 2025).
arXiv:2504.17033
```
