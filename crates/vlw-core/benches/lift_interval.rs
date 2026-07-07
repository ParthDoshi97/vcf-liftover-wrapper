//! Throughput benchmark for [`ChainMachine::lift_interval`].
//!
//! Builds synthetic chains with an increasing number of ungapped blocks and
//! times random point lifts. Because the underlying interval index (rust-lapper
//! / coitrees) answers overlap queries in ~O(log n + k) rather than scanning
//! every block, per-query time should grow far slower than the block count —
//! roughly flat across 1k → 10k → 100k blocks. Compare the reported times across
//! the `blocks/*` group to confirm sub-linear scaling.

use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion, Throughput};
use vlw_core::ChainMachine;

/// Builds a single chain over `seq0 -> seq1` with `blocks` ungapped blocks of
/// `block` bases each, separated by `gap` bases on both sequences.
fn many_block_chain(blocks: usize, block: u64, gap: u64) -> (ChainMachine, u64) {
    let span = block + gap;
    let total = blocks as u64 * block + (blocks as u64 - 1) * gap;
    let mut data = format!("chain 0 seq0 {total} + 0 {total} seq1 {total} + 0 {total} 0\n");
    for i in 0..blocks {
        if i + 1 == blocks {
            data.push_str(&format!("{block}\n"));
        } else {
            data.push_str(&format!("{block}\t{gap}\t{gap}\n"));
        }
    }
    let machine = ChainMachine::from_reader(data.as_bytes()).expect("valid chain");
    (machine, blocks as u64 * span)
}

/// Deterministic LCG so the benchmark has no rand dependency and is reproducible.
fn lcg(state: &mut u64) -> u64 {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    *state >> 16
}

fn bench_lift(c: &mut Criterion) {
    let mut group = c.benchmark_group("lift_interval/blocks");
    for &blocks in &[1_000usize, 10_000, 100_000] {
        let (machine, extent) = many_block_chain(blocks, 100, 20);
        group.throughput(Throughput::Elements(1));
        group.bench_with_input(BenchmarkId::from_parameter(blocks), &blocks, |b, _| {
            let mut state = 0x9e3779b97f4a7c15u64;
            b.iter(|| {
                let p = lcg(&mut state) % (extent - 1);
                std::hint::black_box(machine.lift_interval("seq0", p, p + 1));
            });
        });
    }
    group.finish();
}

criterion_group!(benches, bench_lift);
criterion_main!(benches);
