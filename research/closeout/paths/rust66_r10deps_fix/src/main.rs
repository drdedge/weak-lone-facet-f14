//! Clean-room multi-threaded exact i128 Rust prover for `R10` dependencies and
//! self-tests against `research/closeout/paths/lf66c/` (`a27ang`, `c17base`, `e23b`).
//!
//! Compile: `rustc --edition 2021 -O -C overflow-checks=yes src/main.rs -o rust66_r10deps.exe`
//! Zero floating point is used in any deciding comparison; floats appear only when printing
//! human-readable summary diagnostics after an exact integer decision is complete.

mod deps;
mod tpk;
mod u256;

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::Instant;
use tpk::{
    b_hi, b_lo, box_rat_hi, box_rat_lo, cover_box, make_pivot, make_pivot_actual, mulu,
    plane_test, rat_hi, rat_lo, volume_test, Box5, CoverStats, Cube, Fan, S,
};
use u256::BSCALE;

/// Split a root box along its widest weighted dimensions until we have at least `min_shards`
/// closed sub-boxes (disjoint interiors, exact Kraft sum = 1, union == root).
fn shard_box(root: Box5, weights: [i128; 5], min_shards: usize) -> Vec<Box5> {
    let mut boxes = vec![root];
    let width0: [i128; 5] = [
        root[0].1 - root[0].0,
        root[1].1 - root[1].0,
        root[2].1 - root[2].0,
        root[3].1 - root[3].0,
        root[4].1 - root[4].0,
    ];
    while boxes.len() < min_shards {
        let b = boxes.remove(0);
        let mut best_k = 0usize;
        let mut best_num = 0i128;
        let mut best_den = 1i128;
        let mut found = false;
        for i in 0..5 {
            let w0 = width0[i];
            let w = b[i].1 - b[i].0;
            if w0 == 0 || w <= 1 {
                continue;
            }
            let num = w * weights[i];
            if !found || !u256::U256::mul_ge_i128(best_num, w0, num, best_den) {
                found = true;
                best_k = i;
                best_num = num;
                best_den = w0;
            }
        }
        if !found {
            boxes.push(b);
            break;
        }
        let (l, h) = b[best_k];
        let m = l + (h - l) / 2;
        let mut c1 = b;
        c1[best_k] = (l, m);
        let mut c2 = b;
        c2[best_k] = (m, h);
        boxes.push(c1);
        boxes.push(c2);
    }
    boxes
}

/// Deterministic parallel cover over `shards` using `std::thread::scope` work-stealing.
/// Tracks exact split nodes (internal shard splits + per-shard cover nodes) and asserts
/// `nodes + 1 == 2 * leaves` on every completed cover tree.
fn run_parallel<F>(
    name: &str,
    root: Box5,
    weights: [i128; 5],
    min_shards: usize,
    max_nodes_per_shard: u64,
    min_width: i128,
    n_threads: usize,
    expect_pass: bool,
    test_fn: F,
) -> bool
where
    F: Fn(&Box5) -> Option<(usize, Option<i128>)> + Sync,
{
    let t0 = Instant::now();
    let root_width0: [i128; 5] = [
        root[0].1 - root[0].0,
        root[1].1 - root[1].0,
        root[2].1 - root[2].0,
        root[3].1 - root[3].0,
        root[4].1 - root[4].0,
    ];
    let shards = shard_box(root, weights, min_shards);
    let n_shards = shards.len();
    assert!(n_shards >= 1);
    let split_nodes = (n_shards - 1) as u64;

    let next_idx = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let results: Vec<std::sync::Mutex<Option<CoverStats>>> =
        (0..n_shards).map(|_| std::sync::Mutex::new(None)).collect();

    std::thread::scope(|scope| {
        for _ in 0..n_threads.min(n_shards) {
            scope.spawn(|| loop {
                if failed.load(Ordering::Relaxed) {
                    break;
                }
                let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                if idx >= n_shards {
                    break;
                }
                let st = cover_box(
                    shards[idx],
                    root_width0,
                    weights,
                    max_nodes_per_shard,
                    min_width,
                    |b| test_fn(b),
                );
                if !st.ok {
                    failed.store(true, Ordering::Relaxed);
                }
                *results[idx].lock().unwrap() = Some(st);
            });
        }
    });

    let mut total_nodes = split_nodes;
    let mut total_leaves = [0u64; 8];
    let mut min_gap: Option<i128> = None;
    let mut all_ok = true;
    let mut bad_box: Option<Box5> = None;
    let mut checksum: u64 = 0xcbf29ce484222325u64;
    let mut ran_shards = 0usize;

    for r in &results {
        if let Some(st) = r.lock().unwrap().clone() {
            ran_shards += 1;
            total_nodes += st.nodes;
            for i in 0..8 {
                total_leaves[i] += st.leaves[i];
                checksum = checksum.wrapping_mul(0x100000001b3).wrapping_add(st.leaves[i]);
            }
            checksum = checksum.wrapping_mul(0x100000001b3).wrapping_add(st.nodes);
            if let Some(g) = st.min_gap {
                min_gap = Some(match min_gap {
                    None => g,
                    Some(prev) => prev.min(g),
                });
            }
            if !st.ok {
                all_ok = false;
                if bad_box.is_none() {
                    bad_box = st.unresolved;
                }
            }
        } else {
            all_ok = false;
        }
    }

    let leaf_sum: u64 = total_leaves.iter().sum();
    let elapsed = t0.elapsed().as_secs_f64();
    let gap_str = match min_gap {
        None => "None".to_string(),
        Some(g) => format!("{:.6e}", (g as f64) / (S as f64)),
    };
    if all_ok {
        assert_eq!(ran_shards, n_shards);
        assert_eq!(
            total_nodes + 1,
            2 * leaf_sum,
            "{}: tree invariant failed ({} + 1 != 2 * {})",
            name,
            total_nodes,
            leaf_sum
        );
    }
    println!(
        "{} | {} | shards {}/{} | nodes {} | leaves {} ({:?}) | min_gap {} | csum {:016x} | {:.3}s",
        name,
        if all_ok { "PASS" } else { "FAIL" },
        ran_shards,
        n_shards,
        total_nodes,
        leaf_sum,
        &total_leaves[..6],
        gap_str,
        checksum,
        elapsed
    );
    if !all_ok {
        if let Some(b) = bad_box {
            let disp: Vec<(f64, f64)> = b
                .iter()
                .map(|&(l, h)| ((l as f64) / (BSCALE as f64), (h as f64) / (BSCALE as f64)))
                .collect();
            println!("  unresolved box: {:?}", disp);
        }
    }
    all_ok == expect_pass
}

fn run_a27ang(case: u32, glo_num: i128, glo_den: i128, n_threads: usize, expect_pass: bool) -> bool {
    let z = 3;
    let nf = 30;
    let kap = rat_hi(112, 100);
    let tilts: &[(i128, i128)] = &[
        (17, 100), (23, 100), (11, 100), (30, 100), (6, 100), (40, 100), (53, 100), (14, 100), (35, 100),
    ];
    let fan = Fan::new(nf, 0);
    let cube = Cube::new(z);
    let (depth_b, b_range) = if case == 32 {
        (2u32, (box_rat_lo(9, 100), box_rat_hi(82, 100)))
    } else {
        (3u32, (box_rat_lo(-21, 1000), box_rat_hi(80, 100)))
    };
    let root: Box5 = [
        (box_rat_lo(-21, 1000), box_rat_hi(80, 100)),
        (box_rat_lo(80, 100), BSCALE),
        b_range,
        (box_rat_lo(80, 100), BSCALE),
        (box_rat_lo(glo_num, glo_den), BSCALE),
    ];
    let label = format!("a27ang_{}_{}", case, if expect_pass { "main" } else { "ctl_glo-1" });
    let min_w = box_rat_hi(1, 10_000_000);
    run_parallel(
        &label,
        root,
        [4, 3, 4, 3, 2],
        if expect_pass { 32 } else { 1 },
        400_000,
        min_w,
        n_threads,
        expect_pass,
        |b| {
            let a = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[1].0), b_hi(b[1].1), 3);
            let bb = make_pivot(b_lo(b[2].0), b_hi(b[2].1), b_lo(b[3].0), b_hi(b[3].1), depth_b);
            let g0 = b_lo(b[4].0).max(-S);
            let g1 = b_hi(b[4].1).min(S);
            if volume_test(&a, &bb, g0, g1, kap, &cube, 8) {
                return Some((0, None));
            }
            if let Some(gap) = plane_test(&a, &bb, g0, g1, kap, &fan, tilts, 8, false) {
                return Some((1, Some(gap)));
            }
            if let Some(gap) = plane_test(&bb, &a, g0, g1, kap, &fan, tilts, 8, false) {
                return Some((2, Some(gap)));
            }
            None
        },
    )
}

fn run_c17base(mode: u32, cap_num: i128, cap_den: i128, n_threads: usize, expect_pass: bool) -> bool {
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[
        (18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100),
    ];
    let kap = S;
    let cap_s = rat_hi(cap_num, cap_den);
    let c95_s = rat_lo(95, 100);
    let c95_hi = rat_hi(95, 100);
    let s95_s = rat_hi(313, 1000);
    assert!(s95_s * s95_s > S * (S - (95 * 95 * S) / 10000));
    let root: Box5 = if mode == 0 {
        [
            (-BSCALE, box_rat_hi(95, 100)),
            (-BSCALE, BSCALE),
            (0, box_rat_hi(cap_num, cap_den)),
            (0, box_rat_hi(cap_num, cap_den)),
            (-BSCALE, BSCALE),
        ]
    } else {
        [
            (-BSCALE, BSCALE),
            (-BSCALE, BSCALE),
            (0, box_rat_hi(cap_num, cap_den)),
            (0, box_rat_hi(cap_num, cap_den)),
            (-BSCALE, BSCALE),
        ]
    };
    let label = format!("c17base_m{}_{}", mode, if expect_pass { "main" } else { "ctl_cap1" });
    let min_w = box_rat_hi(1, 10_000_000);
    let max_n = if expect_pass { 3_000_000 } else { 200_000 };
    run_parallel(
        &label,
        root,
        [3, 3, 4, 4, 1],
        if expect_pass { 512 } else { 1 },
        max_n,
        min_w,
        n_threads,
        expect_pass,
        |b| {
            let u0 = b_lo(b[0].0);
            let u1 = b_hi(b[0].1);
            let v0 = b_lo(b[1].0);
            let v1 = b_hi(b[1].1);
            let p0 = b_lo(b[2].0);
            let p1 = b_hi(b[2].1);
            let q0 = b_lo(b[3].0);
            let q1 = b_hi(b[3].1);
            let g0 = b_lo(b[4].0).max(-S);
            let g1 = b_hi(b[4].1).min(S);

            let p = if mode == 0 {
                make_pivot(u0, u1, p0, p1, 2)
            } else {
                let pv = make_pivot_actual(u0, u1, p0, p1, 3);
                if u1 < c95_s {
                    let bound = mulu(cap_s, mulu(c95_hi, u1) + mulu(s95_s, pv.arc.shi));
                    if p0 > bound {
                        return Some((1, None));
                    }
                }
                pv
            };
            let q = make_pivot(v0, v1, q0, q1, 2);
            if 3 * p.sup(p.arc.up(-S, 0), S) < S {
                return Some((0, None));
            }
            if let Some(gap) = plane_test(&p, &q, g0, g1, kap, &fan, tilts, 8, true) {
                return Some((2, Some(gap)));
            }
            if let Some(gap) = plane_test(&q, &p, g0, g1, kap, &fan, tilts, 8, true) {
                return Some((3, Some(gap)));
            }
            None
        },
    )
}

fn run_e23b(mode: u32, rhi_num: i128, rhi_den: i128, n_threads: usize, expect_pass: bool) -> bool {
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[
        (18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100),
    ];
    let kap = if mode == 2 { S } else { rat_hi(193, 186) };
    let c93_lo = rat_lo(93, 100);
    let c93_hi = rat_hi(93, 100);
    let s93_hi = rat_hi(3676, 10_000);
    assert!(s93_hi * s93_hi > S * (S - (93 * 93 * S) / 10_000));
    let root: Box5 = if mode == 2 {
        [
            (box_rat_lo(10, 100), box_rat_hi(999, 1000)),
            (box_rat_lo(701754, 1_000_000), box_rat_hi(rhi_num, rhi_den)),
            (box_rat_lo(10, 100), box_rat_hi(93, 100)),
            (box_rat_lo(833333, 1_000_000), BSCALE),
            (-BSCALE, 0),
        ]
    } else {
        [
            (box_rat_lo(10, 100), box_rat_hi(999, 1000)),
            (box_rat_lo(701754, 1_000_000), box_rat_hi(rhi_num, rhi_den)),
            (-BSCALE, BSCALE),
            (0, BSCALE),
            (-BSCALE, BSCALE),
        ]
    };
    let label = format!("e23b_m{}_{}", mode, if expect_pass { "main" } else { "ctl_rhi84" });
    let min_w = box_rat_hi(1, 10_000_000);
    let max_n = if expect_pass { 5_000_000 } else { 800_000 };
    run_parallel(
        &label,
        root,
        [3, 4, 3, 4, 1],
        if expect_pass { 512 } else { 1 },
        max_n,
        min_w,
        n_threads,
        expect_pass,
        |b| {
            let u0 = b_lo(b[0].0);
            let u1 = b_hi(b[0].1);
            let p0 = b_lo(b[1].0);
            let p1 = b_hi(b[1].1);
            let v0 = b_lo(b[2].0);
            let v1 = b_hi(b[2].1);
            let q0 = b_lo(b[3].0);
            let q1 = b_hi(b[3].1);
            let g0 = b_lo(b[4].0).max(-S);
            let g1 = b_hi(b[4].1).min(S);

            let a = make_pivot(u0, u1, p0, p1, 2);
            let bb = if mode == 2 {
                make_pivot(v0, v1, q0, q1, 2)
            } else {
                // 57 * q1 < 20 * (1 + v0)
                if 57 * q1 < 20 * (S + v0) {
                    return Some((0, None));
                }
                let pv = make_pivot_actual(v0, v1, q0, q1, 3);
                if v1 < c93_lo {
                    let bound = mulu(c93_hi, v1) + mulu(s93_hi, pv.arc.shi);
                    if q0 > bound {
                        return Some((1, None));
                    }
                }
                pv
            };
            if 3 * a.sup(a.arc.up(-S, 0), S) < S && 3 * bb.sup(bb.arc.up(-S, 0), S) < S {
                return Some((2, None));
            }
            if let Some(gap) = plane_test(&a, &bb, g0, g1, kap, &fan, tilts, 8, true) {
                return Some((3, Some(gap)));
            }
            if let Some(gap) = plane_test(&bb, &a, g0, g1, kap, &fan, tilts, 8, true) {
                return Some((4, Some(gap)));
            }
            None
        },
    )
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("selftest");
    let n_threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(4);
    let shard_range: Option<(usize, usize)> = match (args.get(2), args.get(3)) {
        (Some(a), Some(b)) => Some((a.parse().expect("bad shard start"), b.parse().expect("bad shard end"))),
        _ => None,
    };
    println!("rust66_r10deps_fix | mode={} | threads={} | S=2^{} | BSCALE=2^48", mode, n_threads, tpk::S_BITS);

    let mut all_ok = true;
    match mode {
        "selftest" => {
            all_ok &= run_a27ang(32, -1, 2, n_threads, true);
            all_ok &= run_a27ang(33, -1, 2, n_threads, true);
            all_ok &= run_a27ang(32, -1, 1, n_threads, false);
            all_ok &= run_a27ang(33, -1, 1, n_threads, false);
            all_ok &= run_c17base(1, 833334, 1_000_000, n_threads, true);
            all_ok &= run_c17base(1, 1, 1, n_threads, false);
        }
        "c17base0" => {
            all_ok &= run_c17base(0, 833334, 1_000_000, n_threads, true);
        }
        "e23b5" => {
            all_ok &= run_e23b(5, 80, 100, n_threads, true);
            all_ok &= run_e23b(5, 84, 100, n_threads, false);
        }
        "ctl-fail-exit" => {
            all_ok = run_a27ang(33, -1, 1, n_threads, true);
        }
        "e17prefix" => { all_ok &= deps::run_all_e17prefix(); }
        "c17angles" => { all_ok &= deps::run_c17angles(n_threads); }
        "c17both" => { all_ok &= deps::run_c17both(n_threads); }
        "c17high" => { all_ok &= deps::run_c17high(n_threads); }
        "c18proof" => { all_ok &= deps::run_c18proof(n_threads); }
        "c18proof_m9" => { all_ok &= deps::run_c18proof_mode("m9", n_threads, shard_range); }
        "c18proof_m10" => { all_ok &= deps::run_c18proof_mode("m10", n_threads, shard_range); }
        "c18proof_m11" => { all_ok &= deps::run_c18proof_mode("m11", n_threads, shard_range); }
        "c18proof_m12" => { all_ok &= deps::run_c18proof_mode("m12", n_threads, shard_range); }
        "c18proof_ctl" => { all_ok &= deps::run_c18proof_mode("ctl", n_threads, shard_range); }
        "a17joint" => { all_ok &= deps::run_a17joint(n_threads); }
        "l22quarter" => { all_ok &= deps::run_l22quarter(n_threads); }
        "l22quarter_22" => { all_ok &= deps::run_l22quarter_mode("22", n_threads, shard_range); }
        "l22quarter_32" => { all_ok &= deps::run_l22quarter_mode("32", n_threads, shard_range); }
        "l22quarter_33" => { all_ok &= deps::run_l22quarter_mode("33", n_threads, shard_range); }
        "l22quarter_ctl" => { all_ok &= deps::run_l22quarter_mode("ctl", n_threads, shard_range); }
        "alldeps" => {
            all_ok &= deps::run_all_e17prefix();
            all_ok &= deps::run_c17angles(n_threads);
            all_ok &= deps::run_c17both(n_threads);
            all_ok &= deps::run_c17high(n_threads);
            all_ok &= deps::run_c18proof(n_threads);
            all_ok &= deps::run_a17joint(n_threads);
            all_ok &= deps::run_l22quarter(n_threads);
        }
        _ => {
            eprintln!("unknown mode: {}", mode);
            std::process::exit(2);
        }
    }
    println!("OVERALL: {}", if all_ok { "PASS" } else { "FAIL" });
    std::process::exit(if all_ok { 0 } else { 1 });
}
