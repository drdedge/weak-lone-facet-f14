//! Multi-threaded exact i128 Rust prover for `lf66d` tail covers (`c26up`, `c27up`, `l22_32`),
//! cross-checks (`c26up_g1..g7`, `c27up_g1/g3`, `l22_22`, `l22_33`, `e23m2`, `c22m0`, `e25m2`),
//! fifth-direction controls (`fifthcheck`, `fifthgain`), and negative mutation controls.
//!
//! Compile:
//! `rustc --edition 2021 -O -C overflow-checks=yes src/main.rs -o rust66_s66p_tail.exe`

mod cov;
mod tpk;
mod tpk5;
mod u256;

use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Condvar, Mutex};
use std::time::Instant;

use cov::{
    cov2_ctx, cov2_root, cov2_test, cov3_ctx, cov3_root, cov3_test, cov4_ctx, cov4_root, cov4_test,
    cov5_ctx, cov5_root, cov5_test, Cov2Kind, Cov5Kind, COV2_LABELS, COV3_LABELS, COV4B_ALPHAS,
    COV4B_ALPHAS_FAST, COV4_LABELS, COV5_LABELS, DEFAULT_ALPHAS, WEIGHTS,
};
use tpk::{box_rat_hi, init_tables, Box5, CorrStat, MAX_LABELS, S};
use tpk5::{run_fifthcheck, run_fifthgain, BadFifth};
use u256::BSCALE;

/// Split a root box along its widest weighted side until we have at least `min_shards`
/// closed sub-boxes (disjoint interiors, exact union == root).
fn shard_box(root: Box5, weights: [i128; 5], min_shards: usize, absolute: bool) -> Vec<Box5> {
    let mut boxes = vec![root];
    let width0: [i128; 5] = [
        root[0].1 - root[0].0,
        root[1].1 - root[1].0,
        root[2].1 - root[2].0,
        root[3].1 - root[3].0,
        root[4].1 - root[4].0,
    ];
    let mut idx = 0usize;
    while boxes.len() < min_shards && idx < boxes.len() {
        let b = boxes[idx];
        let mut best_k: Option<usize> = None;
        let mut best_num = 0i128;
        let mut best_den = 1i128;
        for i in 0..5 {
            let w0 = width0[i];
            let w = b[i].1 - b[i].0;
            if w0 == 0 || w <= 1 {
                continue;
            }
            let num = w * weights[i];
            let better = if best_k.is_none() {
                true
            } else if absolute {
                num > best_num
            } else {
                !u256::U256::mul_ge_i128(best_num, w0, num, best_den)
            };
            if better {
                best_k = Some(i);
                best_num = num;
                best_den = w0;
            }
        }
        let Some(k) = best_k else {
            idx += 1;
            continue;
        };
        let (l, h) = b[k];
        let m = l + (h - l) / 2;
        let mut c1 = b;
        c1[k] = (l, m);
        let mut c2 = b;
        c2[k] = (m, h);
        boxes[idx] = c1;
        boxes.push(c2);
        // Round-robin BFS-like splitting keeps shard sizes balanced.
        idx += 1;
        if idx >= boxes.len() {
            idx = 0;
        }
    }
    boxes
}

fn fmt_leaves(leaves: &[u64; MAX_LABELS], labels: &[&str]) -> String {
    let mut parts = Vec::new();
    for (i, &lab) in labels.iter().enumerate() {
        if leaves[i] > 0 {
            parts.push(format!("{}: {}", lab, leaves[i]));
        }
    }
    format!("{{{}}}", parts.join(", "))
}

#[inline]
fn pick_split_dim(b: &Box5, width0: &[i128; 5], weights: &[i128; 5], min_width: i128, absolute: bool) -> Option<usize> {
    let mut best_k: Option<usize> = None;
    let mut best_num: i128 = 0;
    let mut best_den: i128 = 1;
    for i in 0..5 {
        let w0 = width0[i];
        let w = b[i].1 - b[i].0;
        if w0 == 0 || w <= min_width {
            continue;
        }
        let num = w * weights[i];
        let better = if best_k.is_none() {
            true
        } else if absolute {
            num > best_num
        } else {
            !u256::U256::mul_ge_i128(best_num, w0, num, best_den)
        };
        if better {
            best_k = Some(i);
            best_num = num;
            best_den = w0;
        }
    }
    best_k
}

/// Dynamic work-stealing parallel cover using `std::thread::scope`.
/// Single-threaded (`n_threads == 1`) reproduces the exact DFS tree of `lf66d`.
/// Multi-threaded dynamically shares sub-boxes across all cores whenever the global queue runs low,
/// ensuring 100% CPU saturation even on deep asymmetric subtrees.
/// Asserts `nodes + 1 == 2 * leaf_sum` on every completed cover tree.
#[allow(clippy::too_many_arguments)]
fn run_parallel<F>(
    name: &str,
    root: Box5,
    weights: [i128; 5],
    labels: &[&str],
    absolute: bool,
    min_shards: usize,
    max_nodes_total: u64,
    min_width: i128,
    n_threads: usize,
    expect_pass: bool,
    test_fn: F,
) -> bool
where
    F: Fn(&Box5, &mut CorrStat) -> Option<(usize, Option<i128>)> + Sync,
{
    let t0 = Instant::now();
    let root_width0: [i128; 5] = [
        root[0].1 - root[0].0,
        root[1].1 - root[1].0,
        root[2].1 - root[2].0,
        root[3].1 - root[3].0,
        root[4].1 - root[4].0,
    ];
    let initial = if n_threads <= 1 {
        vec![root]
    } else {
        shard_box(root, weights, min_shards, absolute)
    };
    let n_shards = initial.len();
    assert!(n_shards >= 1);
    let split_nodes = (n_shards - 1) as u64;
    let workers = n_threads.max(1);
    let share_target = workers * 8;
    if workers > 1 {
        eprintln!("  [{}] started {} shards on {} threads (max_nodes={})", name, n_shards, workers, max_nodes_total);
    }

    let work = Mutex::new((initial, 0usize)); // (queue, active_workers)
    let cv = Condvar::new();
    let q_len_approx = AtomicUsize::new(n_shards);
    let failed = AtomicBool::new(false);
    let nodes_acc = AtomicU64::new(split_nodes);
    let leaves_acc = AtomicU64::new(0);
    let last_report_ms = AtomicU64::new(0);

    struct WorkerOut {
        nodes: u64,
        leaves: [u64; MAX_LABELS],
        corr: CorrStat,
        min_gap: Option<i128>,
        unresolved: Option<Box5>,
        fail_reason: Option<&'static str>,
    }
    let outs: Vec<Mutex<Option<WorkerOut>>> = (0..workers).map(|_| Mutex::new(None)).collect();

    std::thread::scope(|scope| {
        for tid in 0..workers {
            let out_slot = &outs[tid];
            let work_ref = &work;
            let cv_ref = &cv;
            let q_approx = &q_len_approx;
            let failed_ref = &failed;
            let nodes_ref = &nodes_acc;
            let leaves_ref = &leaves_acc;
            let report_ref = &last_report_ms;
            let test_ref = &test_fn;
            scope.spawn(move || {
                let mut local_nodes = 0u64;
                let mut batch_nodes = 0u64;
                let mut batch_leaves = 0u64;
                let mut local_leaves = [0u64; MAX_LABELS];
                let mut local_corr = CorrStat::default();
                let mut local_min_gap: Option<i128> = None;
                let mut unresolved: Option<Box5> = None;
                let mut fail_reason: Option<&'static str> = None;
                let mut stack: Vec<Box5> = Vec::with_capacity(128);

                loop {
                    if failed_ref.load(Ordering::Relaxed) {
                        break;
                    }
                    if stack.is_empty() {
                        let mut guard = work_ref.lock().unwrap();
                        loop {
                            if failed_ref.load(Ordering::Relaxed) {
                                drop(guard);
                                break;
                            }
                            if let Some(b) = guard.0.pop() {
                                guard.1 += 1;
                                q_approx.store(guard.0.len(), Ordering::Relaxed);
                                stack.push(b);
                                break;
                            }
                            if guard.1 == 0 {
                                cv_ref.notify_all();
                                drop(guard);
                                break;
                            }
                            guard = cv_ref.wait(guard).unwrap();
                        }
                        if stack.is_empty() {
                            break;
                        }
                    }

                    let mut steps = 0usize;
                    while let Some(b) = stack.pop() {
                        if failed_ref.load(Ordering::Relaxed) {
                            break;
                        }
                        local_nodes += 1;
                        batch_nodes += 1;
                        steps += 1;

                        if let Some((lab, gap)) = test_ref(&b, &mut local_corr) {
                            local_leaves[lab] += 1;
                            batch_leaves += 1;
                            if let Some(g) = gap {
                                local_min_gap = Some(match local_min_gap {
                                    None => g,
                                    Some(prev) => prev.min(g),
                                });
                            }
                        } else if let Some(k) = pick_split_dim(&b, &root_width0, &weights, min_width, absolute) {
                            let (l, h) = b[k];
                            let m = l + (h - l) / 2;
                            let mut c1 = b;
                            c1[k] = (l, m);
                            let mut c2 = b;
                            c2[k] = (m, h);
                            stack.push(c2);
                            stack.push(c1);
                        } else {
                            unresolved = Some(b);
                            fail_reason = Some("min_width");
                            failed_ref.store(true, Ordering::Relaxed);
                            cv_ref.notify_all();
                            break;
                        }

                        if batch_nodes >= 256 {
                            let cur_n = nodes_ref.fetch_add(batch_nodes, Ordering::Relaxed) + batch_nodes;
                            let cur_l = leaves_ref.fetch_add(batch_leaves, Ordering::Relaxed) + batch_leaves;
                            batch_nodes = 0;
                            batch_leaves = 0;
                            if cur_n > max_nodes_total {
                                unresolved = stack.last().copied().or(Some(b));
                                fail_reason = Some("max_nodes");
                                failed_ref.store(true, Ordering::Relaxed);
                                cv_ref.notify_all();
                                break;
                            }
                            if workers > 1 {
                                let now_ms = t0.elapsed().as_millis() as u64;
                                let prev_ms = report_ref.load(Ordering::Relaxed);
                                if now_ms >= prev_ms + 5000
                                    && report_ref
                                        .compare_exchange(prev_ms, now_ms, Ordering::Relaxed, Ordering::Relaxed)
                                        .is_ok()
                                {
                                    let secs = (now_ms as f64) / 1000.0;
                                    let rate = (cur_n as f64) / secs.max(0.001);
                                    eprintln!(
                                        "  [{}] {:.1}s | nodes {} | leaves {} | q~{} | {:.0} n/s",
                                        name,
                                        secs,
                                        cur_n,
                                        cur_l,
                                        q_approx.load(Ordering::Relaxed),
                                        rate
                                    );
                                }
                            }
                        }

                        if workers > 1 && steps >= 32 && stack.len() >= 4 && q_approx.load(Ordering::Relaxed) < share_target {
                            let mut guard = work_ref.lock().unwrap();
                            if guard.0.len() < share_target {
                                let give = stack.len() / 2;
                                for box_share in stack.drain(0..give) {
                                    guard.0.push(box_share);
                                }
                                q_approx.store(guard.0.len(), Ordering::Relaxed);
                                cv_ref.notify_all();
                            }
                            drop(guard);
                            steps = 0;
                        }
                    }

                    let mut guard = work_ref.lock().unwrap();
                    guard.1 -= 1;
                    if guard.0.is_empty() && guard.1 == 0 {
                        cv_ref.notify_all();
                    }
                    drop(guard);
                }

                if batch_nodes > 0 {
                    nodes_ref.fetch_add(batch_nodes, Ordering::Relaxed);
                }
                if batch_leaves > 0 {
                    leaves_ref.fetch_add(batch_leaves, Ordering::Relaxed);
                }
                *out_slot.lock().unwrap() = Some(WorkerOut {
                    nodes: local_nodes,
                    leaves: local_leaves,
                    corr: local_corr,
                    min_gap: local_min_gap,
                    unresolved,
                    fail_reason,
                });
            });
        }
    });

    let mut total_nodes = split_nodes;
    let mut total_leaves = [0u64; MAX_LABELS];
    let mut total_corr = CorrStat::default();
    let mut min_gap: Option<i128> = None;
    let all_ok = !failed.load(Ordering::Relaxed);
    let mut bad_box: Option<Box5> = None;
    let mut fail_reason: Option<&'static str> = None;

    for r in &outs {
        if let Some(w) = r.lock().unwrap().take() {
            total_nodes += w.nodes;
            total_corr.add_assign(&w.corr);
            for i in 0..MAX_LABELS {
                total_leaves[i] += w.leaves[i];
            }
            if let Some(g) = w.min_gap {
                min_gap = Some(match min_gap {
                    None => g,
                    Some(prev) => prev.min(g),
                });
            }
            if w.unresolved.is_some() && bad_box.is_none() {
                bad_box = w.unresolved;
                fail_reason = w.fail_reason;
            }
        }
    }

    let mut checksum: u64 = 0xcbf29ce484222325u64;
    checksum = checksum.wrapping_mul(0x100000001b3).wrapping_add(total_nodes);
    for &lv in &total_leaves {
        checksum = checksum.wrapping_mul(0x100000001b3).wrapping_add(lv);
    }

    let leaf_sum: u64 = total_leaves.iter().sum();
    let elapsed = t0.elapsed().as_secs_f64();
    let gap_str = match min_gap {
        None => "None".to_string(),
        Some(g) => format!("{:.6e}", (g as f64) / (S as f64)),
    };
    if all_ok {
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
        "{} | {} | shards {} | nodes {} | leaves {} {} | corr (own:{} oth:{} iA:{} iB:{} f5:{} t2:{}) | min_gap {} | csum {:016x} | {:.3}s",
        name,
        if all_ok { "PASS" } else { "FAIL" },
        n_shards,
        total_nodes,
        leaf_sum,
        fmt_leaves(&total_leaves, labels),
        total_corr.own,
        total_corr.oth,
        total_corr.incl_a,
        total_corr.incl_b,
        total_corr.fifth,
        total_corr.tri2,
        gap_str,
        checksum,
        elapsed
    );
    if !all_ok {
        if let Some(reason) = fail_reason {
            println!("  fail_reason: {}", reason);
        }
        if let Some(b) = bad_box {
            println!("  exact box scale={BSCALE}: {b:?}");
            let disp: Vec<(f64, f64)> = b
                .iter()
                .map(|&(l, h)| ((l as f64) / (BSCALE as f64), (h as f64) / (BSCALE as f64)))
                .collect();
            println!("  unresolved box: {:?}", disp);
        }
    }
    all_ok == expect_pass
}

fn default_threads() -> usize {
    std::thread::available_parallelism().map(|n| n.get()).unwrap_or(24)
}

fn cmd_fifth_controls() -> i32 {
    let mut ok = true;
    let (_, v, _) = run_fifthcheck(4000, 1, 1, 12, BadFifth::None);
    ok &= v == 0;
    let (_, v, _) = run_fifthcheck(4000, 3, 1, 4, BadFifth::None);
    ok &= v == 0;
    let (_, v, _) = run_fifthcheck(4000, 1, 2, 12, BadFifth::None);
    ok &= v == 0;
    let (_, v, _) = run_fifthcheck(4000, 1, 3, 12, BadFifth::None);
    ok &= v == 0;
    let (_, v, _) = run_fifthcheck(4000, 3, 3, 96, BadFifth::None);
    ok &= v == 0;
    let (_, v, _) = run_fifthcheck(4000, 1, 1, 12, BadFifth::A0);
    println!("  control k=1 bad=a0: expected violations>0, got {} -> {}", v, if v > 0 { "CAUGHT" } else { "MISSED" });
    ok &= v > 0;
    let (_, v, _) = run_fifthcheck(4000, 1, 1, 12, BadFifth::NoG);
    println!("  control k=1 bad=noG: expected violations>0, got {} -> {}", v, if v > 0 { "CAUGHT" } else { "MISSED" });
    ok &= v > 0;
    let (_, v, _) = run_fifthcheck(4000, 1, 3, 12, BadFifth::NoG);
    println!("  control k=3 bad=noG: expected violations>0, got {} -> {}", v, if v > 0 { "CAUGHT" } else { "MISSED" });
    ok &= v > 0;
    let (u, v, _) = run_fifthgain(300, 2, 4, 12, false);
    ok &= u > 0 && v == 0;
    let (u, v, _) = run_fifthgain(60, 3, 4, 96, false);
    ok &= u > 0 && v == 0;
    let (u, v, _) = run_fifthgain(300, 2, 4, 12, true);
    println!("  control fifthgain bad=x3: expected violations>0, got {} (checked {}) -> {}", v, u, if v > 0 { "CAUGHT" } else { "MISSED" });
    ok &= u > 0 && v > 0;
    println!("fifth_controls overall: {}", if ok { "PASS" } else { "FAIL" });
    if ok { 0 } else { 1 }
}

fn run_cov4_slice(
    name: &str,
    second: bool,
    corr: bool,
    tri2: bool,
    wn: i128,
    wd: i128,
    ma5: usize,
    mb5: usize,
    alphas: Vec<(i128, i128)>,
    g_lo: (i128, i128),
    g_hi: (i128, i128),
    shards: usize,
    max_nodes: u64,
    n_threads: usize,
    expect_pass: bool,
) -> bool {
    let ctx = cov4_ctx(second, corr, tri2, wn, wd, ma5, mb5, alphas);
    let root = cov4_root(second, wn, wd, g_lo, g_hi);
    let min_w = box_rat_hi(1, 10_000_000);
    let args: Vec<_> = std::env::args().collect();
    let mut part = root;
    let mut label = name.to_owned();
    let mut seeds = shards;
    if args.len() == 5 {
        assert!(matches!(name, "c27up_g0a_tri2" | "c27up_g0b_tri2"));
        let id: usize = args[3].parse().expect("invalid partition index");
        let count: usize = args[4].parse().expect("invalid partition count");
        assert!(count.is_power_of_two() && id < count);
        let widths = std::array::from_fn(|i| root[i].1 - root[i].0);
        // Exactly log2(count) absolute-weighted splits. A path is the binary
        // expansion of id, most significant bit first, with zero = left.
        // Combining all trees requires count - 1 additional internal nodes.
        for bit in (0..count.trailing_zeros()).rev() {
            let k = pick_split_dim(&part, &widths, &WEIGHTS, min_w, true)
                .expect("partition too deep");
            let (l, h) = part[k];
            let mid = u256::div_floor_i128(l + h, 2);
            assert!(l < mid && mid < h);
            part[k] = if id & (1usize << bit) == 0 { (l, mid) } else { (mid, h) };
        }
        label = format!("{}[part={}/{}]", name, id, count);
        println!("{} box={:?} scale={} parent_nodes_total={}", label, part, u256::BSCALE, count - 1);
        // Start from one root. The dynamic queue shares both children as needed.
        seeds = 1;
    }
    run_parallel(
        &label,
        part,
        WEIGHTS,
        COV4_LABELS,
        true,
        seeds,
        max_nodes,
        min_w,
        n_threads,
        expect_pass,
        |b, st| cov4_test(&ctx, b, st),
    )
}

fn main() {
    init_tables();
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!(
            "usage: {} <fifth_controls|c26up_g0|c26up_g0_f5|c26up_g1_7|c27up_g0a|c27up_g0a_tri2|c27up_g0b|c27up_g0b_tri2|c27up_check|l22_32|l22_cross|cov23_cross|controls|ctl-fail-exit> [threads]",
            args[0]
        );
        std::process::exit(2);
    }
    let cmd = args[1].as_str();
    if args.len() > 3 && !(args.len() == 5
        && matches!(cmd, "c27up_g0a_tri2" | "c27up_g0b_tri2")
        && args[2].parse::<usize>().is_ok_and(|v| v > 0)) {
        eprintln!("Optional partition syntax for tri2 only: threads index count (zero-based, power-of-two count)");
        std::process::exit(2);
    }
    let n_threads = args
        .get(2)
        .and_then(|s| s.parse::<usize>().ok())
        .unwrap_or_else(default_threads);
    println!("rust66_s66p_tail cmd={} threads={}", cmd, n_threads);
    let min_w = box_rat_hi(1, 10_000_000);

    let rc = match cmd {
        "fifth_controls" => cmd_fifth_controls(),
        "ctl-fail-exit" => {
            // Negative control verifying that an unexpected cover failure exits with code 1.
            let ok = run_cov4_slice(
                "ctl_fail_exit_c26up_W0.75",
                false,
                true,
                false,
                75,
                100,
                0,
                0,
                DEFAULT_ALPHAS.to_vec(),
                (-1, 1),
                (-3, 4),
                1,
                50_000,
                n_threads,
                true, // intentionally expect PASS so real FAIL yields rc=1
            );
            if ok { 0 } else { 1 }
        }
        "c26up_g0" => {
            let ok = run_cov4_slice(
                "c26up_g0",
                false,
                true,
                false,
                7926,
                10000,
                0,
                0,
                DEFAULT_ALPHAS.to_vec(),
                (-1, 1),
                (-3, 4),
                2048,
                50_000_000,
                n_threads,
                true,
            );
            if ok { 0 } else { 1 }
        }
        "c26up_g1_7" => {
            let slices: &[(&str, (i128, i128), (i128, i128))] = &[
                ("c26up_g1", (-3, 4), (-1, 2)),
                ("c26up_g2", (-1, 2), (-1, 4)),
                ("c26up_g3", (-1, 4), (0, 1)),
                ("c26up_g4", (0, 1), (1, 4)),
                ("c26up_g5", (1, 4), (1, 2)),
                ("c26up_g6", (1, 2), (3, 4)),
                ("c26up_g7", (3, 4), (1, 1)),
            ];
            let mut ok = true;
            for &(nm, g0, g1) in slices {
                ok &= run_cov4_slice(
                    nm,
                    false,
                    true,
                    false,
                    7926,
                    10000,
                    0,
                    0,
                    DEFAULT_ALPHAS.to_vec(),
                    g0,
                    g1,
                    1,
                    20_000_000,
                    1,
                    true,
                );
            }
            if ok { 0 } else { 1 }
        }
        "c27up_g0a" => {
            let ok = run_cov4_slice(
                "c27up_g0a",
                true,
                true,
                false,
                7926,
                10000,
                0,
                0,
                DEFAULT_ALPHAS.to_vec(),
                (-1, 1),
                (-49, 50),
                2048,
                8_000_000_000,
                n_threads,
                true,
            );
            if ok { 0 } else { 1 }
        }
        "c26up_g0_f5" => {
            let ok = run_cov4_slice(
                "c26up_g0_f5",
                false,
                true,
                false,
                7926,
                10000,
                4,
                96,
                COV4B_ALPHAS_FAST.to_vec(),
                (-1, 1),
                (-3, 4),
                2048,
                8_000_000_000,
                n_threads,
                true,
            );
            if ok { 0 } else { 1 }
        }
        "c27up_g0a_tri2" => {
            let ok = run_cov4_slice(
                "c27up_g0a_tri2",
                true,
                true,
                true,
                7926,
                10000,
                4,
                96,
                COV4B_ALPHAS_FAST.to_vec(),
                (-1, 1),
                (-49, 50),
                2048,
                8_000_000_000,
                n_threads,
                true,
            );
            if ok { 0 } else { 1 }
        }
        "c27up_g0b_tri2" => {
            let ok = run_cov4_slice(
                "c27up_g0b_tri2",
                true,
                true,
                true,
                7926,
                10000,
                4,
                96,
                COV4B_ALPHAS_FAST.to_vec(),
                (-49, 50),
                (-4, 5),
                2048,
                8_000_000_000,
                n_threads,
                true,
            );
            if ok { 0 } else { 1 }
        }
        "c27up_g0b" => {
            let ok = run_cov4_slice(
                "c27up_g0b",
                true,
                true,
                false,
                7926,
                10000,
                4,
                96,
                COV4B_ALPHAS.to_vec(),
                (-49, 50),
                (-4, 5),
                2048,
                8_000_000_000,
                n_threads,
                true,
            );
            if ok { 0 } else { 1 }
        }
        "c27up_check" => {
            let mut ok = true;
            ok &= run_cov4_slice(
                "c27up_g0c",
                true,
                true,
                false,
                7926,
                10000,
                0,
                0,
                DEFAULT_ALPHAS.to_vec(),
                (-4, 5),
                (-3, 4),
                64,
                20_000_000,
                n_threads,
                true,
            );
            ok &= run_cov4_slice(
                "chk_cov4b_c27up_g1",
                true,
                true,
                false,
                7926,
                10000,
                4,
                96,
                COV4B_ALPHAS.to_vec(),
                (-3, 4),
                (-1, 2),
                1,
                20_000_000,
                1,
                true,
            );
            ok &= run_cov4_slice(
                "chk_cov4b_c27up_g3",
                true,
                true,
                false,
                7926,
                10000,
                4,
                96,
                COV4B_ALPHAS.to_vec(),
                (-1, 4),
                (0, 1),
                1,
                20_000_000,
                1,
                true,
            );
            ok &= run_cov4_slice(
                "chk_cov4b_off_c27up_g3",
                true,
                true,
                false,
                7926,
                10000,
                0,
                0,
                DEFAULT_ALPHAS.to_vec(),
                (-1, 4),
                (0, 1),
                1,
                20_000_000,
                1,
                true,
            );
            if ok { 0 } else { 1 }
        }
        "l22_32" => {
            let ctx = cov5_ctx(Cov5Kind::L22_32, true, 0, 1);
            let root = cov5_root(Cov5Kind::L22_32, 0, 1);
            let ok = run_parallel(
                "l22_32",
                root,
                WEIGHTS,
                COV5_LABELS,
                true,
                2048,
                50_000_000,
                min_w,
                n_threads,
                true,
                |b, st| cov5_test(&ctx, b, st),
            );
            if ok { 0 } else { 1 }
        }
        "l22_cross" => {
            let mut ok = true;
            {
                let ctx = cov5_ctx(Cov5Kind::L22_22, true, 0, 1);
                let root = cov5_root(Cov5Kind::L22_22, 0, 1);
                ok &= run_parallel(
                    "l22_22",
                    root,
                    WEIGHTS,
                    COV5_LABELS,
                    true,
                    1,
                    20_000_000,
                    min_w,
                    1,
                    true,
                    |b, st| cov5_test(&ctx, b, st),
                );
            }
            {
                let ctx = cov5_ctx(Cov5Kind::L22_33, true, 0, 1);
                let root = cov5_root(Cov5Kind::L22_33, 0, 1);
                ok &= run_parallel(
                    "l22_33",
                    root,
                    WEIGHTS,
                    COV5_LABELS,
                    true,
                    1,
                    20_000_000,
                    min_w,
                    1,
                    true,
                    |b, st| cov5_test(&ctx, b, st),
                );
            }
            if ok { 0 } else { 1 }
        }
        "cov23_cross" => {
            let mut ok = true;
            for (nm, kind) in &[("e23m2", Cov2Kind::E23m2), ("c22m0", Cov2Kind::C22m0)] {
                let ctx = cov2_ctx(*kind, true);
                let root = cov2_root(*kind);
                ok &= run_parallel(
                    nm,
                    root,
                    WEIGHTS,
                    COV2_LABELS,
                    true,
                    256,
                    20_000_000,
                    min_w,
                    n_threads,
                    true,
                    |b, st| cov2_test(&ctx, b, st),
                );
            }
            {
                let ctx = cov3_ctx(false, true);
                let root = cov3_root(false);
                ok &= run_parallel(
                    "e25m2",
                    root,
                    WEIGHTS,
                    COV3_LABELS,
                    true,
                    256,
                    20_000_000,
                    min_w,
                    n_threads,
                    true,
                    |b, st| cov3_test(&ctx, b, st),
                );
            }
            if ok { 0 } else { 1 }
        }
        "controls" => {
            let mut ok = true;
            // Control 1: c26up_g0 with lowered W = 0.70 (must FAIL)
            ok &= run_cov4_slice(
                "ctl_c26up_g0_W0.70",
                false,
                true,
                false,
                70,
                100,
                0,
                0,
                DEFAULT_ALPHAS.to_vec(),
                (-1, 1),
                (-3, 4),
                1,
                200_000,
                n_threads,
                false,
            );
            // Control 2: c26up_g0 with nocorr (must FAIL)
            ok &= run_cov4_slice(
                "ctl_c26up_g0_nocorr",
                false,
                false,
                false,
                7926,
                10000,
                0,
                0,
                DEFAULT_ALPHAS.to_vec(),
                (-1, 1),
                (-3, 4),
                1,
                200_000,
                n_threads,
                false,
            );
            // Control 3: c27up_g0a with lowered W = 0.70 (must FAIL)
            ok &= run_cov4_slice(
                "ctl_c27up_g0a_W0.70",
                true,
                true,
                false,
                70,
                100,
                0,
                0,
                DEFAULT_ALPHAS.to_vec(),
                (-1, 1),
                (-49, 50),
                1,
                200_000,
                n_threads,
                false,
            );
            // Control 4: c27up_g0b with nocorr (must FAIL)
            ok &= run_cov4_slice(
                "ctl_c27up_g0b_nocorr",
                true,
                false,
                false,
                7926,
                10000,
                4,
                96,
                COV4B_ALPHAS.to_vec(),
                (-49, 50),
                (-4, 5),
                1,
                200_000,
                n_threads,
                false,
            );
            // Control 5: c27up_g0b with W = 0.75 (must FAIL)
            ok &= run_cov4_slice(
                "ctl_c27up_g0b_W0.75",
                true,
                true,
                false,
                75,
                100,
                4,
                96,
                COV4B_ALPHAS.to_vec(),
                (-49, 50),
                (-4, 5),
                1,
                200_000,
                n_threads,
                false,
            );
            // Control 6: l22_32 with nocorr (must FAIL)
            {
                let ctx = cov5_ctx(Cov5Kind::L22_32, false, 0, 1);
                let root = cov5_root(Cov5Kind::L22_32, 0, 1);
                ok &= run_parallel(
                    "ctl_l22_32_nocorr",
                    root,
                    WEIGHTS,
                    COV5_LABELS,
                    true,
                    1,
                    200_000,
                    min_w,
                    n_threads,
                    false,
                    |b, st| cov5_test(&ctx, b, st),
                );
            }
            // Control 7: l22_33 with nocorr (must FAIL)
            {
                let ctx = cov5_ctx(Cov5Kind::L22_33, false, 0, 1);
                let root = cov5_root(Cov5Kind::L22_33, 0, 1);
                ok &= run_parallel(
                    "ctl_l22_33_nocorr",
                    root,
                    WEIGHTS,
                    COV5_LABELS,
                    true,
                    1,
                    200_000,
                    min_w,
                    n_threads,
                    false,
                    |b, st| cov5_test(&ctx, b, st),
                );
            }
            // Control 8: c27up_g0b with fifth-direction bound disabled (must FAIL/hole)
            ok &= run_cov4_slice(
                "ctl_c27up_g0b_nofifth",
                true,
                true,
                false,
                7926,
                10000,
                0,
                0,
                DEFAULT_ALPHAS.to_vec(),
                (-49, 50),
                (-4, 5),
                1,
                200_000,
                n_threads,
                false,
            );
            println!("controls overall: {}", if ok { "PASS" } else { "FAIL" });
            if ok { 0 } else { 1 }
        }
        other => {
            eprintln!("unknown command: {}", other);
            2
        }
    };
    std::process::exit(rc);
}
