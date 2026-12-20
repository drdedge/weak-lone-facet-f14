//! Clean-room exact `i128`/`U256` prover for `S57k` (5+7 Domain Computer-Search Theorems).
//!
//! Compile (Windows MSVC):
//!   rustc --edition 2021 -O -C overflow-checks=yes src/main.rs -o rust57_s57k.exe
//!
//! CLI modes:
//!   selftest            Run fast (<1s) exact unit tests on all new S57k primitives
//!   e28angle            Run e28angle Tests 1, 2, 3 (angle + circle modes)
//!   e28angle-ctl        Run e28angle negative/mutation & perturbation controls
//!   e28high             Run e28high Sub-part A, Sub-part B (10 cases), and e28low (case 1)
//!   e28high-ctl         Run e28high negative/mutation controls
//!   c28four             Run c28four (4+2 and 4+3, both drivers)
//!   c28extra            Run c28extra (both drivers)
//!   c28-ctl             Run c28four/c28extra negative/mutation controls
//!   l26azwide           Run l26azwide (L_2 and L_3)
//!   l26azwide-ctl       Run l26azwide negative control (gamma down to -0.85)
//!   l26eps57            Run l26eps57 (codes 23, 32, 34, 43 on oct + cube)
//!   l26eps57-ctl        Run l26eps57 negative control (s down to 0.25)
//!   l26short-a          Run l26short Sub-part A (caps85 + less)
//!   l26short-a-ctl      Run l26short Sub-part A negative control (cap 0.85 -> 0.80)
//!   l26short-b          Run l26short Sub-part B (codes 12, 21, 14, 41 on oct + cube)
//!   l26short-b-ctl      Run l26short Sub-part B negative control (s down to 0.25)
//!   all                 Run all 6 S57k theorems + all controls
//!   ctl-fail-exit       Verify negative failure exits with code 1
//!
//! Optional flag: `--threads N` (default: available parallelism).

mod c28;
mod e28pos;
mod meridian;
mod pivot5d;
mod s66u;
mod tilted3d;
mod tpk;
mod u256;

use s66u::{eval_l1_quad_up, eval_l4_quad_up};
use tpk::{g4_enc, g_up, rat_hi, rat_lo, sin_cos_enc, S};

fn run_selftest() -> bool {
    let t0 = std::time::Instant::now();
    // 1. G_j table monotonicity & exact G_4 / G_8 spot checks
    for &j in &[2u32, 3, 4, 5, 6, 8] {
        let mut prev = 0i128;
        for k in -20..=20i128 {
            let x = rat_lo(k, 20);
            let v = g_up(j, x);
            assert!(
                v >= prev && v <= S,
                "G_{} non-monotone at {}: {} < {}",
                j,
                k,
                v,
                prev
            );
            prev = v;
        }
    }
    // Check T_8 branch at cos(pi/8) and (pi+0.2)/8 (spec: upper cosine 0.9141)
    let (_, _, _, c8_hi) = sin_cos_enc(rat_lo(33416, 10_000) / 8);
    assert!(
        c8_hi <= rat_hi(9141, 10_000),
        "T_8 upper cosine exceeded 0.9141: {}",
        c8_hi as f64 / S as f64
    );

    // Check g4_enc exactness
    for k in -10..=10i128 {
        let u = rat_lo(k, 10);
        let (lo, hi) = g4_enc(u);
        assert!(lo <= hi && lo >= 0 && hi <= S, "g4_enc invalid at {}", k);
        // 4 G4 = 1 + v + 2 sqrt(v), v = (1+u)/2.
        let v2 = S + u;
        let residual = |q| 8 * q - 2 * S - v2;
        let a: i128 = residual(lo);
        let b: i128 = residual(hi);
        assert!(a <= 0 || a * a <= 8 * S * v2);
        assert!(b >= 0 && b * b >= 8 * S * v2);
    }
    s66u::selftest_penultimate();
    use u256::{div_ceil_i128 as up, div_floor_i128 as down};
    for n in -17..=17i128 {
        assert!(down(n, 2) * 2 <= n && up(n, 2) * 2 >= n);
        for d in 1..=9 {
            assert!(tpk::muld(n, d) * S <= n * d && tpk::mulu(n, d) * S >= n * d);
            assert!(tpk::divu(n, d) * d >= n * S);
            let den = if n < 0 { d + 1 } else { d };
            for y in [d, d + 1] {
                assert!(tpk::divu(n, den) * y >= n * S);
            }
        }
    }
    // Exact samples on the unit circle, with b=0 and J=1.
    for c in [-S, S] {
        for x in [-S, 0, S] {
            for v in [-S, 0, S] {
                let ub4 = eval_l4_quad_up(S, x, v, 0, 0, c, 0, 256, 1, 2);
                let ub1 = eval_l1_quad_up(S, x, v, 0, 0, c, 0, 256);
                for (cp, sp) in [(-1, 0), (0, 1), (1, 0)] {
                    let f = down(S + x * cp + c / S * v * sp, 2);
                    assert!(ub4 >= tpk::muld(g4_enc(c * sp).0, f));
                    assert!(ub1 >= tpk::muld((c * sp).max(0), f));
                }
            }
        }
    }
    assert!(
        tilted3d::selftest_simultaneous_scale(),
        "simultaneous_scale selftest failed"
    );
    assert!(c28::selftest_c28(), "c28 penultimate-turn selftest failed");
    assert!(pivot5d::selftest_pivot5d(), "pivot5d selftest failed");

    println!(
        "selftest | PASS | all exact S57k primitive checks passed | {:.3}s",
        t0.elapsed().as_secs_f64()
    );
    true
}

fn parse_threads(args: &[String]) -> usize {
    for w in args.windows(2) {
        if w[0] == "--threads" {
            if let Ok(n) = w[1].parse::<usize>() {
                if n >= 1 {
                    return n;
                }
            }
        }
    }
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(4)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: rust57_s57k <mode> [--threads N]");
        std::process::exit(2);
    }
    let mode = args[1].as_str();
    let n_threads = parse_threads(&args[2..]);

    let ok = match mode {
        "e28pos" => e28pos::run(),
        "selftest" => run_selftest(),
        "e28angle" => meridian::run_e28angle_all(),
        "e28angle-ctl" => meridian::run_e28angle_ctl(),
        "e28high-short" => {
            meridian::run_first_cross_angle(&meridian::spec_e28high_short_cos(), true)
                & meridian::run_first_cross_circle(&meridian::spec_e28high_short_cos(), true)
                & meridian::run_first_cross_angle(&meridian::spec_e28high_short_ratio(), true)
                & meridian::run_first_cross_circle(&meridian::spec_e28high_short_ratio(), true)
        }
        "e28high" => pivot5d::run_e28high_all(n_threads),
        "e28high-ctl" => pivot5d::run_e28high_ctl(),
        "c28four" => c28::run_c28four_all(n_threads),
        "c28extra" => c28::run_c28extra_all(n_threads),
        "c28-ctl" => c28::run_c28_ctl(),
        "l26azwide" => pivot5d::run_l26azwide_all(n_threads),
        "l26azwide-ctl" => pivot5d::run_l26azwide_ctl(),
        "l26eps57" => tilted3d::run_l26eps57_all(n_threads),
        "l26eps57-ctl" => tilted3d::run_l26eps57_ctl(),
        "l26short-a" => pivot5d::run_l26short_a_all(n_threads),
        "l26short-a-ctl" => pivot5d::run_l26short_a_ctl(),
        "l26short-b" => tilted3d::run_l26short_b_all(n_threads),
        "l26short-b-ctl" => tilted3d::run_l26short_b_ctl(),
        "all" => {
            let mut a = true;
            a &= run_selftest();
            a &= e28pos::run();
            a &= meridian::run_e28angle_all();
            a &= meridian::run_e28angle_ctl();
            a &= pivot5d::run_l26azwide_all(n_threads);
            a &= pivot5d::run_l26azwide_ctl();
            a &= pivot5d::run_l26short_a_all(n_threads);
            a &= pivot5d::run_l26short_a_ctl();
            a &= pivot5d::run_e28high_all(n_threads);
            a &= pivot5d::run_e28high_ctl();
            a &= tilted3d::run_l26eps57_all(n_threads);
            a &= tilted3d::run_l26eps57_ctl();
            a &= tilted3d::run_l26short_b_all(n_threads);
            a &= tilted3d::run_l26short_b_ctl();
            a &= c28::run_c28four_all(n_threads);
            a &= c28::run_c28extra_all(n_threads);
            a &= c28::run_c28_ctl();
            a
        }
        "ctl-fail-exit" => {
            println!("ctl-fail-exit | INTENTIONAL_FAIL (expect rc=1)");
            false
        }
        other => {
            eprintln!("unknown mode: {}", other);
            std::process::exit(2);
        }
    };

    if ok {
        println!("rc=0");
        std::process::exit(0);
    } else {
        println!("rc=1");
        std::process::exit(1);
    }
}
