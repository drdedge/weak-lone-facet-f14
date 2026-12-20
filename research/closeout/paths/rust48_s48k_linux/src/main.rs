//! Clean-room exact `i128`/`U256` verifier driver for `S48k` (4+8 domain exclusions).
//!
//! CLI modes:
//!   - `unit`          : fast (<1s) exact unit tests for `G_m`, `B(z)`, `sin_cos_enc`,
//!                       secant lemma, `H_i` meridian fallback guard, strict Decision 6 checks
//!   - `controls`      : negative & mutation controls per exclusion group
//!   - `ctl-fail-exit` : mutated box control returning exit code `1`
//!   - `z41prefix`     : short radius `<= 0.78`, long radius `<= 0.616`, `u_2^S <= 0`
//!   - `z41short`      : `u_3^S >= 0.8` unconditional
//!   - `z41meridian`   : `z41C/D` dual meridian (`d2, r2, r3, r4` x `S2, S3`)
//!   - `z41long`       : `z41G/H` (`L5, L6`)
//!   - `z41wide`       : `z41I/J` (`L2, L3, L4` x `S2, S3`, `gamma in [-0.5, 1]`)
//!   - `z41L`          : `z41L` (`L4`, `gamma in [-0.84, -0.5]`)
//!   - `h42radius`     : `h42radius` (`L3, L4, L5, L6`, `d_prev = 2/3` or `0.8`)
//!   - `z41lower`      : `z41lower` (`L3`, `gamma in [-1, -0.5]`)
//!   - `z41MN`         : `z41MN` (`L4`, `gamma in [-0.5, 1]`)
//!   - `z41ko`         : 12 ordered K/O pairs with two-scaling + `AzArc` + meridian fallback
//!   - `z41extension`  : 8 pass segments tiling `s in [0.316, 0.5]` (orders `14` & `41`)
//!   - `h42chord`      : `h42M` / `h42N` sheared section (4 `z`-bands)
//!   - `h42bridge`     : `h42Q` / `h42R` sheared section (4 `z`-bands, Q & R budgets)
//!   - `all`           : run every `S48k` exclusion group sequentially
//!
//! Compile:
//!   `rustc --edition 2021 -O -C overflow-checks=yes src/main.rs -o rust48_s48k.exe`
//! Zero floating point is used in any deciding comparison.

#![allow(dead_code)]

mod gm;
mod h42;
mod tpk;
mod u256;
mod z41;

use gm::{b_z_up, box_rat_hi, box_rat_lo, c_theta_enc, c_up, g3_enc, g4_enc, g_enc_exact, rat_hi, rat_lo, sin_cos_enc, S};
use h42::{
    bridge_config, chord_config, chord_config_mode, cover_sheared_arm, short2_pred_row_ok,
    verify_prefix_ball_corners, weighted_secant_lower,
};
use std::process;
use std::time::Instant;
use u256::isqrt_u128;
use z41::{
    ko_extension_specs, ko_r_knots, ko_std_specs, meridian_specs_group, recover_a_interval_guarded,
    run_ko_spec, run_ko_spec_par, run_meridian_spec, run_meridian_spec_par, run_prefix_case, run_z41guard, CaseReport,
    KoArm, MeridianSpec, PrefixCase,
};

fn print_report(r: &CaseReport, sec: f64) {
    println!(
        "{{\"case\":\"{}\",\"ok\":{},\"nodes\":{},\"leaves\":{},\"infeas\":{},\"sec_leaves\":{},\"vol_leaves\":{},\"tree_id\":{},\"min_margin\":{},\"detail\":\"{}\",\"sec\":{:.3}}}",
        r.name,
        r.ok,
        r.nodes,
        r.leaves,
        r.leaves_infeas,
        r.leaves_sec,
        r.leaves_vol,
        r.ok && (r.nodes + 1 == 2 * r.leaves),
        r.min_margin.map(|m| m.to_string()).unwrap_or_else(|| "null".to_string()),
        r.detail,
        sec,
    );
}

fn run_unit_tests() -> bool {
    let t0 = Instant::now();
    let mut ok = true;
    let mut check = |name: &str, cond: bool| {
        println!("UNIT {} {}", if cond { "PASS" } else { "FAIL" }, name);
        if !cond {
            ok = false;
        }
    };

    // 1. Exact integer sqrt check
    let r = isqrt_u128(1_000_000_000_000_000_007);
    check("isqrt_u128", r * r <= 1_000_000_000_000_000_007 && (r + 1) * (r + 1) > 1_000_000_000_000_000_007);

    // 2. sin_cos_enc exact checks at 0 and pi/3
    let (s0, c0) = sin_cos_enc(0, 0);
    check("sin_cos(0)", s0.0 <= 0 && 0 <= s0.1 && c0.0 <= S && S <= c0.1);
    let (pi_lo, pi_hi) = gm::pi_enc();
    let (_, c_pi3) = sin_cos_enc(pi_lo / 3, pi_hi / 3);
    check("cos(pi/3) encloses 1/2", c_pi3.0 <= S / 2 && S / 2 <= c_pi3.1);

    // 3. Higher-order G_m outward monotonicity & known exact values
    let (g3_l, g3_h) = g3_enc(0); // cos^3(pi/6) = 3*sqrt(3)/8 ≈ 0.64951905
    check("g3(0) encloses 0.649519", g3_l <= rat_hi(64952, 100_000) && g3_h >= rat_lo(64951, 100_000));
    let (g4_l, g4_h) = g4_enc(0); // ((1+1/sqrt(2))/2)^2 ≈ 0.72855339
    check("g4(0) encloses 0.728553", g4_l <= rat_hi(72856, 100_000) && g4_h >= rat_lo(72855, 100_000));
    let (g5_l, g5_h) = g_enc_exact(5, 0); // cos^5(pi/10) ≈ 0.778093
    check("g5(0) encloses 0.778093", g5_l <= rat_hi(77810, 100_000) && g5_h >= rat_lo(77809, 100_000));
    let (g6_l, g6_h) = g_enc_exact(6, 0); // cos^6(pi/12) ≈ 0.812199
    check("g6(0) encloses 0.812199", g6_l <= rat_hi(81220, 100_000) && g6_h >= rat_lo(81219, 100_000));
    let (g7_l, g7_h) = g_enc_exact(7, 0); // cos^7(pi/14) ≈ 0.837158
    check("g7(0) encloses 0.837158", g7_l <= rat_hi(83716, 100_000) && g7_h >= rat_lo(83715, 100_000));
    let (g9_l, g9_h) = g_enc_exact(9, 0); // cos^9(pi/18) ≈ 0.871291
    check("g9(0) encloses 0.871291", g9_l <= rat_hi(87130, 100_000) && g9_h >= rat_lo(87128, 100_000));
    check("c_up(9, 0) >= g9_l", c_up(9, 0) >= g9_l);
    check("c_up(7, -1) encloses cos^7(pi/7)", c_up(7, -S) >= rat_lo(4810, 10_000) && c_up(7, -S) <= rat_hi(4830, 10_000));
    check("c_theta_enc(3, 0, 0) = 1", c_theta_enc(3, 0, 0).1 == S);

    // 4. B(z) piecewise bound >= G_6(z) at both branches
    check("b_z_up(-0.95) >= c_up(6, -0.95)", b_z_up(rat_lo(-95, 100)) >= c_up(6, rat_lo(-95, 100)));
    check("b_z_up(-0.50) >= c_up(6, -0.50)", b_z_up(rat_lo(-50, 100)) >= c_up(6, rat_lo(-50, 100)));

    // 5. Weighted secant lemma adversarial test: dropping a binding line raises the estimate (unsound!)
    let t = [0i128, S, 2 * S];
    let w = [S, S, 4 * S];
    let p = [10 * S, 10 * S, 10 * S];
    let h_line = [10 * S, 5 * S, 10 * S]; // j=0 gives 1*10+1*5+4*0=15; j=1 gives 1*0+1*5+4*10=45
    let sound_val = weighted_secant_lower(&t, &w, &p, &h_line, None);
    let dropped_val = weighted_secant_lower(&t, &w, &p, &h_line, Some(0));
    check("secant_lemma_sound == 15*S", sound_val == 15 * S);
    check("secant_lemma_drop_j0 caught (45*S > 15*S)", dropped_val == 45 * S && dropped_val > sound_val);

    // 6. Meridian fallback H_i guard panics when pred-loss flag is set
    let guard_ok = std::panic::catch_unwind(|| {
        let _ = recover_a_interval_guarded(&KoArm::l3(), rat_lo(0, 1), rat_hi(5, 10), rat_lo(14, 10), rat_hi(20, 10), true);
    })
    .is_err();
    check("meridian_fallback_guard_panics_on_pred_loss", guard_ok);

    // 7. short2_pred_row_ok sanity (passes at h=4.5, rejects insufficient h=3.0)
    let s2_ok = short2_pred_row_ok(
        rat_lo(90, 100), rat_hi(50, 100), rat_lo(1, 2), rat_lo(9, 2),
        rat_lo(40, 100), rat_hi(45, 100), rat_lo(89, 100), rat_hi(92, 100),
        rat_lo(40, 100), rat_lo(80, 100), S, rat_hi(4, 100),
    );
    let s2_neg = !short2_pred_row_ok(
        rat_lo(90, 100), rat_hi(50, 100), rat_lo(1, 2), rat_lo(3, 1),
        rat_lo(40, 100), rat_hi(45, 100), rat_lo(89, 100), rat_hi(92, 100),
        rat_lo(40, 100), rat_lo(80, 100), S, rat_hi(4, 100),
    );
    check("short2_pred_row_ok_feasible_and_rejects_low_h", s2_ok && s2_neg);

    // 8. Official spec48/ z41guard, R-knots, and h42 prefix-ball corner checks
    let (g_ok, g_msg) = run_z41guard();
    println!("UNIT guard detail: {}", g_msg);
    check("z41guard_all_checks", g_ok);
    let rk = ko_r_knots(74);
    check("ko_r_knots_tail_exact", rk.ends_with(&[1780, 1850, 1950, 2070, 2210, 2350]));
    check("h42_chord_prefix_ball_corners", verify_prefix_ball_corners(&chord_config()));
    check("h42_bridge_prefix_ball_corners", verify_prefix_ball_corners(&bridge_config(false)));

    // 9. Exact tangent upper-bound verification for m = 3, 4, 5 across l in [-1, 1]
    //    Checks G_m(l) <= d_hi * (l + a_hi) strictly (with g_enc_exact(m, l).0 <= bound)!
    for &(m, t_list) in &[
        (3u32, &[72i128, 85, 95][..]),
        (4u32, &[80i128, 89, 96][..]),
        (5u32, &[86i128, 92, 97][..]),
    ] {
        let mut tang_ok = true;
        for &tn in t_list {
            let (a_hi, d_lo, d_hi) = gm::g_tangent_params(m, tn, 100);
            if d_lo <= 0 || d_hi < d_lo {
                tang_ok = false;
            }
            for li in -50..=50i128 {
                let l = rat_lo(li, 50);
                let g_hi = gm::g_enc_exact(m, l).1;
                let rhs = gm::mulu(d_hi, (l + a_hi).max(0));
                if rhs < g_hi {
                    tang_ok = false;
                }
            }
            // Verify m = 3 intercept is 2*t (NOT d*2*t)
            if m == 3 {
                let two_t = rat_lo(2 * tn, 100);
                if a_hi < two_t || a_hi > two_t + 10 {
                    tang_ok = false;
                }
            }
        }
        check(&format!("g_tangent_m{}_sound_all_l", m), tang_ok);
    }

    // 10. Check KoArm exact w_pred spec values (5/6, 0.89, 0.9) and mode 41/14 ordering
    check("ko_arm_w_pred_exact", {
        let l3w = KoArm::l3().d_prev_w.unwrap().1;
        let l4w = KoArm::l4().d_prev_w.unwrap().1;
        let s3w = KoArm::s3().d_prev_w.unwrap().1;
        l3w == rat_hi(5, 6) && l4w == rat_hi(89, 100) && s3w == rat_hi(9, 10)
    });
    check("ko_ext_mode_labels_match_arms", {
        let exts = ko_extension_specs();
        exts.iter().all(|sp| {
            if sp.name.contains("_41_") {
                sp.arm_p.label == "L3ext" && sp.arm_m.label == "S2"
            } else {
                sp.arm_p.label == "S2" && sp.arm_m.label == "L3ext"
            }
        })
    });

    println!("UNIT SUMMARY ok={} elapsed={:.3}s", ok, t0.elapsed().as_secs_f64());
    ok
}

fn run_controls() -> bool {
    let mut all_ok = true;
    let mut expect_fail = |label: &str, passed: bool| {
        let good = !passed;
        println!("CTL {} (expected FAIL, got {})", label, if passed { "PASS [BAD!]" } else { "FAIL [OK]" });
        if !good {
            all_ok = false;
        }
    };

    // 1. z41prefix negative control: raise short cap 0.78 -> 0.80 with tight budget (should fail)
    let r1 = run_prefix_case("ctl_prefix_080", PrefixCase::ShortRadius { cap_num: 80, cap_den: 100 }, 8, 2, true, false, 200, box_rat_lo(1, 1000));
    expect_fail("z41prefix_short_080", r1.ok);

    // 2. z41short rounding flip control (must be flagged as mutated test; check non-empty drop)
    let r2 = run_prefix_case("ctl_short_drop_phi", PrefixCase::ShortU3Ge08, 8, 2, false, false, 200, box_rat_lo(1, 1000));
    println!("CTL info z41short_drop_phi ok={} nodes={}", r2.ok, r2.nodes);

    // 3. z41meridian widened d_2^L past 0.10 -> [0.10, 0.15] (expect FAIL under tight node budget)
    let widened = MeridianSpec {
        name: "ctl_d2_wide",
        da: 2, db: 2,
        ua: (box_rat_lo(100, 1000), box_rat_hi(150, 1000)),
        aa: (box_rat_lo(780, 1000), box_rat_hi(1000, 1000)),
        a_is_direct_r: false,
        ub: (box_rat_lo(0, 1000), box_rat_hi(800, 1000)),
        ab: (box_rat_lo(780, 1000), box_rat_hi(1000, 1000)),
        gam: (box_rat_lo(-1000, 1000), box_rat_hi(1000, 1000)),
        ball_factor: S,
        d_prev_a: None, d_prev_b: None,
        use_octahedron: false, use_volume: false, strict_vol: true,
    };
    let r3 = run_meridian_spec(&widened, 150, box_rat_lo(1, 1000));
    expect_fail("z41meridian_d2_010_015", r3.ok);

    // 4. h42radius negative control: L_3 with u_2^L = 0.60 < 2/3 & shrunken ball factor 1.0
    let bad_h42 = MeridianSpec {
        name: "ctl_h42rad_bad_u2",
        da: 3, db: 2,
        ua: (box_rat_lo(-1000, 1000), box_rat_hi(600, 1000)),
        aa: (box_rat_lo(616, 1000), box_rat_hi(800, 1000)),
        a_is_direct_r: false,
        ub: (box_rat_lo(0, 1000), box_rat_hi(800, 1000)),
        ab: (box_rat_lo(780, 1000), box_rat_hi(1000, 1000)),
        gam: (box_rat_lo(-1000, 1000), box_rat_hi(1000, 1000)),
        ball_factor: S,
        d_prev_a: None, d_prev_b: None,
        use_octahedron: false, use_volume: false, strict_vol: true,
    };
    let r4 = run_meridian_spec(&bad_h42, 150, box_rat_lo(1, 1000));
    expect_fail("h42radius_u2_060", r4.ok);

    // 5. K/O invalid azimuth s in [0.20, 0.25] (expect FAIL)
    let mut bad_ko = ko_std_specs()[0];
    bad_ko.name = "ctl_ko_L2S2_s020_025";
    bad_ko.s0 = rat_lo(200, 1000);
    bad_ko.s1 = rat_hi(250, 1000);
    let r5 = run_ko_spec(&bad_ko, 100, 100);
    expect_fail("z41ko_L2S2_s020_025", r5.ok);

    // 6. h42chord mutated budget +0.5 on tight L arm (expect FAIL under small node cap)
    let mut bad_chord = chord_config();
    bad_chord.t_budgets[0] = rat_lo(5000, 100); // impossible T = 50.00
    let r6 = cover_sheared_arm(&bad_chord, 0, false, bad_chord.t_budgets[0], 100);
    expect_fail("h42chord_budget_50", r6.ok);

    println!("CONTROLS SUMMARY all_ok={}", all_ok);
    all_ok
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("unit");
    let n_threads: usize = args
        .iter()
        .position(|a| a == "--threads")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| v.parse().ok())
        .unwrap_or(1);
    let use_cube = args.iter().any(|a| a == "--cube");
    let sched_depth: usize = args
        .iter()
        .position(|a| a == "--depth")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);

    let case_filter: Option<&str> = args
        .iter()
        .position(|a| a == "--case")
        .and_then(|i| args.get(i + 1))
        .map(|s| s.as_str());

    let run_meridian_group = |grp: &str, max_nodes: u64| -> bool {
        let mut ok = true;
        for spec in meridian_specs_group(grp) {
            if let Some(cf) = case_filter {
                if spec.name != cf {
                    continue;
                }
            }
            let t0 = Instant::now();
            let r = run_meridian_spec_par(&spec, max_nodes, box_rat_lo(1, 10_000), n_threads);
            print_report(&r, t0.elapsed().as_secs_f64());
            ok &= r.ok;
        }
        ok
    };

    let ok = match mode {
        "unit" => run_unit_tests(),
        "controls" => run_controls(),
        "ctl-fail-exit" => {
            let mut bad_ko = ko_std_specs()[0];
            bad_ko.name = "ctl_fail_exit";
            bad_ko.s0 = rat_lo(200, 1000);
            bad_ko.s1 = rat_hi(250, 1000);
            let r = run_ko_spec(&bad_ko, 100, 64);
            print_report(&r, 0.0);
            if !r.ok {
                println!("ctl-fail-exit: mutated box correctly FAILED -> exiting with code 1");
                process::exit(1);
            }
            false
        }
        "z41prefix" => {
            let mut all = true;
            for pi in 2u32..=6u32 {
                let t0 = Instant::now();
                let nm = format!("z41pre_short_r_i{}", pi);
                let mut r = run_prefix_case(
                    "z41pre_short_r",
                    PrefixCase::ShortRadius { cap_num: 78, cap_den: 100 },
                    8,
                    pi,
                    true,
                    false,
                    200_000,
                    box_rat_lo(1, 10_000),
                );
                r.detail = format!("{} case={}", r.detail, nm);
                print_report(&r, t0.elapsed().as_secs_f64());
                all &= r.ok;
            }
            for pi in 2u32..=6u32 {
                let t0 = Instant::now();
                let nm = format!("z41pre_short_neg_u2_i{}", pi);
                let mut r = run_prefix_case(
                    "z41pre_short_neg_u2",
                    PrefixCase::ShortNegU2,
                    8,
                    pi,
                    true,
                    false,
                    200_000,
                    box_rat_lo(1, 10_000),
                );
                r.detail = format!("{} case={}", r.detail, nm);
                print_report(&r, t0.elapsed().as_secs_f64());
                all &= r.ok;
            }
            let t0 = Instant::now();
            let r = run_prefix_case(
                "z41pre_long_r",
                PrefixCase::LongRadius { cap_num: 616, cap_den: 1000 },
                4,
                2,
                true,
                false,
                200_000,
                box_rat_lo(1, 10_000),
            );
            print_report(&r, t0.elapsed().as_secs_f64());
            all &= r.ok;
            all
        }
        "z41short" => {
            let mut all = true;
            for pi in 2u32..=6u32 {
                let t0 = Instant::now();
                let nm = format!("z41short_u3_08_i{}", pi);
                let mut r = run_prefix_case(
                    "z41short_u3_08",
                    PrefixCase::ShortU3Ge08,
                    8,
                    pi,
                    true,
                    false,
                    200_000,
                    box_rat_lo(1, 10_000),
                );
                r.detail = format!("{} case={}", r.detail, nm);
                print_report(&r, t0.elapsed().as_secs_f64());
                all &= r.ok;
            }
            all
        }
        "z41meridian" => run_meridian_group("z41meridian", 5_000_000),
        "z41long" => run_meridian_group("z41long", 500_000),
        "z41wide" => run_meridian_group("z41wide", 1_500_000),
        "z41L" => run_meridian_group("z41L", 5_000_000),
        "h42radius" => run_meridian_group("h42radius", 5_000_000),
        "z41lower" => run_meridian_group("z41lower", 500_000),
        "z41MN" => run_meridian_group("z41MN", 250_000),
        "z41guard" => {
            let (g_ok, g_msg) = run_z41guard();
            println!("{{\"case\":\"z41guard\",\"ok\":{},\"detail\":\"{}\"}}", g_ok, g_msg);
            g_ok
        }
        "z41ko" => {
            let mut all = true;
            for spec in ko_std_specs() {
                let t0 = Instant::now();
                let r = run_ko_spec_par(&spec, 100, 1_000_000, n_threads, use_cube, sched_depth);
                print_report(&r, t0.elapsed().as_secs_f64());
                all &= r.ok;
            }
            all
        }
        "z41extension" => {
            let mut all = true;
            for spec in ko_extension_specs() {
                let t0 = Instant::now();
                let r = run_ko_spec_par(&spec, 100, 500_000, n_threads, use_cube, sched_depth);
                print_report(&r, t0.elapsed().as_secs_f64());
                all &= r.ok;
            }
            all
        }
        "h42chord" => {
            let mut all = true;
            for is_n in [false, true] {
                let cfg = chord_config_mode(is_n);
                for band in 0..4 {
                    let t = cfg.t_budgets[band];
                    let rs = cover_sheared_arm(&cfg, band, false, t, cfg.max_nodes);
                    let rl = cover_sheared_arm(&cfg, band, true, -t, cfg.max_nodes);
                    println!("{{\"case\":\"{}_b{}_S\",\"ok\":{},\"nodes\":{},\"leaves\":{},\"min_margin\":{}}}", cfg.name, band, rs.ok, rs.nodes, rs.leaves, rs.min_margin);
                    println!("{{\"case\":\"{}_b{}_L\",\"ok\":{},\"nodes\":{},\"leaves\":{},\"min_margin\":{}}}", cfg.name, band, rl.ok, rl.nodes, rl.leaves, rl.min_margin);
                    all &= rs.ok && rl.ok;
                }
            }
            all
        }
        "h42bridge" => {
            let mut all = true;
            for use_r in [false, true] {
                let cfg = bridge_config(use_r);
                for band in 0..4 {
                    let t = cfg.t_budgets[band];
                    let rs = cover_sheared_arm(&cfg, band, false, t, cfg.max_nodes);
                    let rl = cover_sheared_arm(&cfg, band, true, -t, cfg.max_nodes);
                    println!("{{\"case\":\"{}_b{}_S\",\"ok\":{},\"nodes\":{},\"leaves\":{},\"min_margin\":{}}}", cfg.name, band, rs.ok, rs.nodes, rs.leaves, rs.min_margin);
                    println!("{{\"case\":\"{}_b{}_L\",\"ok\":{},\"nodes\":{},\"leaves\":{},\"min_margin\":{}}}", cfg.name, band, rl.ok, rl.nodes, rl.leaves, rl.min_margin);
                    all &= rs.ok && rl.ok;
                }
            }
            all
        }
        _ => {
            eprintln!("unknown mode '{}'", mode);
            process::exit(2);
        }
    };
    if !ok {
        process::exit(1);
    }
}
