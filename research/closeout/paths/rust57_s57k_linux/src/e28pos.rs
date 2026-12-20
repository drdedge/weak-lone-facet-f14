//! Supporting positive chart, spec57/e28pos v1. Use the direct line on
//! every subinterval (rho = 1, a = 0). These budgets need not be tight
//! enough for a separate narrow-chart theorem.
use crate::tpk::{divu, muld, mulu, rat_hi, rat_lo, sqd, S};

const K: [i128; 17] = [
    1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025,
    1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285,
];
const UNIT: i128 = 10_000_000;
const ROW: i128 = 1_000_000_000_000;

#[derive(Clone, Copy)]
struct Record {
    z: i128,
    b: i128,
    k: [i128; 2],
    m: [i128; 2],
    rows: [[i128; 4]; 8],
}

// Integral of the plain line times 12*x^2 is
// (4*k*P - 3*(b + 3*z/5))/c. The numerator majorant is positive
// and affine in k. Thus the chord between rounded-up endpoint budgets
// bounds every interior value without a convexity assumption on b.
fn upper(z: i128, b: i128, k: i128) -> i128 {
    let bl = rat_lo(b, 1000);
    let bh = rat_hi(b + 2, 1000);
    let gl = sqd(S + muld(bl, bl));
    let ph = divu(2 * (S + mulu(bh, bh)), gl + bl);
    let cl = sqd(rat_lo(998 - z, 1000));
    let num = 4 * mulu(rat_hi(k, 1000), ph) - 3 * (bl + rat_lo(3 * z, 5000));
    assert!(num > 0 && cl > 0);
    divu(num, cl)
}

fn generate(z: i128, b: i128, k: [i128; 2]) -> Record {
    let m = k.map(|x| (UNIT * upper(z, b, x) + S - 1) / S);
    let start = k[0] * (ROW / 1000);
    let step = (k[1] - k[0]) * (ROW / 8000);
    let rows = std::array::from_fn(|i| {
        let lo = start + i as i128 * step;
        [lo, lo + step, ROW, 0]
    });
    Record { z, b, k, m, rows }
}

// V, U and W in a common scale, z in thousandths. Equality is invalid.
fn rear_valid(v: i128, u: i128, w: i128, z: i128) -> bool {
    v > 0 && 1000 * v * v > 1000 * u * u + z * w * w
}

fn replay(r: Record, z: i128, b: i128, k: [i128; 2]) -> bool {
    if r.z != z || r.b != b || r.k != k || !(0..=78).contains(&z)
        || z % 2 != 0 || !matches!(b, 570 | 656) || !K.windows(2).any(|p| p == k)
    {
        return false;
    }
    let mut left = k[0] * (ROW / 1000);
    for [lo, hi, rho, a] in r.rows {
        if lo != left || lo >= hi || rho != ROW || a != 0 {
            return false;
        }
        // Check the affine budget at both row endpoints by cross multiplication.
        for x in [lo, hi] {
            let t = x - k[0] * (ROW / 1000);
            let width = (k[1] - k[0]) * (ROW / 1000);
            let budget = (width - t) * r.m[0] + t * r.m[1];
            let bound = (width - t) * upper(z, b, k[0]) + t * upper(z, b, k[1]);
            if budget * S < bound * UNIT {
                return false;
            }
        }
        left = hi;
    }
    left == k[1] * (ROW / 1000)
}

pub fn run() -> bool {
    let mut count = 0;
    for z in (0..80).step_by(2) {
        for b in [570, 656] {
            for pair in K.windows(2) {
                let k = [pair[0], pair[1]];
                let r = generate(z, b, k);
                assert!(replay(r, z, b, k));
                for i in 0..2 {
                    let mut bad = r;
                    bad.m[i] -= 1;
                    assert!(!replay(bad, z, b, k));
                }
                assert!(!replay(r, z, 1226 - b, k));
                let mut gap = r;
                gap.rows[3][0] += 1;
                assert!(!replay(gap, z, b, k));
                println!("z={z} b={b} k={}..{} m={}..{}", k[0], k[1], r.m[0], r.m[1]);
                count += 1;
            }
        }
    }
    let k = [1000, 1001];
    assert!(!replay(generate(82, 570, k), 82, 570, k));
    assert!(!rear_valid(3, 1, 10, 80));
    assert!(rear_valid(3, 1, 10, 78));
    assert_eq!(count, 1280);
    println!("e28pos | PASS | 1280 records, 10240 equal direct rows (rho=1, a=0) | shrink, domain, strict rear, swapped chart and gap controls caught");
    true
}
