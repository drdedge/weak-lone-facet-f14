//! Standalone c27up tail certificate. See TAIL13.md for the proof.
use std::cmp::{max, min};
type I = i128;
const S: I = 1_000_000;
const B: I = 800_000;
const W: I = 792_600;
const K: I = 1_299_800;
const N: usize = 22;
const Y: [I; N] = [
    -48, -24, -16, -12, -8, -6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48,
];
type Row = [I; N];
type Point = [I; 5];
const LEFT: Point = [250000, 440000, 687500, 890000, 0];
const RIGHT: Point = [500000, 710000, 875000, S, 100000];
fn floor(a: I, b: I) -> I {
    assert!(b > 0);
    a.div_euclid(b)
}
fn ceil(a: I, b: I) -> I {
    -floor(-a, b)
}
fn md(a: I, b: I) -> I {
    floor(a * b, S)
}
fn mu(a: I, b: I) -> I {
    ceil(a * b, S)
}
fn down(a: I, b: I) -> I {
    floor(a * S, b)
}
fn up(a: I, b: I) -> I {
    ceil(a * S, b)
}
fn root(a: I) -> I {
    assert!(a >= 0);
    (a * S).isqrt()
}
fn sl(d: I) -> I {
    root(S - mu(d, d))
}
fn sh(d: I) -> I {
    root(S - md(d, d)) + 1
}
fn ray(i: usize) -> I {
    Y[i] * 125000
}

// Tabulate outward bounds on cos^k(acos(z)/k) for z in [-1,1].
fn table(k: u32, start: I) -> Vec<i32> {
    let den = S.pow(k - 1);
    let mut t = Vec::new();
    for i in start..=50000 {
        let x = i * 20;
        let (mut a, mut b) = (1, x);
        for _ in 1..k {
            (a, b) = (b, 2 * x * b - S * S * a);
        }
        assert!(b.abs() <= S * den);
        let end = usize::try_from(floor(b + S * den, den)).unwrap();
        t.resize(end + 1, i32::try_from(ceil(x.pow(k), den)).unwrap());
    }
    assert_eq!(t.len(), 2000001);
    t
}
struct Tables([Vec<i32>; 3]);
impl Tables {
    fn new() -> Self {
        assert!(2 * (35356 * 20_i128).pow(2) > S * S && (4 * 40451 * 20 - S).pow(2) > 5 * S * S);
        Self([table(3, 25000), table(4, 35356), table(5, 40451)])
    }
    fn g(&self, k: usize, d: I, len: I) -> I {
        if k == 2 {
            return ceil(len + d, 2);
        }
        let z = min(S, up(d, len));
        assert!(z >= -S);
        mu(len, I::from(self.0[k - 3][usize::try_from(z + S).unwrap()]))
    }
}
struct Arm<'a> {
    tab: &'a Tables,
    order: usize,
    ax: I,
    w: I,
    big_w: I,
    xx: I,
    cy: I,
}
impl<'a> Arm<'a> {
    fn new(tab: &'a Tables, k: usize, d: I, end: I, lo: I, hi: I) -> Self {
        let w = sl(end);
        Self {
            tab,
            order: k,
            ax: d + md(md(lo, B), w),
            w,
            big_w: sh(d),
            xx: S + mu(hi, mu(B, B)),
            cy: up(S, S - hi),
        }
    }
    fn length(&self, y: I) -> I {
        root(self.xx + mu(self.cy, mu(y, y))) + 1
    }
    fn support(&self, l: I, h: I, pre: bool) -> I {
        let y = if self.order == 3 { h } else { -l };
        let dot = mu(y, if y >= 0 { self.big_w } else { self.w }) - self.ax;
        self.tab.g(
            self.order - usize::from(pre),
            dot,
            self.length(max(l.abs(), h.abs())),
        )
    }
}
struct Fan {
    early: Row,
    ap: Row,
    bp: Row,
    at: Row,
    bt: Row,
}
struct Rows {
    base: Row,
    a: Row,
    b: Row,
    h: Row,
}
impl Fan {
    fn new(a: &Arm, b: &Arm) -> Self {
        let row = |c: &Arm, pre| std::array::from_fn(|i| c.support(ray(i), ray(i), pre));
        Self {
            early: std::array::from_fn(|i| mu(587500, a.length(ray(i)) - S)),
            ap: row(a, true),
            bp: row(b, true),
            at: row(a, false),
            bt: row(b, false),
        }
    }
    fn rows(&self, p: I, q: I) -> Rows {
        let base =
            std::array::from_fn(|i| max(self.early[i], max(mu(p, self.ap[i]), mu(q, self.bp[i]))));
        let a = std::array::from_fn(|i| mu(p, self.at[i]));
        let b = std::array::from_fn(|i| mu(q, self.bt[i]));
        let h = std::array::from_fn(|i| max(base[i], max(a[i], b[i])));
        Rows { base, a, b, h }
    }
}
fn tangent(h: &Row) -> (I, Row) {
    let mut n = 0;
    let mut w = [0; N];
    for i in 0..N - 1 {
        let (a, b) = (down(S, h[i]), down(S, h[i + 1]));
        let r = md(ray(i + 1) - ray(i), md(a, b));
        let (aa, ab, bb) = (md(a, a), md(a, b), md(b, b));
        n += md(r, aa + ab + bb);
        w[i] += md(md(r, a), 3 * aa + 2 * ab + bb);
        w[i + 1] += md(md(r, b), aa + 2 * ab + 3 * bb);
    }
    (n, w)
}
// Winners of one affine support function occupy a contiguous interval.
fn credit(arm: &Arm, r: I, own: &Row, other: &Row, base: &Row, w: &Row) -> I {
    let mut items = [(0, 0, 0); N];
    let mut count = 0;
    let mut budget = 0;
    for i in 0..N {
        let c = max(other[i], base[i]);
        if w[i] > 0 && own[i] > c {
            items[count] = (w[i], ray(i), c);
            count += 1;
            budget += md(w[i], own[i] - c);
        }
    }
    let mut extra = 0;
    for i in 0..count {
        let (mut mass, mut moment, mut cost) = (0, 0, 0);
        for &(x, y, c) in &items[i..count] {
            mass += x;
            moment += x * y;
            cost += md(x, c);
            let cap = arm.support(floor(moment, mass), ceil(moment, mass), false);
            extra = max(extra, mu(mass, mu(r, cap)) - cost);
            if extra >= budget {
                return 0;
            }
        }
    }
    budget - extra
}
fn cone_b(v: I, end: I, rho: I) -> I {
    let h = rho - md(S - rho, end) - 1;
    assert!(h > 0 && h < S);
    let x = floor(S + md(v, h) - mu(sh(v), sh(h)), 2);
    if x > 0 {
        root(down(x, S - x))
    } else {
        0
    }
}
fn allowance(d: I, end: I, r: I, big: I, k: I, lo: I, hi: I) -> [I; 2] {
    let w = sl(end);
    let big_w = sh(d);
    let raw = |s: I, x: I| {
        assert!(S > mu(s, end + mu(B, hi)));
        let at = |e| up(4 * up(S, s) - 3 * md(e, x), sl(e));
        mu(max(at(d), at(end)) - 3 * md(md(B, lo), x), mu(x, mu(x, x)))
    };
    let plain = [raw(r, S), raw(big, S)];
    if k == 0 || w < mu(B, big) {
        return plain;
    }
    let z = root(up(hi, S - hi)) + 1;
    let cut = up(mu(k, end) + mu(z, big_w), md(r, k + md(z, B)));
    if cut >= S {
        return plain;
    }
    let improved = |s| {
        let top = |x| {
            let a = md(k, x - up(end, s));
            let b = up(big_w, s) - md(B, x);
            assert!(a >= 0 && b >= 0);
            let at = |t| {
                let rad = max(0, md(a, a) - mu(t, mu(b, b)));
                up(mu(S - t, big_w), s) - root(md(S - t, rad))
            };
            max(0, max(at(lo), at(hi)))
        };
        let (mut sum, mut l, mut y) = (raw(s, cut), cut, top(cut));
        for i in 1..=4 {
            let h = cut + floor(i * (S - cut), 4);
            let z = top(h);
            let (ll, lh, hh) = (mu(l, l), mu(l, h), mu(h, h));
            sum += mu(
                h - l,
                mu(3 * ll + 2 * lh + hh, y) + mu(ll + 2 * lh + 3 * hh, z),
            );
            l = h;
            y = z;
        }
        sum
    };
    let pair = [improved(r), improved(big)];
    if pair[0] + pair[1] < plain[0] + plain[1] {
        pair
    } else {
        plain
    }
}

fn cap(d: I) -> I {
    ceil(mu(2 * S + W, mu(d, W) + mu(sh(d), sh(W))), 3)
}
enum Verdict {
    Empty,
    Gap(I),
}
fn check(tab: &Tables, l: Point, h: Point, k: I) -> Verdict {
    let [u, v, p, rho, lo] = l;
    let [end_a, end_b, p_hi, rho_hi, hi] = h;
    let p_hi = min(p_hi, cap(end_a));
    if p > p_hi {
        return Verdict::Empty;
    }
    let q = floor(md(rho, S + v), 2);
    let q_hi = ceil(mu(rho_hi, S + end_b), 2);
    let ma = allowance(u, end_a, p, p_hi, k, lo, hi);
    let mb = allowance(v, end_b, q, q_hi, cone_b(v, end_b, rho), lo, hi);
    let a = Arm::new(tab, 3, u, end_a, lo, hi);
    let b = Arm::new(tab, 5, v, end_b, lo, hi);
    let fan = Fan::new(&a, &b);
    let top = fan.rows(p_hi, q_hi);
    let (n, w) = tangent(&top.h);
    let mut least = I::MAX;
    for (i, x) in [(1, p_hi), (0, p)] {
        for (j, y) in [(1, q_hi), (0, q)] {
            let r = fan.rows(x, y);
            let mut gap = n - 8 * (ma[i] + mb[j]);
            for (index, &weight) in w.iter().enumerate() {
                assert!(top.h[index] >= r.h[index]);
                gap += md(weight, top.h[index] - r.h[index]);
            }
            if gap <= 0 {
                gap += credit(&b, y, &r.b, &r.a, &r.base, &w)
            }
            if gap <= 0 {
                gap += credit(&a, x, &r.a, &r.b, &r.base, &w)
            }
            if gap <= 0 {
                return Verdict::Gap(gap);
            }
            least = min(least, gap);
        }
    }
    Verdict::Gap(least)
}
struct Stats {
    nodes: u64,
    leaves: u64,
    empty: u64,
    least: I,
}
fn visit(tab: &Tables, l: Point, h: Point, stats: &mut Stats) {
    stats.nodes += 1;
    match check(tab, l, h, K) {
        Verdict::Empty => stats.empty += 1,
        Verdict::Gap(g) if g > 0 => stats.least = min(stats.least, g),
        Verdict::Gap(g) => {
            let weights = [12, 8, 2, 6, 10];
            let (mut best, mut j) = (0, 0);
            for i in 0..5 {
                let z = (h[i] - l[i]) * weights[i];
                if z > best {
                    best = z;
                    j = i;
                }
            }
            let mid = floor(l[j] + h[j], 2);
            if !(l[j] < mid && mid < h[j]) {
                eprintln!("UNRESOLVED {l:?} {h:?} gap={g}");
                std::process::exit(1)
            }
            let (mut left, mut right) = (h, l);
            left[j] = mid;
            right[j] = mid;
            visit(tab, l, left, stats);
            visit(tab, right, h, stats);
            return;
        }
    }
    stats.leaves += 1;
}
fn prove(tab: &Tables, l: Point, h: Point) -> Stats {
    let mut s = Stats {
        nodes: 0,
        leaves: 0,
        empty: 0,
        least: I::MAX,
    };
    visit(tab, l, h, &mut s);
    assert_eq!(s.nodes + 1, 2 * s.leaves);
    assert!(s.leaves > s.empty && s.least > 0);
    println!(
        "PASS nodes={} leaves={} empty={} min_gap={}",
        s.nodes, s.leaves, s.empty, s.least
    );
    s
}
const IDS: [(&str, u32); 13] = [
    ("a", 3528),
    ("a", 3530),
    ("a", 3534),
    ("a", 3535),
    ("b", 3419),
    ("b", 3528),
    ("b", 3530),
    ("b", 3532),
    ("b", 3534),
    ("b", 3535),
    ("b", 3560),
    ("b", 3564),
    ("b", 3565),
];
// GCP coordinates in units 2^-48, in order u,p,v,rho,gamma.
fn parent(mode: &str, id: u32) -> (Point, Point) {
    let m = 1_i128 << 48;
    let gamma = match mode {
        "a" => (-m, ceil(-49 * m, 50)),
        "b" => (floor(-49 * m, 50), ceil(-4 * m, 5)),
        _ => unreachable!(),
    };
    let mut b = [
        (-m, m),
        (0, m),
        (floor(m, 10), ceil(7926 * m, 10000)),
        (floor(4 * m, 5), m),
        gamma,
    ];
    for bit in (0..12).rev() {
        let (mut best, mut j) = (0, 0);
        for i in 0..5 {
            let width = b[i].1 - b[i].0;
            assert!(width > ceil(m, 10000000));
            let score = [3, 4, 3, 4, 1][i] * width;
            if score > best {
                best = score;
                j = i
            }
        }
        let (a, c) = b[j];
        let mid = floor(a + c, 2);
        assert!(a < mid && mid < c);
        b[j] = if id & (1 << bit) == 0 {
            (a, mid)
        } else {
            (mid, c)
        };
    }
    // Intersect the padded root with the mathematical gamma domain [-1,-4/5].
    // Clip after outward conversion. No physical endpoints are lost.
    let mut l = [0; 5];
    let mut h = [0; 5];
    for (i, j) in [0, 2, 1, 3].into_iter().enumerate() {
        l[i] = floor(b[j].0 * S, m);
        h[i] = ceil(b[j].1 * S, m);
    }
    l[4] = max(0, floor((m + b[4].0) * S, 2 * m));
    h[4] = min(100000, ceil((m + b[4].1) * S, 2 * m));
    for i in 0..5 {
        assert!(LEFT[i] <= l[i] && l[i] < h[i] && h[i] <= RIGHT[i]);
    }
    (l, h)
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    assert!(
        args.is_empty() || args == ["--control"] || args == ["--parents"],
        "usage: tail13 [--parents | --control]"
    );
    assert_eq!((floor(-3, 2), ceil(-3, 2)), (-2, -1));
    assert!(143 * LEFT[2] > 50 * (S + RIGHT[0]));
    assert!(RIGHT[1] < W && LEFT[3] >= 800000 && RIGHT[3] == S);
    assert!(40 * (2 * S + W) < 47 * 3 * W && 40 * (S + W) < 47 * 2 * W);
    assert!(W * W * S * S > K * K * (S * S - W * W));
    assert!((2 * S + 2 * W) * RIGHT[0] * sh(W) < (2 * S * W + 2 * W * W - S * S) * sl(RIGHT[0]));
    let tab = Tables::new();
    if args == ["--control"] {
        let x = [350000, 600000, 770000, 990000, 10000];
        let Verdict::Gap(g) = check(&tab, x, x, K) else {
            panic!("empty control")
        };
        assert!(g > 0);
        let Verdict::Gap(bad) = check(&tab, x, x, 0) else {
            panic!("empty mutation")
        };
        assert!(bad <= 0);
        eprintln!("UNRESOLVED no_A_cut {x:?} baseline={g} gap={bad}");
        std::process::exit(1)
    }
    let mut seen = std::collections::BTreeSet::new();
    for (mode, id) in IDS {
        assert!(id < 4096 && seen.insert((mode, id)));
        let (l, h) = parent(mode, id);
        println!("{mode}-{id} {l:?} {h:?}");
        if args == ["--parents"] {
            prove(&tab, l, h);
        }
    }
    assert_eq!(seen.len(), 13);
    if args.is_empty() {
        println!("union {LEFT:?} {RIGHT:?}");
        let s = prove(&tab, LEFT, RIGHT);
        assert_eq!(
            (s.nodes, s.leaves, s.empty, s.least),
            (13113, 6557, 458, 56)
        );
    }
}
