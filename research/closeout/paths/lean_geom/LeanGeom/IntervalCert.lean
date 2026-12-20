import LeanGeom.Sec6Algebra

/-!
# Lightweight Kernel-Checked Rational Interval Certificates (`LeanGeom.IntervalCert`)

Clean-room kernel-checked `ℝ` interval helper inspired by the `Q := (num, denPred)` pattern
where the denominator `den := denPred + 1` is strictly positive by type (eliminating `d ≠ 0`
proof obligations in kernel evaluation).

Contents:
* `Q`: exact rationals `num / (denPred + 1)` with `add`, `sub`, `mul`, `div`, `pow`, `ble`, `blt`,
  `beq`, and soundness theorems into `ℝ`.
* `Iv`: closed rational intervals `[lo, hi]` with `Mem (x : Iv) (r : ℝ)` and proved operations
  `neg`, `add`, `sub`, `mul` (all sign combinations), `pow`, `sqrt_mem`, `sqrt_mem_of_iv`, and
  `mono`.
* Kernel-checked (`decide +kernel`) geometric constant lemmas and `secG` / `secG3` / `Lemma W`
  rational enclosure bounds using only Lean's standard axioms.
-/

namespace LeanGeom

open Set

/-! ## Exact rationals `Q` with type-enforced positive denominator -/

/-- Exact rational `num / (denPred + 1)` whose denominator is nonzero by type. -/
structure Q where
  num : Int
  denPred : Nat
  deriving DecidableEq, Repr

namespace Q

/-- Positive natural denominator `denPred + 1`. -/
def den (q : Q) : Nat := q.denPred + 1

/-- Positive integer denominator. -/
def denInt (q : Q) : Int := (q.den : Int)

theorem den_pos (q : Q) : 0 < q.den := Nat.succ_pos q.denPred

theorem denInt_pos (q : Q) : (0 : Int) < q.denInt := Int.natCast_pos.mpr q.den_pos

/-- Canonical embedding into `ℝ`. -/
noncomputable def toReal (q : Q) : ℝ := (q.num : ℝ) / (q.den : ℝ)

theorem den_real_pos (q : Q) : (0 : ℝ) < (q.den : ℝ) := Nat.cast_pos.mpr q.den_pos

theorem den_real_ne_zero (q : Q) : (q.den : ℝ) ≠ 0 := (den_real_pos q).ne'

/-- Integer as a `Q`. -/
def ofInt (n : Int) : Q := ⟨n, 0⟩

/-- Construct `n / (d.max 1)` with automatic nonzero denominator clamping. -/
def ofFrac (n : Int) (d : Nat) : Q := ⟨n, d.max 1 - 1⟩

theorem ofFrac_den {n : Int} {d : Nat} (hd : 0 < d) : (ofFrac n d).den = d := by
  simp only [ofFrac, den]
  have hmax : d.max 1 = d := Nat.max_eq_left hd
  rw [hmax]
  omega

@[simp] theorem toReal_ofInt (n : Int) : (ofInt n).toReal = (n : ℝ) := by
  simp [ofInt, toReal, den]

theorem toReal_ofFrac {n : Int} {d : Nat} (hd : 0 < d) :
    (ofFrac n d).toReal = (n : ℝ) / (d : ℝ) := by
  change ((ofFrac n d).num : ℝ) / ((ofFrac n d).den : ℝ) = (n : ℝ) / (d : ℝ)
  rw [ofFrac_den hd]
  rfl

def neg (a : Q) : Q := ⟨-a.num, a.denPred⟩

def add (a b : Q) : Q :=
  ⟨a.num * b.denInt + b.num * a.denInt, a.den * b.den - 1⟩

def sub (a b : Q) : Q :=
  ⟨a.num * b.denInt - b.num * a.denInt, a.den * b.den - 1⟩

def mul (a b : Q) : Q :=
  ⟨a.num * b.num, a.den * b.den - 1⟩

def pow (a : Q) (k : Nat) : Q :=
  ⟨a.num ^ k, a.den ^ k - 1⟩

def div (a b : Q) : Q :=
  if b.num = 0 then ofInt 0
  else if 0 < b.num then ⟨a.num * b.denInt, a.den * b.num.natAbs - 1⟩
  else ⟨-a.num * b.denInt, a.den * b.num.natAbs - 1⟩

private theorem den_mul_sub_add (a b : Q) : (a.den * b.den - 1) + 1 = a.den * b.den := by
  have hmul : 0 < a.den * b.den := Nat.mul_pos a.den_pos b.den_pos
  omega

private theorem den_pow_sub_add (a : Q) (k : Nat) : (a.den ^ k - 1) + 1 = a.den ^ k := by
  have h1 : 1 ≤ a.den ^ k := Nat.one_le_pow k a.den a.den_pos
  omega

@[simp] theorem toReal_neg (a : Q) : a.neg.toReal = -a.toReal := by
  simp [neg, toReal, den, neg_div]

@[simp] theorem toReal_add (a b : Q) : (a.add b).toReal = a.toReal + b.toReal := by
  change ((a.num * b.denInt + b.num * a.denInt : Int) : ℝ) /
      (((a.den * b.den - 1) + 1 : Nat) : ℝ) = (a.num : ℝ) / (a.den : ℝ) + (b.num : ℝ) / (b.den : ℝ)
  rw [den_mul_sub_add]
  have ha : (a.den : ℝ) ≠ 0 := a.den_real_ne_zero
  have hb : (b.den : ℝ) ≠ 0 := b.den_real_ne_zero
  simp only [denInt]
  push_cast
  field_simp [ha, hb]

@[simp] theorem toReal_sub (a b : Q) : (a.sub b).toReal = a.toReal - b.toReal := by
  change ((a.num * b.denInt - b.num * a.denInt : Int) : ℝ) /
      (((a.den * b.den - 1) + 1 : Nat) : ℝ) = (a.num : ℝ) / (a.den : ℝ) - (b.num : ℝ) / (b.den : ℝ)
  rw [den_mul_sub_add]
  have ha : (a.den : ℝ) ≠ 0 := a.den_real_ne_zero
  have hb : (b.den : ℝ) ≠ 0 := b.den_real_ne_zero
  simp only [denInt]
  push_cast
  field_simp [ha, hb]

@[simp] theorem toReal_mul (a b : Q) : (a.mul b).toReal = a.toReal * b.toReal := by
  change ((a.num * b.num : Int) : ℝ) / (((a.den * b.den - 1) + 1 : Nat) : ℝ) =
      ((a.num : ℝ) / (a.den : ℝ)) * ((b.num : ℝ) / (b.den : ℝ))
  rw [den_mul_sub_add]
  push_cast
  ring

@[simp] theorem toReal_pow (a : Q) (k : Nat) : (a.pow k).toReal = a.toReal ^ k := by
  change ((a.num ^ k : Int) : ℝ) / (((a.den ^ k - 1) + 1 : Nat) : ℝ) =
      ((a.num : ℝ) / (a.den : ℝ)) ^ k
  rw [den_pow_sub_add]
  push_cast
  rw [div_pow]

theorem toReal_div {a b : Q} (hb : b.toReal ≠ 0) : (a.div b).toReal = a.toReal / b.toReal := by
  have hb_num : b.num ≠ 0 := by
    intro h0
    apply hb
    simp [toReal, h0]
  have hnat : 0 < b.num.natAbs := Int.natAbs_pos.mpr hb_num
  have hmul : 0 < a.den * b.num.natAbs := Nat.mul_pos a.den_pos hnat
  have hsub : (a.den * b.num.natAbs - 1) + 1 = a.den * b.num.natAbs := by omega
  have ha : (a.den : ℝ) ≠ 0 := a.den_real_ne_zero
  have hbd : (b.den : ℝ) ≠ 0 := b.den_real_ne_zero
  have hbn : (b.num : ℝ) ≠ 0 := Int.cast_ne_zero.mpr hb_num
  by_cases hpos : 0 < b.num
  · have hnat_eq : (b.num.natAbs : Int) = b.num := Int.natAbs_of_nonneg hpos.le
    have hnat_r : (b.num.natAbs : ℝ) = (b.num : ℝ) := by
      rw [← Int.cast_natCast, hnat_eq]
    simp only [div, hb_num, ↓reduceIte, hpos, toReal, den]
    change (((a.num * b.denInt : Int) : ℝ) / ((a.den * b.num.natAbs - 1 + 1 : Nat) : ℝ)) =
      (a.num : ℝ) / (a.den : ℝ) / ((b.num : ℝ) / (b.den : ℝ))
    rw [hsub]
    push_cast
    rw [hnat_r]
    simp only [denInt]
    push_cast
    field_simp [ha, hbd, hbn]
  · have hneg : b.num < 0 := lt_of_le_of_ne (not_lt.mp hpos) hb_num
    have hnat_eq : (b.num.natAbs : Int) = -b.num := Int.ofNat_natAbs_of_nonpos hneg.le
    have hnat_r : (b.num.natAbs : ℝ) = -(b.num : ℝ) := by
      rw [← Int.cast_natCast, hnat_eq]; push_cast; rfl
    simp only [div, hb_num, ↓reduceIte, hpos, toReal, den]
    change (((-a.num * b.denInt : Int) : ℝ) / ((a.den * b.num.natAbs - 1 + 1 : Nat) : ℝ)) =
      (a.num : ℝ) / (a.den : ℝ) / ((b.num : ℝ) / (b.den : ℝ))
    rw [hsub]
    push_cast
    rw [hnat_r]
    simp only [denInt]
    push_cast
    field_simp [ha, hbd, hbn]

/-- Kernel-decidable `≤` on `Q`. -/
def ble (a b : Q) : Bool := decide (a.num * b.denInt ≤ b.num * a.denInt)

/-- Kernel-decidable `<` on `Q`. -/
def blt (a b : Q) : Bool := decide (a.num * b.denInt < b.num * a.denInt)

/-- Kernel-decidable semantic equality `a.toReal = b.toReal`. -/
def beq (a b : Q) : Bool := decide (a.num * b.denInt = b.num * a.denInt)

theorem le_of_ble {a b : Q} (h : a.ble b = true) : a.toReal ≤ b.toReal := by
  have hint : a.num * b.denInt ≤ b.num * a.denInt := of_decide_eq_true h
  have hr : (a.num : ℝ) * (b.den : ℝ) ≤ (b.num : ℝ) * (a.den : ℝ) := by
    exact_mod_cast hint
  unfold toReal
  exact (div_le_div_iff₀ a.den_real_pos b.den_real_pos).mpr hr

theorem lt_of_blt {a b : Q} (h : a.blt b = true) : a.toReal < b.toReal := by
  have hint : a.num * b.denInt < b.num * a.denInt := of_decide_eq_true h
  have hr : (a.num : ℝ) * (b.den : ℝ) < (b.num : ℝ) * (a.den : ℝ) := by
    exact_mod_cast hint
  unfold toReal
  exact (div_lt_div_iff₀ a.den_real_pos b.den_real_pos).mpr hr

theorem eq_of_beq {a b : Q} (h : a.beq b = true) : a.toReal = b.toReal := by
  have hint : a.num * b.denInt = b.num * a.denInt := of_decide_eq_true h
  have hr : (a.num : ℝ) * (b.den : ℝ) = (b.num : ℝ) * (a.den : ℝ) := by
    exact_mod_cast hint
  unfold toReal
  exact (div_eq_div_iff a.den_real_ne_zero b.den_real_ne_zero).mpr hr

def min (a b : Q) : Q := if a.ble b then a else b
def max (a b : Q) : Q := if a.ble b then b else a

def min4 (a b c d : Q) : Q := min (min a b) (min c d)
def max4 (a b c d : Q) : Q := max (max a b) (max c d)

theorem min_toReal_le_left (a b : Q) : (min a b).toReal ≤ a.toReal := by
  unfold min
  by_cases h : a.ble b = true
  · simp [h]
  · have h' : a.ble b = false := Bool.eq_false_iff.mpr h
    simp only [h', Bool.false_eq_true, ↓reduceIte]
    have hnot : ¬ (a.num * b.denInt ≤ b.num * a.denInt) := by
      intro hc; exact h (decide_eq_true hc)
    have hlt : b.num * a.denInt ≤ a.num * b.denInt := le_of_lt (not_le.mp hnot)
    exact le_of_ble (decide_eq_true hlt)

theorem min_toReal_le_right (a b : Q) : (min a b).toReal ≤ b.toReal := by
  unfold min
  by_cases h : a.ble b = true
  · simp [h, le_of_ble h]
  · have h' : a.ble b = false := Bool.eq_false_iff.mpr h
    simp [h']

theorem le_max_toReal_left (a b : Q) : a.toReal ≤ (max a b).toReal := by
  unfold max
  by_cases h : a.ble b = true
  · simp [h, le_of_ble h]
  · have h' : a.ble b = false := Bool.eq_false_iff.mpr h
    simp [h']

theorem le_max_toReal_right (a b : Q) : b.toReal ≤ (max a b).toReal := by
  unfold max
  by_cases h : a.ble b = true
  · simp [h]
  · have h' : a.ble b = false := Bool.eq_false_iff.mpr h
    simp only [h', Bool.false_eq_true, ↓reduceIte]
    have hnot : ¬ (a.num * b.denInt ≤ b.num * a.denInt) := by
      intro hc; exact h (decide_eq_true hc)
    have hlt : b.num * a.denInt ≤ a.num * b.denInt := le_of_lt (not_le.mp hnot)
    exact le_of_ble (decide_eq_true hlt)

theorem toReal_min (a b : Q) : (min a b).toReal = Min.min a.toReal b.toReal := by
  unfold min
  by_cases h : a.ble b = true
  · simp [h, min_eq_left (le_of_ble h)]
  · have h' : a.ble b = false := Bool.eq_false_iff.mpr h
    simp only [h', Bool.false_eq_true, ↓reduceIte]
    have hnot : ¬ (a.num * b.denInt ≤ b.num * a.denInt) := by
      intro hc; exact h (decide_eq_true hc)
    have hlt : b.toReal ≤ a.toReal := le_of_ble (decide_eq_true (le_of_lt (not_le.mp hnot)))
    exact (min_eq_right hlt).symm

theorem toReal_max (a b : Q) : (max a b).toReal = Max.max a.toReal b.toReal := by
  unfold max
  by_cases h : a.ble b = true
  · simp [h, max_eq_right (le_of_ble h)]
  · have h' : a.ble b = false := Bool.eq_false_iff.mpr h
    simp only [h', Bool.false_eq_true, ↓reduceIte]
    have hnot : ¬ (a.num * b.denInt ≤ b.num * a.denInt) := by
      intro hc; exact h (decide_eq_true hc)
    have hlt : b.toReal ≤ a.toReal := le_of_ble (decide_eq_true (le_of_lt (not_le.mp hnot)))
    exact (max_eq_left hlt).symm

end Q

/-! ## Closed rational intervals `Iv` and sound operations -/

/-- Closed rational interval `[lo, hi]` representing `{r : ℝ | lo.toReal ≤ r ∧ r ≤ hi.toReal}`. -/
structure Iv where
  lo : Q
  hi : Q
  deriving DecidableEq, Repr

namespace Iv

def Mem (x : Iv) (r : ℝ) : Prop := x.lo.toReal ≤ r ∧ r ≤ x.hi.toReal

def point (q : Q) : Iv := ⟨q, q⟩

theorem mem_point (q : Q) : (point q).Mem q.toReal := ⟨le_rfl, le_rfl⟩

def neg (x : Iv) : Iv := ⟨x.hi.neg, x.lo.neg⟩

theorem mem_neg {x : Iv} {r : ℝ} (hr : x.Mem r) : x.neg.Mem (-r) := by
  exact ⟨by simp [neg]; linarith [hr.2], by simp [neg]; linarith [hr.1]⟩

def add (x y : Iv) : Iv := ⟨x.lo.add y.lo, x.hi.add y.hi⟩

theorem mem_add {x y : Iv} {r s : ℝ} (hx : x.Mem r) (hy : y.Mem s) : (x.add y).Mem (r + s) := by
  exact ⟨by simp [add]; linarith [hx.1, hy.1], by simp [add]; linarith [hx.2, hy.2]⟩

def sub (x y : Iv) : Iv := ⟨x.lo.sub y.hi, x.hi.sub y.lo⟩

theorem mem_sub {x y : Iv} {r s : ℝ} (hx : x.Mem r) (hy : y.Mem s) : (x.sub y).Mem (r - s) := by
  exact ⟨by simp [sub]; linarith [hx.1, hy.2], by simp [sub]; linarith [hx.2, hy.1]⟩

/-- Interval multiplication covering all endpoint sign combinations. -/
def mul (x y : Iv) : Iv :=
  let p1 := x.lo.mul y.lo
  let p2 := x.lo.mul y.hi
  let p3 := x.hi.mul y.lo
  let p4 := x.hi.mul y.hi
  ⟨Q.min4 p1 p2 p3 p4, Q.max4 p1 p2 p3 p4⟩

private theorem mul_mem_endpoints {a₁ a₂ r s : ℝ} (ha₁ : a₁ ≤ r) (ha₂ : r ≤ a₂) :
    min (a₁ * s) (a₂ * s) ≤ r * s ∧ r * s ≤ max (a₁ * s) (a₂ * s) := by
  by_cases hs : 0 ≤ s
  · exact ⟨(min_le_left _ _).trans (mul_le_mul_of_nonneg_right ha₁ hs),
      (mul_le_mul_of_nonneg_right ha₂ hs).trans (le_max_right _ _)⟩
  · have hs' : s ≤ 0 := (not_le.mp hs).le
    exact ⟨(min_le_right _ _).trans (mul_le_mul_of_nonpos_right ha₂ hs'),
      (mul_le_mul_of_nonpos_right ha₁ hs').trans (le_max_left _ _)⟩

private theorem mul_mem_endpoints_right {a b₁ b₂ s : ℝ} (hb₁ : b₁ ≤ s) (hb₂ : s ≤ b₂) :
    min (a * b₁) (a * b₂) ≤ a * s ∧ a * s ≤ max (a * b₁) (a * b₂) := by
  by_cases ha : 0 ≤ a
  · exact ⟨(min_le_left _ _).trans (mul_le_mul_of_nonneg_left hb₁ ha),
      (mul_le_mul_of_nonneg_left hb₂ ha).trans (le_max_right _ _)⟩
  · have ha' : a ≤ 0 := (not_le.mp ha).le
    exact ⟨(min_le_right _ _).trans (mul_le_mul_of_nonpos_left hb₂ ha'),
      (mul_le_mul_of_nonpos_left hb₁ ha').trans (le_max_left _ _)⟩

theorem mem_mul {x y : Iv} {r s : ℝ} (hx : x.Mem r) (hy : y.Mem s) : (x.mul y).Mem (r * s) := by
  have h1 := mul_mem_endpoints hx.1 hx.2 (s := s)
  have h2 := mul_mem_endpoints_right (a := x.lo.toReal) hy.1 hy.2
  have h3 := mul_mem_endpoints_right (a := x.hi.toReal) hy.1 hy.2
  simp only [mul, Mem, Q.min4, Q.max4, Q.toReal_min, Q.toReal_max, Q.toReal_mul]
  constructor
  · exact (min_le_min h2.1 h3.1).trans h1.1
  · exact h1.2.trans (max_le_max h2.2 h3.2)

/-- Interval power valid for arbitrary signs. -/
def pow (x : Iv) : Nat → Iv
  | 0 => point (Q.ofInt 1)
  | k + 1 => mul x (pow x k)

theorem mem_pow {x : Iv} {r : ℝ} (hx : x.Mem r) (k : Nat) : (x.pow k).Mem (r ^ k) := by
  induction k with
  | zero =>
    simp only [pow, pow_zero]
    exact ⟨by simp [point], by simp [point]⟩
  | succ k ih =>
    rw [pow_succ']
    exact mem_mul hx ih

theorem mono {a b : Iv} {r : ℝ} (hlo : b.lo.ble a.lo = true) (hhi : a.hi.ble b.hi = true)
    (ha : a.Mem r) : b.Mem r :=
  ⟨(Q.le_of_ble hlo).trans ha.1, ha.2.trans (Q.le_of_ble hhi)⟩

theorem lt_upper {x : Iv} {c : Q} {r : ℝ} (hx : x.Mem r) (hlt : x.hi.blt c = true) :
    r < c.toReal :=
  lt_of_le_of_lt hx.2 (Q.lt_of_blt hlt)

theorem lower_lt {x : Iv} {c : Q} {r : ℝ} (hx : x.Mem r) (hlt : c.blt x.lo = true) :
    c.toReal < r :=
  lt_of_lt_of_le (Q.lt_of_blt hlt) hx.1

/-- Square-root interval certificate: if `0 ≤ lo`, `0 ≤ hi`, and `lo² ≤ r ≤ hi²`, then
`Real.sqrt r ∈ [lo, hi]`. -/
theorem sqrt_mem {lo hi : Q} (hlo : (Q.ofInt 0).ble lo = true) (hhi : (Q.ofInt 0).ble hi = true)
    {r : ℝ} (hl : (lo.pow 2).toReal ≤ r) (hr : r ≤ (hi.pow 2).toReal) :
    (⟨lo, hi⟩ : Iv).Mem (Real.sqrt r) := by
  have hlo_nn : 0 ≤ lo.toReal := by simpa using Q.le_of_ble hlo
  have hhi_nn : 0 ≤ hi.toReal := by simpa using Q.le_of_ble hhi
  rw [Q.toReal_pow] at hl hr
  constructor
  · calc lo.toReal = Real.sqrt (lo.toReal ^ 2) := (Real.sqrt_sq hlo_nn).symm
      _ ≤ Real.sqrt r := Real.sqrt_le_sqrt hl
  · calc Real.sqrt r ≤ Real.sqrt (hi.toReal ^ 2) := Real.sqrt_le_sqrt hr
      _ = hi.toReal := Real.sqrt_sq hhi_nn

/-- Square-root enclosure from an interval `x.Mem r` and kernel-checked `lo² ≤ x.lo`,
`x.hi ≤ hi²`. -/
theorem sqrt_mem_of_iv {x : Iv} {lo hi : Q} {r : ℝ}
    (hx : x.Mem r)
    (hlo : (Q.ofInt 0).ble lo = true) (hhi : (Q.ofInt 0).ble hi = true)
    (hlo_sq : (lo.pow 2).ble x.lo = true) (hhi_sq : x.hi.ble (hi.pow 2) = true) :
    (⟨lo, hi⟩ : Iv).Mem (Real.sqrt r) :=
  sqrt_mem hlo hhi ((Q.le_of_ble hlo_sq).trans hx.1) (hx.2.trans (Q.le_of_ble hhi_sq))

end Iv

/-! ## Concrete `decide +kernel`-checked geometric constants and enclosures -/

/-- Exact NONTHIN squaring identity `123² = 15129` checked via `Q.beq` (`decide +kernel`). -/
theorem nonthin_sq_eq : (123 : ℝ) ^ 2 = 15129 := by
  have hq : ((Q.ofInt 123).pow 2).beq (Q.ofInt 15129) = true := by decide +kernel
  have hr := Q.eq_of_beq hq
  simpa using hr

/-- Wall-time separation for `Lemma W` (`2.32 < 2.35741`, ledger `S66v`) checked via
`Q.blt` (`decide +kernel`). -/
theorem wall_cutoff_lt_235741 : (232 / 100 : ℝ) < (235741 / 100000 : ℝ) := by
  have hq : (Q.ofFrac 232 100).blt (Q.ofFrac 235741 100000) = true := by decide +kernel
  have hr := Q.lt_of_blt hq
  rwa [Q.toReal_ofFrac (by decide), Q.toReal_ofFrac (by decide)] at hr

/-- Exact rational evaluation of `secG a` for `0 < a ≤ 2`, written without intermediate divisions
so kernel reduction (`decide +kernel`) is immediate. -/
def secGRat (a : Q) : Q :=
  let p := a.num
  let q := a.denInt
  let num := 3 * (2 * q - p) ^ 2 * (p ^ 3 + 3 * p * q ^ 2 + 2 * q ^ 3) ^ 2
  let den := 16 * a.den ^ 2 * a.num.natAbs ^ 6
  Q.ofFrac num den

theorem secGRat_toReal {a : Q} (ha_pos : (Q.ofInt 0).blt a = true)
    (ha_le2 : a.ble (Q.ofInt 2) = true) :
    (secGRat a).toReal = secG a.toReal := by
  have ha0 : 0 < a.toReal := by simpa using Q.lt_of_blt ha_pos
  have ha2 : a.toReal ≤ 2 := by simpa using Q.le_of_ble ha_le2
  have ha_num_pos : 0 < a.num := by
    have hlt := of_decide_eq_true ha_pos
    change (0 : Int) * a.denInt < a.num * (1 : Int) at hlt
    omega
  have hnat : a.num.natAbs ≠ 0 := Int.natAbs_ne_zero.mpr ha_num_pos.ne'
  have hden_pos : 0 < 16 * a.den ^ 2 * a.num.natAbs ^ 6 := by
    have h1 : 0 < a.den ^ 2 := pow_pos a.den_pos 2
    have h2 : 0 < a.num.natAbs ^ 6 := pow_pos (Nat.pos_of_ne_zero hnat) 6
    positivity
  have hnat_r : (a.num.natAbs : ℝ) = (a.num : ℝ) := by
    rw [← Int.cast_natCast, Int.natAbs_of_nonneg ha_num_pos.le]
  have hmax : max 0 (2 - a.toReal) = 2 - a.toReal := max_eq_right (by linarith)
  dsimp only [secGRat]
  rw [Q.toReal_ofFrac hden_pos]
  unfold secG
  rw [hmax]
  have hpn : (a.num : ℝ) ≠ 0 := Int.cast_ne_zero.mpr ha_num_pos.ne'
  have hqn : (a.den : ℝ) ≠ 0 := a.den_real_ne_zero
  unfold Q.toReal Q.denInt
  push_cast
  rw [hnat_r]
  field_simp [hpn, hqn]

/-- Sound rational enclosure for `secG a` on `[lo, hi] ⊆ (0, 2]` via monotonicity (`secG_antitoneOn`). -/
theorem secG_iv_of_Icc {lo hi : Q} {a : ℝ}
    (hlo_pos : (Q.ofInt 0).blt lo = true)
    (hhi_le2 : hi.ble (Q.ofInt 2) = true)
    (ha_lo : lo.toReal ≤ a) (ha_hi : a ≤ hi.toReal) :
    (⟨secGRat hi, secGRat lo⟩ : Iv).Mem (secG a) := by
  have hlo0 : 0 < lo.toReal := by simpa using Q.lt_of_blt hlo_pos
  have hhi0 : 0 < hi.toReal := lt_of_lt_of_le hlo0 (ha_lo.trans ha_hi)
  have ha0 : 0 < a := lt_of_lt_of_le hlo0 ha_lo
  have hlo_le2 : lo.ble (Q.ofInt 2) = true :=
    decide_eq_true (by
      have h : lo.toReal ≤ 2 := (ha_lo.trans ha_hi).trans (by simpa using Q.le_of_ble hhi_le2)
      have h' : (lo.num : ℝ) / (lo.den : ℝ) ≤ (2 : ℝ) / 1 := by simpa [Q.toReal] using h
      have hdr := (div_le_div_iff₀ lo.den_real_pos one_pos).mp h'
      exact_mod_cast (by simpa [Q.denInt] using hdr : (lo.num : ℝ) * 1 ≤ 2 * (lo.den : ℝ)))
  have hhi_pos : (Q.ofInt 0).blt hi = true :=
    decide_eq_true (by
      have hdr := (div_lt_div_iff₀ one_pos hi.den_real_pos).mp (by simpa [Q.toReal] using hhi0)
      exact_mod_cast (by simpa [Q.denInt] using hdr : (0 : ℝ) * (hi.den : ℝ) < (hi.num : ℝ) * 1))
  unfold Iv.Mem
  rw [secGRat_toReal hlo_pos hlo_le2, secGRat_toReal hhi_pos hhi_le2]
  exact ⟨secG_antitoneOn ha0 hhi0 ha_hi, secG_antitoneOn hlo0 ha0 ha_lo⟩

/-- Kernel-checked enclosure `secG (3 / 2) ∈ [40129 / 100000, 40130 / 100000]`. -/
theorem secG_3_2_enclosure :
    (⟨Q.ofFrac 40129 100000, Q.ofFrac 40130 100000⟩ : Iv).Mem (secG (3 / 2 : ℝ)) := by
  have hpos : (Q.ofInt 0).blt (Q.ofFrac 3 2) = true := by decide +kernel
  have hle2 : (Q.ofFrac 3 2).ble (Q.ofInt 2) = true := by decide +kernel
  have hlo : (Q.ofFrac 40129 100000).ble (secGRat (Q.ofFrac 3 2)) = true := by decide +kernel
  have hhi : (secGRat (Q.ofFrac 3 2)).ble (Q.ofFrac 40130 100000) = true := by decide +kernel
  have hmem := secG_iv_of_Icc hpos hle2 (a := (3 / 2 : ℝ))
    (by rw [Q.toReal_ofFrac (by decide)]; norm_num)
    (by rw [Q.toReal_ofFrac (by decide)]; norm_num)
  exact Iv.mono (a := ⟨secGRat (Q.ofFrac 3 2), secGRat (Q.ofFrac 3 2)⟩)
    (b := ⟨Q.ofFrac 40129 100000, Q.ofFrac 40130 100000⟩) hlo hhi hmem

/-- Kernel-checked enclosure `secG a ∈ [6486 / 100000, 40130 / 100000]` for all
`a ∈ [3 / 2, 7 / 4]`. -/
theorem secG_interval_3_2_to_7_4 {a : ℝ} (ha : a ∈ Icc (3 / 2 : ℝ) (7 / 4 : ℝ)) :
    (⟨Q.ofFrac 6486 100000, Q.ofFrac 40130 100000⟩ : Iv).Mem (secG a) := by
  have hpos : (Q.ofInt 0).blt (Q.ofFrac 3 2) = true := by decide +kernel
  have hle2 : (Q.ofFrac 7 4).ble (Q.ofInt 2) = true := by decide +kernel
  have hlo : (Q.ofFrac 6486 100000).ble (secGRat (Q.ofFrac 7 4)) = true := by decide +kernel
  have hhi : (secGRat (Q.ofFrac 3 2)).ble (Q.ofFrac 40130 100000) = true := by decide +kernel
  have hmem := secG_iv_of_Icc hpos hle2 (a := a)
    (by rw [Q.toReal_ofFrac (by decide)]; norm_num; exact ha.1)
    (by rw [Q.toReal_ofFrac (by decide)]; norm_num; exact ha.2)
  exact Iv.mono (a := ⟨secGRat (Q.ofFrac 7 4), secGRat (Q.ofFrac 3 2)⟩)
    (b := ⟨Q.ofFrac 6486 100000, Q.ofFrac 40130 100000⟩) hlo hhi hmem

/-- Kernel-checked enclosure `secG3 β ∈ [6486 / 100000, 40130 / 100000]` for all
`β ∈ [27 / 8, 343 / 64]`. -/
theorem secG3_interval_27_8_to_343_64 {β : ℝ} (hβ : β ∈ Icc (27 / 8 : ℝ) (343 / 64 : ℝ)) :
    (⟨Q.ofFrac 6486 100000, Q.ofFrac 40130 100000⟩ : Iv).Mem (secG3 β) := by
  have hβ_pos : 0 < β := by linarith [hβ.1]
  have h32 : (27 / 8 : ℝ) ^ ((1 : ℝ) / 3) = (3 / 2 : ℝ) := by
    rw [show (27 / 8 : ℝ) = (3 / 2 : ℝ) ^ (3 : ℕ) by norm_num,
      ← Real.rpow_natCast, ← Real.rpow_mul (by norm_num)]
    norm_num
  have h74 : (343 / 64 : ℝ) ^ ((1 : ℝ) / 3) = (7 / 4 : ℝ) := by
    rw [show (343 / 64 : ℝ) = (7 / 4 : ℝ) ^ (3 : ℕ) by norm_num,
      ← Real.rpow_natCast, ← Real.rpow_mul (by norm_num)]
    norm_num
  have hlow : (3 / 2 : ℝ) ≤ β ^ ((1 : ℝ) / 3) := by
    rw [← h32]; exact Real.rpow_le_rpow (by norm_num) hβ.1 (by norm_num)
  have hhigh : β ^ ((1 : ℝ) / 3) ≤ (7 / 4 : ℝ) := by
    rw [← h74]; exact Real.rpow_le_rpow hβ_pos.le hβ.2 (by norm_num)
  exact secG_interval_3_2_to_7_4 ⟨hlow, hhigh⟩

/-- Interval-certified norm bound for `Lemma W`: given rational upper bounds `n0_hi` on
`‖q 0‖` and `nX_hi` on `‖-J + h • K‖` certified by `Iv.sqrt_mem_of_iv`, we obtain an explicit
rational upper bound on `-q_{m-1} · J`. -/
theorem lemma_W_wall_iv_bound {m : Nat} (hm : 2 ≤ m) (q : Fin m → R3) (J K : R3) (h : ℝ)
    (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin (m - 1),
      r3Norm2 (q ⟨i.val + 1, by omega⟩) ≤ r3Dot (q ⟨i.val + 1, by omega⟩) (q ⟨i.val, by omega⟩))
    (horth : r3Dot (q ⟨m - 1, by omega⟩) K = 0)
    {x0 xX : Iv} {n0_lo n0_hi nX_lo nX_hi : Q}
    (hx0 : x0.Mem (r3Norm2 (q ⟨0, by omega⟩)))
    (hxX : xX.Mem (r3Norm2 (-J + h • K)))
    (hn0_lo : (Q.ofInt 0).ble n0_lo = true) (hn0_hi : (Q.ofInt 0).ble n0_hi = true)
    (hn0_sq1 : (n0_lo.pow 2).ble x0.lo = true) (hn0_sq2 : x0.hi.ble (n0_hi.pow 2) = true)
    (hnX_lo : (Q.ofInt 0).ble nX_lo = true) (hnX_hi : (Q.ofInt 0).ble nX_hi = true)
    (hnX_sq1 : (nX_lo.pow 2).ble xX.lo = true) (hnX_sq2 : xX.hi.ble (nX_hi.pow 2) = true) :
    -r3Dot (q ⟨m - 1, by omega⟩) J ≤ (n0_hi.mul nX_hi).toReal := by
  have hW := lemma_W_wall_bound hm q J K h hne hstep horth
  dsimp only at hW
  have h0_mem := Iv.sqrt_mem_of_iv hx0 hn0_lo hn0_hi hn0_sq1 hn0_sq2
  have hX_mem := Iv.sqrt_mem_of_iv hxX hnX_lo hnX_hi hnX_sq1 hnX_sq2
  have hcos_le1 : Real.cos (r3Angle (q ⟨0, by omega⟩) (-J + h • K) / m) ≤ 1 := Real.cos_le_one _
  have hm_pos : (0 : ℝ) < m := Nat.cast_pos.mpr (by omega)
  have hm2 : (2 : ℝ) ≤ m := by exact_mod_cast hm
  have hcos_nn : 0 ≤ Real.cos (r3Angle (q ⟨0, by omega⟩) (-J + h • K) / m) := by
    apply Real.cos_nonneg_of_mem_Icc
    refine ⟨?_, ?_⟩
    · have h0 := r3Angle_nonneg (q ⟨0, by omega⟩) (-J + h • K)
      have : 0 ≤ r3Angle (q ⟨0, by omega⟩) (-J + h • K) / m := div_nonneg h0 hm_pos.le
      linarith [Real.pi_pos]
    · apply (div_le_iff₀ hm_pos).mpr
      have hpi := r3Angle_le_pi (q ⟨0, by omega⟩) (-J + h • K)
      nlinarith [Real.pi_pos]
  have hpow_le1 : (Real.cos (r3Angle (q ⟨0, by omega⟩) (-J + h • K) / m)) ^ m ≤ 1 :=
    pow_le_one₀ hcos_nn hcos_le1
  have hprod_le : Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 (-J + h • K)) *
      (Real.cos (r3Angle (q ⟨0, by omega⟩) (-J + h • K) / m)) ^ m ≤
      Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 (-J + h • K)) := by
    calc Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 (-J + h • K)) *
          (Real.cos (r3Angle (q ⟨0, by omega⟩) (-J + h • K) / m)) ^ m
        ≤ Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 (-J + h • K)) * 1 := by
          gcongr
      _ = Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 (-J + h • K)) := mul_one _
  have hmul_hi : Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 (-J + h • K)) ≤
      n0_hi.toReal * nX_hi.toReal := by
    exact mul_le_mul h0_mem.2 hX_mem.2 (Real.sqrt_nonneg _)
      ((Real.sqrt_nonneg _).trans h0_mem.2)
  rw [Q.toReal_mul]
  exact hW.trans (hprod_le.trans hmul_hi)

/-- Concrete `decide +kernel`-checked `Lemma W` enclosure example:
if `r3Norm2 (q 0) ∈ [1, 10/9]` and `r3Norm2 (-J + h • K) ∈ [4, 25/4]`, then
`-q_{m-1} · J ≤ 265 / 100`. -/
theorem lemma_W_concrete_bound_sample {m : Nat} (hm : 2 ≤ m) (q : Fin m → R3) (J K : R3) (h : ℝ)
    (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin (m - 1),
      r3Norm2 (q ⟨i.val + 1, by omega⟩) ≤ r3Dot (q ⟨i.val + 1, by omega⟩) (q ⟨i.val, by omega⟩))
    (horth : r3Dot (q ⟨m - 1, by omega⟩) K = 0)
    (hx0 : (⟨Q.ofInt 1, Q.ofFrac 10 9⟩ : Iv).Mem (r3Norm2 (q ⟨0, by omega⟩)))
    (hxX : (⟨Q.ofInt 4, Q.ofFrac 25 4⟩ : Iv).Mem (r3Norm2 (-J + h • K))) :
    -r3Dot (q ⟨m - 1, by omega⟩) J ≤ (265 / 100 : ℝ) := by
  have h1 : (Q.ofInt 0).ble (Q.ofInt 1) = true := by decide +kernel
  have h2 : (Q.ofInt 0).ble (Q.ofFrac 106 100) = true := by decide +kernel
  have h3 : ((Q.ofInt 1).pow 2).ble (Q.ofInt 1) = true := by decide +kernel
  have h4 : (Q.ofFrac 10 9).ble ((Q.ofFrac 106 100).pow 2) = true := by decide +kernel
  have h5 : (Q.ofInt 0).ble (Q.ofInt 2) = true := by decide +kernel
  have h6 : (Q.ofInt 0).ble (Q.ofFrac 5 2) = true := by decide +kernel
  have h7 : ((Q.ofInt 2).pow 2).ble (Q.ofInt 4) = true := by decide +kernel
  have h8 : (Q.ofFrac 25 4).ble ((Q.ofFrac 5 2).pow 2) = true := by decide +kernel
  have hprod : ((Q.ofFrac 106 100).mul (Q.ofFrac 5 2)).beq (Q.ofFrac 265 100) = true := by
    decide +kernel
  have hbound := lemma_W_wall_iv_bound hm q J K h hne hstep horth hx0 hxX h1 h2 h3 h4 h5 h6 h7 h8
  rw [Q.eq_of_beq hprod, Q.toReal_ofFrac (by decide)] at hbound
  exact hbound

end LeanGeom
