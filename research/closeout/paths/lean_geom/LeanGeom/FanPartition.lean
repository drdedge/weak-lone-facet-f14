import LeanGeom.SimplexIntegral
import F14.UpCert

/-!
# From `UP.Cert d` to a concrete 14-facet monostable polytope

Using the radial gauge + neighbor-halfplane + simplex change-of-variables proof (without
Steinitz, Balinski, or algebraic topology), every rational certificate `UP.Cert d` yields:
1. `toSet = ⋃ t ∈ tris, cone t`, hence compact, bounded, and measurable;
2. `polyVol toSet = d.S / (6 * d.D^3) > 0`;
3. `∫ x in toSet, x = (1 / (24 * d.D^4)) • ofUPV3 d.M`, hence `centroid toSet = d.E⁻¹ • ofUPV3 d.G`;
4. `Irredundant (toHPoly d)`, `numFacets = 14`, and `Polytope.Mono`.
-/

namespace LeanGeom

open MeasureTheory Set Matrix

/-! ## Elementary 3-D plane and polygon helpers -/

/-- If `u, v, w` all lie on `{x | n · x = h}` with `n ≠ 0`, then
`r3Cross (v - u) (w - u)` is parallel to `n` and
`r3Det u v w = (h / |n|²) * (n · ((v - u) × (w - u)))`. -/
theorem r3Cross_parallel_of_plane {n u v w : R3} {h : ℝ} (hn : n ≠ 0)
    (hu : r3Dot n u = h) (hv : r3Dot n v = h) (hw : r3Dot n w = h) :
    r3Cross (v - u) (w - u) = (r3Dot n (r3Cross (v - u) (w - u)) / r3Norm2 n) • n := by
  have hnp : 0 < r3Norm2 n := r3Norm2_pos hn
  have horth : ∀ z : R3, r3Dot n z = 0 → r3Dot (r3Cross (v - u) (w - u)) z = 0 := by
    intro z hz
    have hvu : r3Dot n (v - u) = 0 := by rw [r3Dot_sub_right, hv, hu, sub_self]
    have hwu : r3Dot n (w - u) = 0 := by rw [r3Dot_sub_right, hw, hu, sub_self]
    have h_id : r3Dot (r3Cross (v - u) (w - u)) z * r3Norm2 n -
        r3Dot n (r3Cross (v - u) (w - u)) * r3Dot n z =
        r3Dot n (w - u) * r3Dot (r3Cross (v - u) n) z -
        r3Dot n (v - u) * r3Dot (r3Cross (w - u) n) z := by
      simp [r3Dot, r3Cross, r3Norm2, vec3_0, vec3_1, vec3_2]; ring
    rw [hvu, hwu, hz] at h_id
    have hmul : r3Dot (r3Cross (v - u) (w - u)) z * r3Norm2 n = 0 := by linarith
    exact (mul_eq_zero.mp hmul).resolve_right hnp.ne'
  obtain ⟨c, hc⟩ := eq_smul_of_orth hn horth
  have hce : c = r3Dot n (r3Cross (v - u) (w - u)) / r3Norm2 n := by
    have := congrArg (fun x => r3Dot n x) hc
    rw [r3Dot_smul_right, r3Dot_self] at this
    exact (eq_div_iff hnp.ne').mpr (by linarith)
  calc r3Cross (v - u) (w - u) = c • n := hc
    _ = (r3Dot n (r3Cross (v - u) (w - u)) / r3Norm2 n) • n := by rw [hce]

theorem r3Det_on_plane {n u v w : R3} {h : ℝ} (hn : n ≠ 0)
    (hu : r3Dot n u = h) (hv : r3Dot n v = h) (hw : r3Dot n w = h) :
    r3Det u v w = (h / r3Norm2 n) * r3Dot n (r3Cross (v - u) (w - u)) := by
  have hdet : r3Det u v w = r3Dot u (r3Cross (v - u) (w - u)) := by
    simp [r3Det, r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
  calc r3Det u v w
      = r3Dot u (r3Cross (v - u) (w - u)) := hdet
    _ = r3Dot u ((r3Dot n (r3Cross (v - u) (w - u)) / r3Norm2 n) • n) :=
          congrArg (r3Dot u) (r3Cross_parallel_of_plane hn hu hv hw)
    _ = (h / r3Norm2 n) * r3Dot n (r3Cross (v - u) (w - u)) := by
          rw [r3Dot_smul_right, r3Dot_comm u n, hu]; ring

theorem r3Cross_sub_expand (a b c : R3) :
    r3Cross (b - a) (c - a) = r3Cross a b + r3Cross b c + r3Cross c a :=
  r3_ext (by simp [r3Cross]; ring) (by simp [r3Cross]; ring) (by simp [r3Cross]; ring)

/-- Cramer's rule in `ker n`: if `a, b, y` are orthogonal to `n`, then
`det(n, a, b) • y = det(n, y, b) • a + det(n, a, y) • b`. -/
theorem cramer_ker {n a b y : R3}
    (hna : r3Dot n a = 0) (hnb : r3Dot n b = 0) (hny : r3Dot n y = 0) :
    r3Dot n (r3Cross y b) • a + r3Dot n (r3Cross a y) • b =
      r3Dot n (r3Cross a b) • y := by
  by_cases hn : n = 0
  · simp [hn, r3Dot_zero_left]
  · have hdet0 : r3Det a b y = 0 := by
      have h := r3Cross_parallel_of_plane (n := n) (u := 0) (v := b) (w := y) (h := 0)
        hn (r3Dot_zero_right n) hnb hny
      simp only [sub_zero] at h
      rw [r3Det, h, r3Dot_smul_right, r3Dot_comm a n, hna, mul_zero]
    have hdiff : ∀ z : R3,
        r3Dot z (r3Dot n (r3Cross y b) • a + r3Dot n (r3Cross a y) • b -
          r3Dot n (r3Cross a b) • y) = 0 := by
      intro z
      have hid : r3Dot z (r3Dot n (r3Cross y b) • a + r3Dot n (r3Cross a y) • b -
          r3Dot n (r3Cross a b) • y) = -r3Dot n z * r3Det a b y := by
        simp [r3Dot, r3Cross, r3Det, vec3_0, vec3_1, vec3_2]; ring
      rw [hid, hdet0, mul_zero]
    have h0 : r3Norm2 (r3Dot n (r3Cross y b) • a + r3Dot n (r3Cross a y) • b -
        r3Dot n (r3Cross a b) • y) = 0 := by
      rw [← r3Dot_self]; exact hdiff _
    exact sub_eq_zero.mp (r3Norm2_eq_zero.mp h0)

/-- Two linearly independent vectors in `ker n` uniquely determine a linear functional on `ker n`:
if `a, b ∈ ker n` with `n · (a × b) ≠ 0`, and `m` vanishes on `a` and `b`, then `m = λ n`. -/
theorem eq_smul_of_orth_two {n m a b : R3} (harea : r3Dot n (r3Cross a b) ≠ 0)
    (hna : r3Dot n a = 0) (hnb : r3Dot n b = 0)
    (ha : r3Dot m a = 0) (hb : r3Dot m b = 0) :
    ∃ c : ℝ, m = c • n := by
  have hn : n ≠ 0 := fun h0 => by simp [h0, r3Dot_zero_left] at harea
  refine eq_smul_of_orth hn fun z hz => ?_
  have hcr := congrArg (fun v => r3Dot m v) (cramer_ker hna hnb hz)
  rw [r3Dot_add_right, r3Dot_smul_right, r3Dot_smul_right, r3Dot_smul_right, ha, hb,
    mul_zero, mul_zero, add_zero] at hcr
  exact (mul_eq_zero.mp hcr.symm).resolve_left harea

/-- Exact barycentric formula on a plane `{y | n · y = h}` for triangle `(p0, p1, p2)`. -/
theorem barycentric_on_plane {n p0 p1 p2 y : R3} {h : ℝ}
    (hp0 : r3Dot n p0 = h) (hp1 : r3Dot n p1 = h) (hp2 : r3Dot n p2 = h)
    (hy : r3Dot n y = h)
    (hA : 0 < r3Dot n (r3Cross (p1 - p0) (p2 - p0))) :
    let A := r3Dot n (r3Cross (p1 - p0) (p2 - p0))
    let w0 := r3Dot n (r3Cross (p2 - p1) (y - p1))
    let w1 := -r3Dot n (r3Cross (p2 - p0) (y - p0))
    let w2 := r3Dot n (r3Cross (p1 - p0) (y - p0))
    w0 + w1 + w2 = A ∧
    (w0 / A) • p0 + (w1 / A) • p1 + (w2 / A) • p2 = y := by
  intro A w0 w1 w2
  have hsum : w0 + w1 + w2 = A := by
    dsimp [A, w0, w1, w2]; simp [r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
  refine ⟨hsum, ?_⟩
  have h01 : r3Dot n (p1 - p0) = 0 := by rw [r3Dot_sub_right, hp1, hp0, sub_self]
  have h02 : r3Dot n (p2 - p0) = 0 := by rw [r3Dot_sub_right, hp2, hp0, sub_self]
  have h0y : r3Dot n (y - p0) = 0 := by rw [r3Dot_sub_right, hy, hp0, sub_self]
  have hcr := cramer_ker h01 h02 h0y
  have hw1_eq : r3Dot n (r3Cross (y - p0) (p2 - p0)) = w1 := by
    dsimp [w1]; simp [r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
  have hcramer : w1 • (p1 - p0) + w2 • (p2 - p0) = A • (y - p0) := by
    rwa [hw1_eq] at hcr
  have hvec : w0 • p0 + w1 • p1 + w2 • p2 = A • y := by
    calc w0 • p0 + w1 • p1 + w2 • p2
        = (w0 + w1 + w2) • p0 + (w1 • (p1 - p0) + w2 • (p2 - p0)) := by
          ext i; simp; ring
      _ = A • p0 + A • (y - p0) := by rw [hsum, hcramer]
      _ = A • y := by ext i; simp; ring
  have hinv := congrArg (fun x : R3 => A⁻¹ • x) hvec
  simp only [smul_add, smul_smul] at hinv
  rw [inv_mul_cancel₀ hA.ne', one_smul] at hinv
  simpa only [div_eq_inv_mul] using hinv

/-- Discrete intermediate value theorem: if `f 1 ≥ 0` and `f (m + 1) ≤ 0`, there is `t` with
`1 ≤ t ≤ m`, `f t ≥ 0`, and `f (t + 1) ≤ 0`. -/
theorem discrete_ivt (f : Nat → ℝ) (m : Nat) (hm : 1 ≤ m)
    (h1 : 0 ≤ f 1) (hend : f (m + 1) ≤ 0) :
    ∃ t, 1 ≤ t ∧ t ≤ m ∧ 0 ≤ f t ∧ f (t + 1) ≤ 0 := by
  induction m with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 0
    · subst hk; exact ⟨1, le_rfl, le_rfl, h1, hend⟩
    · have hk1 : 1 ≤ k := by omega
      by_cases hf : f (k + 1) ≤ 0
      · obtain ⟨t, ht1, htk, hft, hft1⟩ := ih hk1 hf
        exact ⟨t, ht1, by omega, hft, hft1⟩
      · exact ⟨k + 1, by omega, le_rfl, le_of_not_ge hf, hend⟩

/-- Orientation ordering on a convex CCW polygon: for any `1 ≤ a < b ≤ L - 1`,
`n · ((p a - p 0) × (p b - p 0)) > 0`. -/
theorem convex_polygon_orient_pos (n : R3) (p : Nat → R3) (L : Nat) (hL : 3 ≤ L)
    (hp_per : ∀ t, p (t % L) = p t)
    (hconv : ∀ t < L, ∀ s < L, s ≠ t → s ≠ (t + 1) % L →
      0 < r3Dot n (r3Cross (p (t + 1) - p t) (p s - p t)))
    (hp_plane : ∃ h : ℝ, ∀ t, r3Dot n (p t) = h)
    {a b : Nat} (ha : 1 ≤ a) (hab : a < b) (hb : b ≤ L - 1) :
    0 < r3Dot n (r3Cross (p a - p 0) (p b - p 0)) := by
  obtain ⟨h, hh⟩ := hp_plane
  let u : Nat → R3 := fun k => p k - p 0
  let br : R3 → R3 → ℝ := fun x y => r3Dot n (r3Cross x y)
  have hD : 0 < br (u 1) (u (L - 1)) := by
    have h0 := hconv 0 (by omega) (L - 1) (by omega) (by omega)
      (by rw [Nat.mod_eq_of_lt (by omega : 0 + 1 < L)]; omega)
    simpa [br, u] using h0
  have hpos_right : ∀ k, 1 ≤ k → k ≤ L - 2 → 0 < br (u k) (u (L - 1)) := by
    intro k hk1 hkL
    have h0 := hconv (L - 1) (by omega) k (by omega) (by omega)
      (by rw [show L - 1 + 1 = L by omega, Nat.mod_self]; omega)
    have hpL : p ((L - 1) + 1) = p 0 := by
      rw [show (L - 1) + 1 = L by omega, ← hp_per L, Nat.mod_self]
    rw [hpL] at h0
    have heq : r3Dot n (r3Cross (p 0 - p (L - 1)) (p k - p (L - 1))) = br (u k) (u (L - 1)) := by
      dsimp [br, u]; simp [r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
    linarith
  have hstep : ∀ k, 1 ≤ k → k ≤ L - 2 → 0 < br (u k) (u (k + 1)) := by
    intro k hk1 hkL
    have h0 := hconv k (by omega) 0 (by omega) (by omega)
      (by rw [Nat.mod_eq_of_lt (by omega : k + 1 < L)]; omega)
    have heq : r3Dot n (r3Cross (p (k + 1) - p k) (p 0 - p k)) = br (u k) (u (k + 1)) := by
      dsimp [br, u]; simp [r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
    linarith
  by_cases hbL : b = L - 1
  · subst hbL
    exact hpos_right a ha (by omega)
  · let α : Nat → ℝ := fun k => br (u k) (u (L - 1))
    let β : Nat → ℝ := fun k => br (u 1) (u k)
    have hplucker : ∀ k j : Nat,
        br (u 1) (u (L - 1)) * br (u k) (u j) = α k * β j - α j * β k := by
      intro k j
      have hu_orth : ∀ m : Nat, r3Dot n (u m) = 0 := fun m => by
        dsimp [u]; rw [r3Dot_sub_right, hh m, hh 0, sub_self]
      have hbasis : ∀ m : Nat, br (u 1) (u (L - 1)) • u m =
          α m • u 1 + β m • u (L - 1) := fun m =>
        (cramer_ker (hu_orth 1) (hu_orth (L - 1)) (hu_orth m)).symm
      have hhk := hbasis k
      have hhj := hbasis j
      have hcalc : br (u 1) (u (L - 1)) ^ 2 * br (u k) (u j) =
          br (u 1) (u (L - 1)) * (α k * β j - α j * β k) := by
        have hcr : r3Dot n (r3Cross (br (u 1) (u (L - 1)) • u k) (br (u 1) (u (L - 1)) • u j)) =
            r3Dot n (r3Cross (α k • u 1 + β k • u (L - 1)) (α j • u 1 + β j • u (L - 1))) := by
          rw [hhk, hhj]
        have hl : r3Dot n (r3Cross (br (u 1) (u (L - 1)) • u k) (br (u 1) (u (L - 1)) • u j)) =
            br (u 1) (u (L - 1)) ^ 2 * br (u k) (u j) := by
          dsimp [br]; simp [r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
        have hr : r3Dot n (r3Cross (α k • u 1 + β k • u (L - 1)) (α j • u 1 + β j • u (L - 1))) =
            br (u 1) (u (L - 1)) * (α k * β j - α j * β k) := by
          dsimp [br]; simp [r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
        linarith
      nlinarith
    have hmono : ∀ k, 1 ≤ k → k + 1 ≤ L - 2 → β k / α k < β (k + 1) / α (k + 1) := by
      intro k hk1 hkL
      have ha1 : 0 < α k := hpos_right k hk1 (by omega)
      have ha2 : 0 < α (k + 1) := hpos_right (k + 1) (by omega) hkL
      rw [div_lt_div_iff₀ ha1 ha2]
      have hp := hplucker k (k + 1)
      have hs := hstep k hk1 (by omega)
      nlinarith
    have hstrict : ∀ d : Nat, a + d ≤ L - 2 → 1 ≤ d → β a / α a < β (a + d) / α (a + d) := by
      intro d
      induction d with
      | zero => omega
      | succ k ih =>
        intro hbd _
        by_cases hk : k = 0
        · subst hk; exact hmono a ha (by omega)
        · have h1 := ih (by omega) (by omega)
          have h2 := hmono (a + k) (by omega) (by omega)
          rw [show a + (k + 1) = a + k + 1 by omega]
          exact lt_trans h1 h2
    have hlt := hstrict (b - a) (by omega) (by omega)
    rw [show a + (b - a) = b by omega] at hlt
    have ha1 : 0 < α a := hpos_right a ha (by omega)
    have hb1 : 0 < α b := hpos_right b (by omega) (by omega)
    rw [div_lt_div_iff₀ ha1 hb1] at hlt
    have hp := hplucker a b
    dsimp [br, u] at hp hD hlt
    nlinarith

/-! ## Extracting the concrete `HPoly` and fan triangulation from `UP.Data` -/

/-- The 14-plane H-polyhedron specified by `d : UP.Data`. -/
def upToHPoly (d : UP.Data) : HPoly where
  m := 14
  N := fun i => ofUPV3 (d.n i.val)
  h := fun i => (d.off i.val : ℝ)

/-- Vertex `k` in `ℝ³`: `V_k / D`. -/
noncomputable def upVert (d : UP.Data) (k : Nat) : R3 :=
  (d.D : ℝ)⁻¹ • ofUPV3 (d.x k)

/-- Index type for all fan triangles across all 14 faces. -/
abbrev TriIdx (d : UP.Data) := Σ i : Fin 14, Fin ((d.f i.val).length - 2)

/-- The triangle `(f0, f(k+1), f(k+2))` for `idx = ⟨i, k⟩`. -/
def triOf (d : UP.Data) (idx : TriIdx d) : Nat × Nat × Nat :=
  (d.fv idx.1.val 0, d.fv idx.1.val (idx.2.val + 1), d.fv idx.1.val (idx.2.val + 2))

/-- The tetrahedron `conv(0, vx a, vx b, vx c)` for a fan triangle `idx`. -/
noncomputable def coneOf (d : UP.Data) (idx : TriIdx d) : Set R3 :=
  let t := triOf d idx
  tet (upVert d t.1) (upVert d t.2.1) (upVert d t.2.2)

/-! ### List/Finset sum bridges for `UP.Data.tris`, `S`, and `M` -/

private theorem foldl_add_eq_sum {α : Type*} (l : List α) (f : α → Int) (acc : Int) :
    l.foldl (fun s t => s + f t) acc = acc + (l.map f).sum := by
  induction l generalizing acc with
  | nil => simp
  | cons a l ih =>
    simp only [List.foldl_cons, List.map_cons, List.sum_cons, ih]
    omega

private theorem foldl_vadd_eq_sum {α : Type*} (l : List α) (g : α → UP.V3) (acc : UP.V3) :
    ofUPV3 (l.foldl (fun s t => UP.vadd s (g t)) acc) =
      ofUPV3 acc + (l.map (fun t => ofUPV3 (g t))).sum := by
  induction l generalizing acc with
  | nil => simp
  | cons a l ih =>
    simp only [List.foldl_cons, List.map_cons, List.sum_cons, ih, ofUPV3_vadd]
    abel

private theorem list_sum_range_eq_fin_sum {M : Type*} [AddCommMonoid M] (n : Nat) (g : Nat → M) :
    ((List.range n).map g).sum = ∑ i : Fin n, g i.val := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [List.range_succ, List.map_append, List.sum_append, ih, Fin.sum_univ_castSucc]
    simp

theorem triOf_mem_tris (d : UP.Data) (idx : TriIdx d) : triOf d idx ∈ d.tris := by
  simp only [UP.Data.tris, UP.Data.fan, List.mem_flatMap, List.mem_range, List.mem_map]
  exact ⟨idx.1.val, idx.1.isLt, idx.2.val + 1, ⟨idx.2.val, idx.2.isLt, rfl⟩, rfl⟩

theorem mem_tris_exists_triIdx (d : UP.Data) {t : Nat × Nat × Nat} (ht : t ∈ d.tris) :
    ∃ idx : TriIdx d, triOf d idx = t := by
  simp only [UP.Data.tris, UP.Data.fan, List.mem_flatMap, List.mem_range, List.mem_map] at ht
  obtain ⟨i, hi, s, ⟨k, hk, rfl⟩, rfl⟩ := ht
  exact ⟨⟨⟨i, hi⟩, ⟨k, hk⟩⟩, rfl⟩

private theorem getD_eq_getElem' {α : Type*} (l : List α) (d : α) {i : Nat} (hi : i < l.length) :
    l.getD i d = l[i] := by
  simp [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi]

private theorem list_sum_flatMap' {α β M : Type*} [AddCommMonoid M] (l : List α) (f : α → List β)
    (g : β → M) :
    ((l.flatMap f).map g).sum = (l.map (fun a => ((f a).map g).sum)).sum := by
  induction l with
  | nil => simp
  | cons a l ih => simp [List.flatMap_cons, List.map_append, List.sum_append, ih]

theorem sum_tris_eq_sum_triIdx {M : Type*} [AddCommMonoid M] (d : UP.Data)
    (g : Nat × Nat × Nat → M) :
    (d.tris.map g).sum = ∑ idx : TriIdx d, g (triOf d idx) := by
  rw [UP.Data.tris, list_sum_flatMap', list_sum_range_eq_fin_sum, Fintype.sum_sigma]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [UP.Data.fan, List.map_map, Function.comp_def]
  rw [list_sum_range_eq_fin_sum]
  rfl

theorem upVert_dot_eq (d : UP.Data) (i k : Nat) :
    r3Dot (ofUPV3 (d.n i)) (upVert d k) = (UP.dot (d.n i) (d.x k) : ℝ) / (d.D : ℝ) := by
  rw [upVert, r3Dot_smul_right, r3Dot_ofUPV3, div_eq_inv_mul]

theorem upVert_det_eq (d : UP.Data) (hD : 0 < d.D) (a b c : Nat) :
    r3Det (upVert d a) (upVert d b) (upVert d c) =
      (UP.det (d.x a) (d.x b) (d.x c) : ℝ) / (d.D : ℝ) ^ 3 := by
  have hDr : (d.D : ℝ) ≠ 0 := by exact_mod_cast hD.ne'
  simp only [upVert, r3Det, r3Cross, r3Dot, vec3_0, vec3_1, vec3_2, Pi.smul_apply, smul_eq_mul,
    ofUPV3, UP.det, UP.dot, UP.cross]
  push_cast
  field_simp [hDr]

private theorem cert_fv_per (d : UP.Data) (i : Fin 14) (t : Nat) :
    d.fv i.val (t % (d.f i.val).length) = d.fv i.val t := by
  simp [UP.Data.fv]

private theorem mod_add_two_ne_self {L t : Nat} (hL : 3 ≤ L) (ht : t < L) : (t + 2) % L ≠ t := by
  by_cases h1 : t + 2 < L
  · rw [Nat.mod_eq_of_lt h1]; omega
  · rw [show t + 2 = (t + 2 - L) + L by omega, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
    omega

private theorem mod_add_two_ne_succ {L t : Nat} (hL : 3 ≤ L) (ht : t < L) :
    (t + 2) % L ≠ (t + 1) % L := by
  by_cases h1 : t + 2 < L
  · rw [Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt (by omega)]; omega
  · by_cases h2 : t + 1 < L
    · rw [Nat.mod_eq_of_lt h2, show t + 2 = L by omega, Nat.mod_self]; omega
    · rw [show t + 1 = L by omega, Nat.mod_self,
        show t + 2 = 1 + L by omega, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]; omega

/-! ### Main geometric theorems from `UP.Cert d` -/

section CertProof

variable {d : UP.Data} (hc : UP.Cert d)

include hc

private theorem cert_D_pos : 0 < d.D := hc.1.2.2.2.2.1
private theorem cert_E_pos : 0 < d.E := hc.1.2.2.2.2.2.1
private theorem cert_root_lt : d.root < 14 := hc.1.2.2.2.2.2.2
private theorem cert_origin (i : Fin 14) : 0 < d.off i.val :=
  hc.2.1 i.val (List.mem_range.mpr i.isLt)
private theorem cert_feasible (i : Fin 14) {k : Nat} (hk : k < d.nv) :
    UP.dot (d.n i.val) (d.x k) ≤ d.off i.val * d.D :=
  hc.2.2.1 i.val (List.mem_range.mpr i.isLt) k (List.mem_range.mpr hk)
private theorem cert_incidence (i : Fin 14) {k : Nat} (hk : k < d.nv) :
    UP.dot (d.n i.val) (d.x k) = d.off i.val * d.D ↔ k ∈ d.f i.val :=
  hc.2.2.2.1 i.val (List.mem_range.mpr i.isLt) k (List.mem_range.mpr hk)
private theorem cert_simple {k : Nat} (hk : k < d.nv) :
    (d.planesAt k).length = 3 ∧
    UP.det (d.n ((d.planesAt k).getD 0 0)) (d.n ((d.planesAt k).getD 1 0))
      (d.n ((d.planesAt k).getD 2 0)) ≠ 0 :=
  hc.2.2.2.2.1 k (List.mem_range.mpr hk)
private theorem cert_face_wf (i : Fin 14) :
    3 ≤ (d.f i.val).length ∧ (d.f i.val).Nodup ∧ ∀ k ∈ d.f i.val, k < d.nv :=
  hc.2.2.2.2.2.1 i.val (List.mem_range.mpr i.isLt)
private theorem cert_convex (i : Fin 14) (t : Nat) (ht : t < (d.f i.val).length)
    {c : Nat} (hcm : c ∈ d.f i.val) (h1 : c ≠ d.fv i.val t) (h2 : c ≠ d.fv i.val (t + 1)) :
    0 < UP.dot (d.n i.val) (UP.cross (UP.sub (d.x (d.fv i.val (t + 1))) (d.x (d.fv i.val t)))
      (UP.sub (d.x c) (d.x (d.fv i.val t)))) :=
  hc.2.2.2.2.2.2.1 i.val (List.mem_range.mpr i.isLt) t (List.mem_range.mpr ht) c hcm h1 h2
private theorem cert_edgeMatch (i : Fin 14) (t : Nat) (ht : t < (d.f i.val).length) :
    ∃ j : Fin 14, j ≠ i ∧ ∃ u < (d.f j.val).length,
      d.fv j.val u = d.fv i.val (t + 1) ∧ d.fv j.val (u + 1) = d.fv i.val t := by
  obtain ⟨j, hj, hji, u, hu, h1, h2⟩ :=
    hc.2.2.2.2.2.2.2.1 i.val (List.mem_range.mpr i.isLt) t (List.mem_range.mpr ht)
  exact ⟨⟨j, List.mem_range.mp hj⟩, fun heq => hji (congrArg Fin.val heq),
    u, List.mem_range.mp hu, h1, h2⟩

private theorem cert_fv_mem (i : Fin 14) (t : Nat) : d.fv i.val t ∈ d.f i.val := by
  have hL := (cert_face_wf hc i).1
  simp only [UP.Data.fv]
  have hmod : t % (d.f i.val).length < (d.f i.val).length := Nat.mod_lt t (by omega)
  rw [getD_eq_getElem' _ _ hmod]
  exact List.getElem_mem hmod

private theorem cert_fv_ne (i : Fin 14) {s t : Nat}
    (hs : s < (d.f i.val).length) (ht : t < (d.f i.val).length) (hst : s ≠ t) :
    d.fv i.val s ≠ d.fv i.val t := by
  have hnd := (cert_face_wf hc i).2.1
  intro heq
  simp only [UP.Data.fv, Nat.mod_eq_of_lt hs, Nat.mod_eq_of_lt ht,
    getD_eq_getElem' _ _ hs, getD_eq_getElem' _ _ ht] at heq
  exact hst ((List.Nodup.getElem_inj_iff hnd).mp heq)

private theorem cert_dot_on_face (i : Fin 14) {k : Nat} (hk : k ∈ d.f i.val) :
    r3Dot (ofUPV3 (d.n i.val)) (upVert d k) = (d.off i.val : ℝ) := by
  have hD_pos : (0 : ℝ) < (d.D : ℝ) := by exact_mod_cast cert_D_pos hc
  have hknv := (cert_face_wf hc i).2.2 k hk
  rw [upVert_dot_eq d, (cert_incidence hc i hknv).mpr hk]
  push_cast; field_simp [hD_pos.ne']

private theorem cert_dot_le (i : Fin 14) {k : Nat} (hk : k < d.nv) :
    r3Dot (ofUPV3 (d.n i.val)) (upVert d k) ≤ (d.off i.val : ℝ) := by
  have hD_pos : (0 : ℝ) < (d.D : ℝ) := by exact_mod_cast cert_D_pos hc
  rw [upVert_dot_eq d, div_le_iff₀ hD_pos]
  exact_mod_cast cert_feasible hc i hk

private theorem cert_dot_lt_of_not_mem (i : Fin 14) {k : Nat} (hk : k < d.nv)
    (hnm : k ∉ d.f i.val) :
    r3Dot (ofUPV3 (d.n i.val)) (upVert d k) < (d.off i.val : ℝ) := by
  refine lt_of_le_of_ne (cert_dot_le hc i hk) ?_
  intro heq
  have hD_pos : (0 : ℝ) < (d.D : ℝ) := by exact_mod_cast cert_D_pos hc
  rw [upVert_dot_eq d] at heq
  have hint : UP.dot (d.n i.val) (d.x k) = d.off i.val * d.D := by
    have : (UP.dot (d.n i.val) (d.x k) : ℝ) = ((d.off i.val * d.D : Int) : ℝ) := by
      push_cast; field_simp [hD_pos.ne'] at heq ⊢; linarith
    exact_mod_cast this
  exact hnm ((cert_incidence hc i hk).mp hint)

private theorem cert_conv_real (i : Fin 14) {t c : Nat} (ht : t < (d.f i.val).length)
    (hcm : c ∈ d.f i.val) (h1 : c ≠ d.fv i.val t) (h2 : c ≠ d.fv i.val (t + 1)) :
    0 < r3Dot (ofUPV3 (d.n i.val))
      (r3Cross (upVert d (d.fv i.val (t + 1)) - upVert d (d.fv i.val t))
               (upVert d c - upVert d (d.fv i.val t))) := by
  have hD_pos : (0 : ℝ) < (d.D : ℝ) := by exact_mod_cast cert_D_pos hc
  have hval : r3Dot (ofUPV3 (d.n i.val))
      (r3Cross (upVert d (d.fv i.val (t + 1)) - upVert d (d.fv i.val t))
               (upVert d c - upVert d (d.fv i.val t))) =
      (UP.dot (d.n i.val) (UP.cross (UP.sub (d.x (d.fv i.val (t + 1))) (d.x (d.fv i.val t)))
        (UP.sub (d.x c) (d.x (d.fv i.val t)))) : ℝ) / (d.D : ℝ) ^ 2 := by
    simp only [upVert, r3Cross, r3Dot, vec3_0, vec3_1, vec3_2, Pi.smul_apply, Pi.sub_apply,
      smul_eq_mul, ofUPV3, UP.dot, UP.cross, UP.sub]
    push_cast
    field_simp [hD_pos.ne']
  rw [hval]
  exact div_pos (by exact_mod_cast cert_convex hc i t ht hcm h1 h2) (sq_pos_of_pos hD_pos)

private theorem cert_facesDistinct {i j : Fin 14} (hij : i ≠ j) :
    ∃ k ∈ d.f i.val, k ∉ d.f j.val := by
  rcases lt_or_gt_of_ne (fun h => hij (Fin.ext h)) with hlt | hgt
  · exact hc.2.2.2.2.2.2.2.2.1 i.val (List.mem_range.mpr i.isLt)
      j.val (List.mem_range.mpr j.isLt) hlt
  · obtain ⟨k, hkj, hki⟩ := hc.2.2.2.2.2.2.2.2.1 j.val (List.mem_range.mpr j.isLt)
      i.val (List.mem_range.mpr i.isLt) hgt
    by_contra hsub
    push Not at hsub
    have hL : 3 ≤ (d.f i.val).length := (cert_face_wf hc i).1
    have h0 := cert_fv_mem hc i 0; have h1 := cert_fv_mem hc i 1; have h2 := cert_fv_mem hc i 2
    have harea := cert_conv_real hc i (t := 0) (c := d.fv i.val 2) (by omega) h2
      (cert_fv_ne hc i (by omega) (by omega) (by omega))
      (cert_fv_ne hc i (by omega) (by omega) (by omega))
    have ha_i : r3Dot (ofUPV3 (d.n i.val))
        (upVert d (d.fv i.val 1) - upVert d (d.fv i.val 0)) = 0 := by
      rw [r3Dot_sub_right, cert_dot_on_face hc i h1, cert_dot_on_face hc i h0, sub_self]
    have hb_i : r3Dot (ofUPV3 (d.n i.val))
        (upVert d (d.fv i.val 2) - upVert d (d.fv i.val 0)) = 0 := by
      rw [r3Dot_sub_right, cert_dot_on_face hc i h2, cert_dot_on_face hc i h0, sub_self]
    have ha : r3Dot (ofUPV3 (d.n j.val))
        (upVert d (d.fv i.val 1) - upVert d (d.fv i.val 0)) = 0 := by
      rw [r3Dot_sub_right, cert_dot_on_face hc j (hsub _ h1), cert_dot_on_face hc j (hsub _ h0),
        sub_self]
    have hb : r3Dot (ofUPV3 (d.n j.val))
        (upVert d (d.fv i.val 2) - upVert d (d.fv i.val 0)) = 0 := by
      rw [r3Dot_sub_right, cert_dot_on_face hc j (hsub _ h2), cert_dot_on_face hc j (hsub _ h0),
        sub_self]
    obtain ⟨lam, hlam⟩ := eq_smul_of_orth_two harea.ne' ha_i hb_i ha hb
    have hheq : (d.off j.val : ℝ) = lam * (d.off i.val : ℝ) := by
      rw [← cert_dot_on_face hc j (hsub _ h0), hlam, r3Dot_smul_left, cert_dot_on_face hc i h0]
    have hlam_pos : 0 < lam := by
      have hi_pos : (0 : ℝ) < (d.off i.val : ℝ) := by exact_mod_cast cert_origin hc i
      have hj_pos : (0 : ℝ) < (d.off j.val : ℝ) := by exact_mod_cast cert_origin hc j
      nlinarith
    have hkj_eq := cert_dot_on_face hc j hkj
    rw [hlam, hheq, r3Dot_smul_left] at hkj_eq
    have hki_eq : r3Dot (ofUPV3 (d.n i.val)) (upVert d k) = (d.off i.val : ℝ) :=
      mul_left_cancel₀ hlam_pos.ne' hkj_eq
    have hlt' := cert_dot_lt_of_not_mem hc i ((cert_face_wf hc j).2.2 k hkj) hki
    linarith

private theorem cert_fanPos (idx : TriIdx d) : 0 < UP.det (d.x (triOf d idx).1)
    (d.x (triOf d idx).2.1) (d.x (triOf d idx).2.2) :=
  hc.2.2.2.2.2.2.2.2.2.1 (triOf d idx) (triOf_mem_tris d idx)
private theorem cert_centroidOK : 0 < d.S ∧ UP.smul d.E d.M = UP.smul (4 * d.S * d.D) d.G :=
  hc.2.2.2.2.2.2.2.2.2.2.1
private theorem cert_centroidInside (i : Fin 14) : 0 < d.slack i.val :=
  hc.2.2.2.2.2.2.2.2.2.2.2.1 i.val (List.mem_range.mpr i.isLt)
private theorem cert_rootStable (j : Fin 14) (hjr : j.val ≠ d.root) :
    UP.dot (d.n j.val) (d.n d.root) * d.slack d.root <
      d.slack j.val * UP.dot (d.n d.root) (d.n d.root) :=
  hc.2.2.2.2.2.2.2.2.2.2.2.2.1 j.val (List.mem_range.mpr j.isLt) hjr
private theorem cert_othersUnstable (k : Fin 14) (hkr : k.val ≠ d.root) :
    d.w k.val < 14 ∧ d.w k.val ≠ k.val ∧
    d.slack (d.w k.val) * UP.dot (d.n k.val) (d.n k.val) ≤
      UP.dot (d.n (d.w k.val)) (d.n k.val) * d.slack k.val :=
  hc.2.2.2.2.2.2.2.2.2.2.2.2.2 k.val (List.mem_range.mpr k.isLt) hkr

private theorem cert_normal_ne_zero (i : Fin 14) : (upToHPoly d).N i ≠ 0 := by
  intro h0
  have hL := (cert_face_wf hc i).1
  have hpos := cert_conv_real hc i (t := 0) (c := d.fv i.val 2) (by omega) (cert_fv_mem hc i 2)
    (cert_fv_ne hc i (by omega) (by omega) (by omega))
    (cert_fv_ne hc i (by omega) (by omega) (by omega))
  change 0 < r3Dot ((upToHPoly d).N i) _ at hpos
  rw [h0, r3Dot_zero_left] at hpos
  exact lt_irrefl _ hpos

private theorem cert_cone_det_pos (idx : TriIdx d) :
    0 < r3Det (upVert d (triOf d idx).1) (upVert d (triOf d idx).2.1)
      (upVert d (triOf d idx).2.2) := by
  rw [upVert_det_eq d (cert_D_pos hc)]
  have hD_pos : (0 : ℝ) < (d.D : ℝ) := by exact_mod_cast cert_D_pos hc
  exact div_pos (by exact_mod_cast cert_fanPos hc idx) (pow_pos hD_pos 3)

/-- Every fan tetrahedron lies inside the half-space polytope `(upToHPoly d).toSet`. -/
theorem cert_cone_subset (idx : TriIdx d) : coneOf d idx ⊆ (upToHPoly d).toSet := by
  rintro x ⟨c, ⟨hc0, hc1, hc2, hcs⟩, rfl⟩ j
  let t := triOf d idx
  have ha := cert_dot_le hc j ((cert_face_wf hc idx.1).2.2 t.1 (cert_fv_mem hc idx.1 0))
  have hb := cert_dot_le hc j ((cert_face_wf hc idx.1).2.2 t.2.1 (cert_fv_mem hc idx.1 (idx.2.val + 1)))
  have hcc := cert_dot_le hc j ((cert_face_wf hc idx.1).2.2 t.2.2 (cert_fv_mem hc idx.1 (idx.2.val + 2)))
  have hj_pos : (0 : ℝ) < (d.off j.val : ℝ) := by exact_mod_cast cert_origin hc j
  change r3Dot (ofUPV3 (d.n j.val)) (c 0 • upVert d t.1 + c 1 • upVert d t.2.1 + c 2 • upVert d t.2.2)
    ≤ (d.off j.val : ℝ)
  rw [r3Dot_add_right, r3Dot_add_right, r3Dot_smul_right, r3Dot_smul_right, r3Dot_smul_right]
  nlinarith

/-- On face `i`, every point of `P.toSet ∩ H_i` lies in some fan triangle of face `i`. -/
theorem cert_face_fan_cover (i : Fin 14) {y : R3}
    (hyP : y ∈ (upToHPoly d).toSet) (hyH : r3Dot ((upToHPoly d).N i) y = (upToHPoly d).h i) :
    ∃ (k : Fin ((d.f i.val).length - 2)) (c0 c1 c2 : ℝ),
      0 ≤ c0 ∧ 0 ≤ c1 ∧ 0 ≤ c2 ∧ c0 + c1 + c2 = 1 ∧
      y = c0 • upVert d (d.fv i.val 0) + c1 • upVert d (d.fv i.val (k.val + 1)) +
        c2 • upVert d (d.fv i.val (k.val + 2)) := by
  let L := (d.f i.val).length
  have hL : 3 ≤ L := (cert_face_wf hc i).1
  let n : R3 := ofUPV3 (d.n i.val)
  let h : ℝ := (d.off i.val : ℝ)
  let p : Nat → R3 := fun t => upVert d (d.fv i.val t)
  have hp_plane : ∀ t, r3Dot n (p t) = h := fun t => cert_dot_on_face hc i (cert_fv_mem hc i t)
  have hhy : r3Dot n y = h := hyH
  have hedge : ∀ t < L, 0 ≤ r3Dot n (r3Cross (p (t + 1) - p t) (y - p t)) := by
    intro t ht
    obtain ⟨j, hji, u, hu, hju1, hju2⟩ := cert_edgeMatch hc i t ht
    let c : Nat := d.fv i.val ((t + 2) % L)
    have hcm : c ∈ d.f i.val := cert_fv_mem hc i _
    have hmod2 : (t + 2) % L < L := Nat.mod_lt _ (by omega)
    have hmod1 : (t + 1) % L < L := Nat.mod_lt _ (by omega)
    have hca : c ≠ d.fv i.val t := by
      intro heq
      exact cert_fv_ne hc i hmod2 ht (mod_add_two_ne_self hL ht) (by
        have : d.fv i.val ((t + 2) % L) = d.fv i.val t := heq; exact this)
    have hcb : c ≠ d.fv i.val (t + 1) := by
      intro heq
      have heq' : d.fv i.val ((t + 2) % L) = d.fv i.val ((t + 1) % L) := by
        rw [cert_fv_per d i (t + 1)]; exact heq
      exact cert_fv_ne hc i hmod2 hmod1 (mod_add_two_ne_succ hL ht) heq'
    have hα : 0 < r3Dot n (r3Cross (p (t + 1) - p t) (upVert d c - p t)) :=
      cert_conv_real hc i ht hcm hca hcb
    have hna_o : r3Dot n (p (t + 1) - p t) = 0 := by
      rw [r3Dot_sub_right, hp_plane (t + 1), hp_plane t, sub_self]
    have hnb_o : r3Dot n (upVert d c - p t) = 0 := by
      rw [r3Dot_sub_right, cert_dot_on_face hc i hcm, hp_plane t, sub_self]
    have hpa_j : r3Dot (ofUPV3 (d.n j.val)) (p t) = (d.off j.val : ℝ) := by
      have : d.fv i.val t ∈ d.f j.val := by rw [← hju2]; exact cert_fv_mem hc j (u + 1)
      exact cert_dot_on_face hc j this
    have hpb_j : r3Dot (ofUPV3 (d.n j.val)) (p (t + 1)) = (d.off j.val : ℝ) := by
      have : d.fv i.val (t + 1) ∈ d.f j.val := by rw [← hju1]; exact cert_fv_mem hc j u
      exact cert_dot_on_face hc j this
    have hc_not_j : c ∉ d.f j.val := by
      intro hcj
      have ha_o : r3Dot (ofUPV3 (d.n j.val)) (p (t + 1) - p t) = 0 := by
        rw [r3Dot_sub_right, hpb_j, hpa_j, sub_self]
      have hb_o : r3Dot (ofUPV3 (d.n j.val)) (upVert d c - p t) = 0 := by
        rw [r3Dot_sub_right, cert_dot_on_face hc j hcj, hpa_j, sub_self]
      obtain ⟨lam, hlam⟩ := eq_smul_of_orth_two hα.ne' hna_o hnb_o ha_o hb_o
      have hheq : (d.off j.val : ℝ) = lam * (d.off i.val : ℝ) := by
        rw [← hpa_j, hlam, r3Dot_smul_left, hp_plane t]
      have hlam_pos : 0 < lam := by
        have hi_pos : (0 : ℝ) < (d.off i.val : ℝ) := by exact_mod_cast cert_origin hc i
        have hj_pos : (0 : ℝ) < (d.off j.val : ℝ) := by exact_mod_cast cert_origin hc j
        nlinarith
      obtain ⟨w, hwi, hwj⟩ := cert_facesDistinct hc hji.symm
      have hw_eq : r3Dot (ofUPV3 (d.n j.val)) (upVert d w) = (d.off j.val : ℝ) := by
        rw [hlam, hheq, r3Dot_smul_left, cert_dot_on_face hc i hwi]
      have hlt := cert_dot_lt_of_not_mem hc j ((cert_face_wf hc i).2.2 w hwi) hwj
      linarith
    have hβ : 0 < (d.off j.val : ℝ) - r3Dot (ofUPV3 (d.n j.val)) (upVert d c) := by
      have := cert_dot_lt_of_not_mem hc j ((cert_face_wf hc i).2.2 c hcm) hc_not_j
      linarith
    let α := r3Dot n (r3Cross (p (t + 1) - p t) (upVert d c - p t))
    let β := (d.off j.val : ℝ) - r3Dot (ofUPV3 (d.n j.val)) (upVert d c)
    let m : R3 := (-α) • ofUPV3 (d.n j.val) - β • r3Cross n (p (t + 1) - p t)
    have hma : r3Dot m (p (t + 1) - p t) = 0 := by
      dsimp [m]
      rw [r3Dot_sub_left, r3Dot_smul_left, r3Dot_smul_left,
        r3Dot_sub_right, hpb_j, hpa_j, sub_self, r3Dot_cross_right]
      ring
    have hmb : r3Dot m (upVert d c - p t) = 0 := by
      dsimp [m, α, β]
      rw [r3Dot_sub_left, r3Dot_smul_left, r3Dot_smul_left,
        r3Dot_sub_right, hpa_j, r3Dot_cross_comm]
      ring
    obtain ⟨μ, hμ⟩ := eq_smul_of_orth_two hα.ne' hna_o hnb_o hma hmb
    have hrel := congrArg (fun v => r3Dot v (y - p t)) hμ
    rw [r3Dot_smul_left, r3Dot_sub_right n y (p t), hhy, hp_plane t, sub_self, mul_zero] at hrel
    dsimp [m] at hrel
    rw [r3Dot_sub_left, r3Dot_smul_left, r3Dot_smul_left,
      r3Dot_sub_right _ y (p t), hpa_j, r3Dot_cross_comm] at hrel
    have hyj : r3Dot (ofUPV3 (d.n j.val)) y ≤ (d.off j.val : ℝ) := hyP j
    nlinarith
  let orient : Nat → ℝ := fun t => r3Dot n (r3Cross (p t - p 0) (y - p 0))
  have hor1 : 0 ≤ orient 1 := hedge 0 (by omega)
  have horL : orient (L - 1) ≤ 0 := by
    have he := hedge (L - 1) (by omega)
    have hpL : p ((L - 1) + 1) = p 0 := by
      dsimp [p]
      rw [show (L - 1) + 1 = L by omega, ← cert_fv_per d i L, Nat.mod_self]
    rw [hpL] at he
    have heq : orient (L - 1) = -r3Dot n (r3Cross (p 0 - p (L - 1)) (y - p (L - 1))) := by
      dsimp [orient]; simp [r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
    linarith
  obtain ⟨t, ht1, htL, hot, hot1⟩ := discrete_ivt orient (L - 2) (by omega) hor1
    (by rwa [show L - 2 + 1 = L - 1 by omega])
  have hA : 0 < r3Dot n (r3Cross (p t - p 0) (p (t + 1) - p 0)) := by
    have h0 := cert_conv_real hc i (t := t) (c := d.fv i.val 0) (by omega) (cert_fv_mem hc i 0)
      (cert_fv_ne hc i (by omega) (by omega) (by omega))
      (cert_fv_ne hc i (by omega) (by omega) (by omega))
    have heq : r3Dot n (r3Cross (p (t + 1) - p t) (p 0 - p t)) =
        r3Dot n (r3Cross (p t - p 0) (p (t + 1) - p 0)) := by
      simp [r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
    linarith
  let A := r3Dot n (r3Cross (p t - p 0) (p (t + 1) - p 0))
  let w0 := r3Dot n (r3Cross (p (t + 1) - p t) (y - p t))
  let w1 := -r3Dot n (r3Cross (p (t + 1) - p 0) (y - p 0))
  let w2 := r3Dot n (r3Cross (p t - p 0) (y - p 0))
  have ⟨hsum, hby⟩ := barycentric_on_plane (hp_plane 0) (hp_plane t) (hp_plane (t + 1)) hhy hA
  refine ⟨⟨t - 1, by omega⟩, w0 / A, w1 / A, w2 / A,
    div_nonneg (hedge t (by omega)) hA.le,
    div_nonneg (by dsimp [w1]; linarith) hA.le,
    div_nonneg hot hA.le, ?_, ?_⟩
  · rw [← add_div, ← add_div, hsum, div_self hA.ne']
  · simpa [show t - 1 + 1 = t by omega, show t - 1 + 2 = t + 1 by omega, p] using hby.symm

/-- Every directed edge `(i, t)` matches a unique reversed edge `(j, u)` (simple vertices). -/
theorem cert_edgeMatch_unique (i j₁ j₂ : Fin 14) {t u₁ u₂ : Nat}
    (ht : t < (d.f i.val).length) (hu₁ : u₁ < (d.f j₁.val).length) (hu₂ : u₂ < (d.f j₂.val).length)
    (hj₁ : j₁ ≠ i) (hj₂ : j₂ ≠ i)
    (h1a : d.fv j₁.val u₁ = d.fv i.val (t + 1)) (h1b : d.fv j₁.val (u₁ + 1) = d.fv i.val t)
    (h2a : d.fv j₂.val u₂ = d.fv i.val (t + 1)) (h2b : d.fv j₂.val (u₂ + 1) = d.fv i.val t) :
    j₁ = j₂ ∧ u₁ = u₂ := by
  have hj_eq : j₁ = j₂ := by
    by_contra hne
    let a := d.fv i.val t
    let b := d.fv i.val (t + 1)
    have ha_nv : a < d.nv := (cert_face_wf hc i).2.2 a (cert_fv_mem hc i t)
    have hai : a ∈ d.f i.val := cert_fv_mem hc i t
    have hbi : b ∈ d.f i.val := cert_fv_mem hc i (t + 1)
    have haj₁ : a ∈ d.f j₁.val := by
      change d.fv i.val t ∈ d.f j₁.val; rw [← h1b]; exact cert_fv_mem hc j₁ (u₁ + 1)
    have hbj₁ : b ∈ d.f j₁.val := by
      change d.fv i.val (t + 1) ∈ d.f j₁.val; rw [← h1a]; exact cert_fv_mem hc j₁ u₁
    have haj₂ : a ∈ d.f j₂.val := by
      change d.fv i.val t ∈ d.f j₂.val; rw [← h2b]; exact cert_fv_mem hc j₂ (u₂ + 1)
    have hbj₂ : b ∈ d.f j₂.val := by
      change d.fv i.val (t + 1) ∈ d.f j₂.val; rw [← h2a]; exact cert_fv_mem hc j₂ u₂
    have hpa : i.val ∈ d.planesAt a ∧ j₁.val ∈ d.planesAt a ∧ j₂.val ∈ d.planesAt a := by
      refine ⟨?_, ?_, ?_⟩ <;> simp [UP.Data.planesAt, List.mem_range, i.isLt, j₁.isLt, j₂.isLt,
        hai, haj₁, haj₂]
    obtain ⟨hlen, hdet_ne⟩ := cert_simple hc ha_nv
    have hnd : (d.planesAt a).Nodup := (List.nodup_range (n := 14)).filter _
    have hsubset : ∀ k ∈ [i.val, j₁.val, j₂.val], k ∈ d.planesAt a := by
      intro k hk
      simp only [List.mem_cons, List.not_mem_nil, or_false] at hk
      rcases hk with rfl | rfl | rfl
      · exact hpa.1
      · exact hpa.2.1
      · exact hpa.2.2
    have hsub3 : ∀ k, k ∈ d.planesAt a → k = i.val ∨ k = j₁.val ∨ k = j₂.val := by
      intro k hk
      have hcard : ({i.val, j₁.val, j₂.val} : Finset Nat).card = 3 := by
        rw [Finset.card_insert_of_notMem, Finset.card_insert_of_notMem, Finset.card_singleton]
        · simp only [Finset.mem_singleton]; exact fun h => hne (Fin.ext h)
        · simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
          exact ⟨fun h => hj₁.symm (Fin.ext h), fun h => hj₂.symm (Fin.ext h)⟩
      have hle : ({i.val, j₁.val, j₂.val} : Finset Nat) ⊆ (d.planesAt a).toFinset := by
        intro x hx
        simp only [Finset.mem_insert, Finset.mem_singleton] at hx
        exact List.mem_toFinset.mpr (hsubset x (by simpa using hx))
      have hcard_p : (d.planesAt a).toFinset.card = 3 := by
        rw [List.toFinset_card_of_nodup hnd, hlen]
      have heq_fs : ({i.val, j₁.val, j₂.val} : Finset Nat) = (d.planesAt a).toFinset :=
        Finset.eq_of_subset_of_card_le hle (by omega)
      have : k ∈ ({i.val, j₁.val, j₂.val} : Finset Nat) := by
        rw [heq_fs]; exact List.mem_toFinset.mpr hk
      simpa using this
    have hv_ne : upVert d b - upVert d a ≠ 0 := by
      intro h0
      have hL := (cert_face_wf hc i).1
      have hmod2 : (t + 2) % (d.f i.val).length < (d.f i.val).length := Nat.mod_lt _ (by omega)
      have hmod1 : (t + 1) % (d.f i.val).length < (d.f i.val).length := Nat.mod_lt _ (by omega)
      have hcv := cert_conv_real hc i (t := t) (c := d.fv i.val ((t + 2) % (d.f i.val).length))
        ht (cert_fv_mem hc i _)
        (fun heq => cert_fv_ne hc i hmod2 ht (mod_add_two_ne_self hL ht) heq)
        (fun heq => by
          have heq' : d.fv i.val ((t + 2) % (d.f i.val).length) =
              d.fv i.val ((t + 1) % (d.f i.val).length) := by
            rw [cert_fv_per d i (t + 1)]; exact heq
          exact cert_fv_ne hc i hmod2 hmod1 (mod_add_two_ne_succ hL ht) heq')
      change 0 < r3Dot _ (r3Cross (upVert d b - upVert d a) _) at hcv
      rw [h0] at hcv
      simp [r3Cross, r3Dot] at hcv
    have horth_p : ∀ k ∈ d.planesAt a, r3Dot (ofUPV3 (d.n k)) (upVert d b - upVert d a) = 0 := by
      intro k hk
      rcases hsub3 k hk with rfl | rfl | rfl
      · rw [r3Dot_sub_right, cert_dot_on_face hc i hbi, cert_dot_on_face hc i hai, sub_self]
      · rw [r3Dot_sub_right, cert_dot_on_face hc j₁ hbj₁, cert_dot_on_face hc j₁ haj₁, sub_self]
      · rw [r3Dot_sub_right, cert_dot_on_face hc j₂ hbj₂, cert_dot_on_face hc j₂ haj₂, sub_self]
    have hmem0 : (d.planesAt a).getD 0 0 ∈ d.planesAt a := by
      rw [getD_eq_getElem' _ _ (by omega)]; exact List.getElem_mem (by omega)
    have hmem1 : (d.planesAt a).getD 1 0 ∈ d.planesAt a := by
      rw [getD_eq_getElem' _ _ (by omega)]; exact List.getElem_mem (by omega)
    have hmem2 : (d.planesAt a).getD 2 0 ∈ d.planesAt a := by
      rw [getD_eq_getElem' _ _ (by omega)]; exact List.getElem_mem (by omega)
    let n0 := ofUPV3 (d.n ((d.planesAt a).getD 0 0))
    let n1 := ofUPV3 (d.n ((d.planesAt a).getD 1 0))
    let n2 := ofUPV3 (d.n ((d.planesAt a).getD 2 0))
    have hdet_r : r3Det n0 n1 n2 ≠ 0 := by
      rw [r3Det_ofUPV3]; exact_mod_cast hdet_ne
    have hmul : Matrix.of (fun r c : Fin 3 => ![n0, n1, n2] r c) *ᵥ (upVert d b - upVert d a) = 0 := by
      ext r
      fin_cases r
      · simpa only [Matrix.mulVec, Matrix.of_apply, dotProduct, Fin.sum_univ_three, r3Dot,
          Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero, Pi.zero_apply] using horth_p _ hmem0
      · simpa only [Matrix.mulVec, Matrix.of_apply, dotProduct, Fin.sum_univ_three, r3Dot,
          Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_zero, Matrix.head_cons,
          Pi.zero_apply] using horth_p _ hmem1
      · simpa only [Matrix.mulVec, Matrix.of_apply, dotProduct, Fin.sum_univ_three, r3Dot,
          Fin.reduceFinMk, Fin.isValue, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons,
          Pi.zero_apply] using horth_p _ hmem2
    have hdet_m : (Matrix.of (fun r c : Fin 3 => ![n0, n1, n2] r c)).det ≠ 0 := by
      have : (Matrix.of (fun r c : Fin 3 => ![n0, n1, n2] r c)).det = r3Det n0 n1 n2 := by
        simp [r3Det, r3Dot, r3Cross, Matrix.det_fin_three, vec3_0, vec3_1, vec3_2]; ring
      rwa [this]
    exact hv_ne (Matrix.eq_zero_of_mulVec_eq_zero hdet_m hmul)
  subst hj_eq
  refine ⟨rfl, ?_⟩
  by_contra hune
  exact cert_fv_ne hc j₁ hu₁ hu₂ hune (h1a.trans h2a.symm)

/-- Divergence identity: the sum of positively weighted face normals over all fan triangles is 0,
hence for every nonzero `x : ℝ³` there exists `i : Fin 14` with `N i · x > 0`. -/
theorem cert_exists_pos_dot {x : R3} (hx : x ≠ 0) :
    ∃ i : Fin 14, 0 < r3Dot ((upToHPoly d).N i) x := by
  let E := Σ i : Fin 14, Fin (d.f i.val).length
  let ea : E → R3 := fun e => upVert d (d.fv e.1.val e.2.val)
  let eb : E → R3 := fun e => upVert d (d.fv e.1.val (e.2.val + 1))
  let flipFun : E → E := fun e =>
    let hex := cert_edgeMatch hc e.1 e.2.val e.2.isLt
    let j := Classical.choose hex
    let u := Classical.choose (Classical.choose_spec hex).2
    ⟨j, ⟨u, (Classical.choose_spec (Classical.choose_spec hex).2).1⟩⟩
  have hflip_spec : ∀ e : E,
      (flipFun e).1 ≠ e.1 ∧
      d.fv (flipFun e).1.val (flipFun e).2.val = d.fv e.1.val (e.2.val + 1) ∧
      d.fv (flipFun e).1.val ((flipFun e).2.val + 1) = d.fv e.1.val e.2.val := by
    intro e
    exact ⟨(Classical.choose_spec (cert_edgeMatch hc e.1 e.2.val e.2.isLt)).1,
      (Classical.choose_spec (Classical.choose_spec (cert_edgeMatch hc e.1 e.2.val e.2.isLt)).2).2.1,
      (Classical.choose_spec (Classical.choose_spec (cert_edgeMatch hc e.1 e.2.val e.2.isLt)).2).2.2⟩
  have hflip_inv : Function.Involutive flipFun := by
    intro e
    have h1 := hflip_spec e
    have h2 := hflip_spec (flipFun e)
    obtain ⟨hj, hu⟩ := cert_edgeMatch_unique hc (flipFun e).1 e.1 (flipFun (flipFun e)).1
      (flipFun e).2.isLt e.2.isLt (flipFun (flipFun e)).2.isLt
      h1.1.symm h2.1 h1.2.2.symm h1.2.1.symm h2.2.1 h2.2.2
    rcases e with ⟨i, t⟩
    rcases he : flipFun (flipFun ⟨i, t⟩) with ⟨i', t'⟩
    rw [he] at hj hu
    dsimp only at hj hu
    subst hj
    have : t' = t := Fin.ext hu.symm
    subst this; rfl
  let flip : E ≃ E := hflip_inv.toPerm
  have hsum_edges : ∑ e : E, r3Cross (ea e) (eb e) = 0 := by
    have hrev : ∑ e : E, r3Cross (ea e) (eb e) = -(∑ e : E, r3Cross (ea e) (eb e)) := by
      calc ∑ e : E, r3Cross (ea e) (eb e)
          = ∑ e : E, r3Cross (ea (flip e)) (eb (flip e)) :=
            (Equiv.sum_comp flip (fun e => r3Cross (ea e) (eb e))).symm
        _ = ∑ e : E, r3Cross (eb e) (ea e) := by
            refine Finset.sum_congr rfl fun e _ => ?_
            have hs := hflip_spec e
            change r3Cross (ea (flipFun e)) (eb (flipFun e)) = r3Cross (eb e) (ea e)
            simp only [ea, eb, hs.2.1, hs.2.2]
        _ = ∑ e : E, -r3Cross (ea e) (eb e) := by
            refine Finset.sum_congr rfl fun e _ => r3Cross_anticomm _ _
        _ = -(∑ e : E, r3Cross (ea e) (eb e)) :=
            Finset.sum_neg_distrib (fun e => r3Cross (ea e) (eb e))
    ext k
    have hk := congrArg (fun v : R3 => v k) hrev
    change (∑ e : E, r3Cross (ea e) (eb e)) k = -((∑ e : E, r3Cross (ea e) (eb e)) k) at hk
    change (∑ e : E, r3Cross (ea e) (eb e)) k = (0 : ℝ)
    linarith
  have hfan_tele : ∀ (i : Fin 14) (m : Nat), m + 2 ≤ (d.f i.val).length →
      ∑ k : Fin m, r3Cross (upVert d (d.fv i.val (k.val + 1)) - upVert d (d.fv i.val 0))
                           (upVert d (d.fv i.val (k.val + 2)) - upVert d (d.fv i.val 0)) =
      r3Cross (upVert d (d.fv i.val (m + 1))) (upVert d (d.fv i.val 0)) +
      ∑ t : Fin (m + 1), r3Cross (upVert d (d.fv i.val t.val))
        (upVert d (d.fv i.val (t.val + 1))) := by
    intro i m _
    induction m with
    | zero =>
      rw [Fin.sum_univ_zero, Fin.sum_univ_one]
      change 0 = r3Cross (upVert d (d.fv i.val 1)) (upVert d (d.fv i.val 0)) +
        r3Cross (upVert d (d.fv i.val 0)) (upVert d (d.fv i.val 1))
      rw [r3Cross_anticomm (upVert d (d.fv i.val 1)) (upVert d (d.fv i.val 0)), neg_add_cancel]
    | succ k ih =>
      rw [Fin.sum_univ_castSucc (n := k)]
      simp only [Fin.val_castSucc, Fin.val_last]
      rw [ih (by omega), Fin.sum_univ_castSucc (n := k + 1), r3Cross_sub_expand]
      simp only [Fin.val_castSucc, Fin.val_last]
      have hcanc : r3Cross (upVert d (d.fv i.val (k + 1))) (upVert d (d.fv i.val 0)) +
          r3Cross (upVert d (d.fv i.val 0)) (upVert d (d.fv i.val (k + 1))) = 0 := by
        rw [r3Cross_anticomm (upVert d (d.fv i.val 0)), add_neg_cancel]
      calc r3Cross (upVert d (d.fv i.val (k + 1))) (upVert d (d.fv i.val 0)) +
            ∑ t : Fin (k + 1), r3Cross (upVert d (d.fv i.val t.val)) (upVert d (d.fv i.val (t.val + 1))) +
            (r3Cross (upVert d (d.fv i.val 0)) (upVert d (d.fv i.val (k + 1))) +
             r3Cross (upVert d (d.fv i.val (k + 1))) (upVert d (d.fv i.val (k + 2))) +
             r3Cross (upVert d (d.fv i.val (k + 2))) (upVert d (d.fv i.val 0)))
          = (r3Cross (upVert d (d.fv i.val (k + 1))) (upVert d (d.fv i.val 0)) +
             r3Cross (upVert d (d.fv i.val 0)) (upVert d (d.fv i.val (k + 1)))) +
            r3Cross (upVert d (d.fv i.val (k + 2))) (upVert d (d.fv i.val 0)) +
            (∑ t : Fin (k + 1), r3Cross (upVert d (d.fv i.val t.val)) (upVert d (d.fv i.val (t.val + 1))) +
             r3Cross (upVert d (d.fv i.val (k + 1))) (upVert d (d.fv i.val (k + 2)))) := by abel
        _ = r3Cross (upVert d (d.fv i.val (k + 2))) (upVert d (d.fv i.val 0)) +
            (∑ t : Fin (k + 1), r3Cross (upVert d (d.fv i.val t.val)) (upVert d (d.fv i.val (t.val + 1))) +
             r3Cross (upVert d (d.fv i.val (k + 1))) (upVert d (d.fv i.val (k + 2)))) := by
          rw [hcanc, zero_add]
  have hsum_tri : ∑ idx : TriIdx d,
      r3Cross (upVert d (triOf d idx).2.1 - upVert d (triOf d idx).1)
              (upVert d (triOf d idx).2.2 - upVert d (triOf d idx).1) = 0 := by
    rw [Fintype.sum_sigma, ← hsum_edges, Fintype.sum_sigma]
    refine Finset.sum_congr rfl fun i _ => ?_
    have hL := (cert_face_wf hc i).1
    have htele := hfan_tele i ((d.f i.val).length - 2) (by omega)
    dsimp only [triOf]
    rw [htele]
    let m := (d.f i.val).length - 2
    have hm : (d.f i.val).length = (m + 1) + 1 := by omega
    have hfvL : d.fv i.val ((m + 1) + 1) = d.fv i.val 0 := by
      rw [← hm, ← cert_fv_per d i (d.f i.val).length, Nat.mod_self]
    have heq_s : ∑ t : Fin (d.f i.val).length,
        r3Cross (upVert d (d.fv i.val t.val)) (upVert d (d.fv i.val (t.val + 1))) =
        ∑ t : Fin ((m + 1) + 1),
          r3Cross (upVert d (d.fv i.val t.val)) (upVert d (d.fv i.val (t.val + 1))) :=
      Fintype.sum_equiv (finCongr hm) _ _ (fun t => by simp [finCongr])
    change r3Cross (upVert d (d.fv i.val (m + 1))) (upVert d (d.fv i.val 0)) +
        ∑ t : Fin (m + 1), r3Cross (upVert d (d.fv i.val t.val))
          (upVert d (d.fv i.val (t.val + 1))) =
      ∑ t : Fin (d.f i.val).length,
        r3Cross (upVert d (d.fv i.val t.val)) (upVert d (d.fv i.val (t.val + 1)))
    rw [heq_s, Fin.sum_univ_castSucc (n := m + 1)]
    simp only [Fin.val_last, Fin.val_castSucc, hfvL]
    rw [add_comm]
  let lam : TriIdx d → ℝ := fun idx =>
    r3Dot (ofUPV3 (d.n idx.1.val))
      (r3Cross (upVert d (triOf d idx).2.1 - upVert d (triOf d idx).1)
               (upVert d (triOf d idx).2.2 - upVert d (triOf d idx).1)) /
    r3Norm2 (ofUPV3 (d.n idx.1.val))
  have hlam_pos : ∀ idx : TriIdx d, 0 < lam idx := by
    intro idx
    have hL := (cert_face_wf hc idx.1).1
    have hcv := cert_conv_real hc idx.1 (t := idx.2.val + 1) (c := d.fv idx.1.val 0)
      (by omega) (cert_fv_mem hc idx.1 0)
      (cert_fv_ne hc idx.1 (by omega) (by omega) (by omega))
      (cert_fv_ne hc idx.1 (by omega) (by omega) (by omega))
    have heq : r3Dot (ofUPV3 (d.n idx.1.val))
        (r3Cross (upVert d (triOf d idx).2.1 - upVert d (triOf d idx).1)
                 (upVert d (triOf d idx).2.2 - upVert d (triOf d idx).1)) =
        r3Dot (ofUPV3 (d.n idx.1.val))
          (r3Cross (upVert d (d.fv idx.1.val (idx.2.val + 2)) - upVert d (d.fv idx.1.val (idx.2.val + 1)))
                   (upVert d (d.fv idx.1.val 0) - upVert d (d.fv idx.1.val (idx.2.val + 1)))) := by
      dsimp [triOf]; simp [r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
    exact div_pos (by linarith) (r3Norm2_pos (cert_normal_ne_zero hc idx.1))
  have hsum_lam : ∑ idx : TriIdx d, lam idx * r3Dot ((upToHPoly d).N idx.1) x = 0 := by
    have hpar : ∀ idx : TriIdx d,
        r3Cross (upVert d (triOf d idx).2.1 - upVert d (triOf d idx).1)
                (upVert d (triOf d idx).2.2 - upVert d (triOf d idx).1) =
        lam idx • (upToHPoly d).N idx.1 := fun idx =>
      r3Cross_parallel_of_plane (cert_normal_ne_zero hc idx.1)
        (cert_dot_on_face hc idx.1 (cert_fv_mem hc idx.1 0))
        (cert_dot_on_face hc idx.1 (cert_fv_mem hc idx.1 (idx.2.val + 1)))
        (cert_dot_on_face hc idx.1 (cert_fv_mem hc idx.1 (idx.2.val + 2)))
    have hdot0 : r3Dot (∑ idx : TriIdx d, lam idx • (upToHPoly d).N idx.1) x = 0 := by
      have : ∑ idx : TriIdx d, lam idx • (upToHPoly d).N idx.1 = 0 := by
        rw [← hsum_tri]; exact Finset.sum_congr rfl fun idx _ => (hpar idx).symm
      rw [this, r3Dot_zero_left]
    have hdist : ∀ s : Finset (TriIdx d),
        r3Dot (∑ idx ∈ s, lam idx • (upToHPoly d).N idx.1) x =
        ∑ idx ∈ s, lam idx * r3Dot ((upToHPoly d).N idx.1) x := by
      intro s
      induction s using Finset.induction_on with
      | empty => simp [r3Dot_zero_left]
      | @insert a s ha ih =>
        rw [Finset.sum_insert ha, Finset.sum_insert ha, r3Dot_add_left, r3Dot_smul_left, ih]
    rw [← hdist Finset.univ]; exact hdot0
  by_contra hall
  push Not at hall
  have hzero : ∀ idx : TriIdx d, r3Dot ((upToHPoly d).N idx.1) x = 0 := by
    intro idx
    have hle_sum : ∑ j : TriIdx d, lam j * r3Dot ((upToHPoly d).N j.1) x ≤
        lam idx * r3Dot ((upToHPoly d).N idx.1) x := by
      have hterm : ∀ j : TriIdx d, lam j * r3Dot ((upToHPoly d).N j.1) x ≤ 0 := fun j =>
        mul_nonpos_of_nonneg_of_nonpos (hlam_pos j).le (hall j.1)
      have := Finset.single_le_sum (fun j _ => neg_nonneg.mpr (hterm j)) (Finset.mem_univ idx)
      simp only [Finset.sum_neg_distrib] at this
      linarith
    have h0 : lam idx * r3Dot ((upToHPoly d).N idx.1) x = 0 :=
      le_antisymm (mul_nonpos_of_nonneg_of_nonpos (hlam_pos idx).le (hall idx.1)) (by linarith)
    exact (mul_eq_zero.mp h0).resolve_left (hlam_pos idx).ne'
  have hall0 : ∀ i : Fin 14, r3Dot (ofUPV3 (d.n i.val)) x = 0 := fun i =>
    hzero ⟨i, ⟨0, by have := (cert_face_wf hc i).1; omega⟩⟩
  have hnv_pos : 0 < d.nv :=
    lt_of_le_of_lt (Nat.zero_le _) ((cert_face_wf hc ⟨0, by omega⟩).2.2 _
      (cert_fv_mem hc ⟨0, by omega⟩ 0))
  obtain ⟨hlen, hdet_ne⟩ := cert_simple hc hnv_pos
  have hmem_lt : ∀ r < 3, (d.planesAt 0).getD r 0 < 14 := by
    intro r hr
    have hm : (d.planesAt 0).getD r 0 ∈ d.planesAt 0 := by
      rw [getD_eq_getElem' _ _ (by omega)]; exact List.getElem_mem (by omega)
    exact List.mem_range.mp (List.mem_filter.mp hm).1
  let n0 := ofUPV3 (d.n ((d.planesAt 0).getD 0 0))
  let n1 := ofUPV3 (d.n ((d.planesAt 0).getD 1 0))
  let n2 := ofUPV3 (d.n ((d.planesAt 0).getD 2 0))
  have hmul : Matrix.of (fun r c : Fin 3 => ![n0, n1, n2] r c) *ᵥ x = 0 := by
    ext r
    fin_cases r
    · simpa only [Matrix.mulVec, Matrix.of_apply, dotProduct, Fin.sum_univ_three, r3Dot,
        Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero, Pi.zero_apply] using
          hall0 ⟨_, hmem_lt 0 (by omega)⟩
    · simpa only [Matrix.mulVec, Matrix.of_apply, dotProduct, Fin.sum_univ_three, r3Dot,
        Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_zero, Matrix.head_cons,
        Pi.zero_apply] using hall0 ⟨_, hmem_lt 1 (by omega)⟩
    · simpa only [Matrix.mulVec, Matrix.of_apply, dotProduct, Fin.sum_univ_three, r3Dot,
        Fin.reduceFinMk, Fin.isValue, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons,
        Pi.zero_apply] using hall0 ⟨_, hmem_lt 2 (by omega)⟩
  have hdet_m : (Matrix.of (fun r c : Fin 3 => ![n0, n1, n2] r c)).det ≠ 0 := by
    have : (Matrix.of (fun r c : Fin 3 => ![n0, n1, n2] r c)).det = r3Det n0 n1 n2 := by
      simp [r3Det, r3Dot, r3Cross, Matrix.det_fin_three, vec3_0, vec3_1, vec3_2]; ring
    rw [this, r3Det_ofUPV3]; exact_mod_cast hdet_ne
  exact hx (Matrix.eq_zero_of_mulVec_eq_zero hdet_m hmul)

/-- Radial gauge partition: `(upToHPoly d).toSet = ⋃ idx : TriIdx d, coneOf d idx`. -/
theorem cert_toSet_eq_union :
    (upToHPoly d).toSet = ⋃ idx : TriIdx d, coneOf d idx := by
  apply Set.Subset.antisymm
  · intro x hx
    by_cases h0 : x = 0
    · subst h0
      have hL := (cert_face_wf hc ⟨0, by omega⟩).1
      refine Set.mem_iUnion.mpr ⟨⟨⟨0, by omega⟩, ⟨0, by omega⟩⟩, 0, ⟨le_rfl, le_rfl, le_rfl, by norm_num⟩, ?_⟩
      simp [tetMap]
    · obtain ⟨i₀, hi₀⟩ := cert_exists_pos_dot hc h0
      let γf : Fin 14 → ℝ := fun i => r3Dot ((upToHPoly d).N i) x / (upToHPoly d).h i
      obtain ⟨im, _, hmax⟩ := Finset.exists_max_image Finset.univ γf ⟨i₀, Finset.mem_univ i₀⟩
      let γ := γf im
      have hγ_pos : 0 < γ := by
        have hhi : (0 : ℝ) < (upToHPoly d).h i₀ := by
          change (0 : ℝ) < (d.off i₀.val : ℝ); exact_mod_cast cert_origin hc i₀
        exact lt_of_lt_of_le (div_pos hi₀ hhi) (hmax i₀ (Finset.mem_univ i₀))
      have hγ_le : γ ≤ 1 := by
        have hhi : (0 : ℝ) < (upToHPoly d).h im := by
          change (0 : ℝ) < (d.off im.val : ℝ); exact_mod_cast cert_origin hc im
        exact (div_le_one hhi).mpr (hx im)
      let y : R3 := γ⁻¹ • x
      have hyP : y ∈ (upToHPoly d).toSet := by
        intro j
        have hhj : (0 : ℝ) < (upToHPoly d).h j := by
          change (0 : ℝ) < (d.off j.val : ℝ); exact_mod_cast cert_origin hc j
        have hle := hmax j (Finset.mem_univ j)
        rw [r3Dot_smul_right]
        have := (div_le_iff₀ hhj).mp hle
        calc γ⁻¹ * r3Dot ((upToHPoly d).N j) x ≤ γ⁻¹ * (γ * (upToHPoly d).h j) := by gcongr
          _ = (upToHPoly d).h j := by rw [← mul_assoc, inv_mul_cancel₀ hγ_pos.ne', one_mul]
      have hyH : r3Dot ((upToHPoly d).N im) y = (upToHPoly d).h im := by
        have hhi : (0 : ℝ) < (upToHPoly d).h im := by
          change (0 : ℝ) < (d.off im.val : ℝ); exact_mod_cast cert_origin hc im
        rw [r3Dot_smul_right]
        dsimp [γ, γf]
        have hnx : r3Dot ((upToHPoly d).N im) x ≠ 0 := by
          intro hz; simp [γ, γf, hz] at hγ_pos
        field_simp [hhi.ne', hnx]
      obtain ⟨k, c0, c1, c2, hc0, hc1, hc2, hcs, hy_eq⟩ := cert_face_fan_cover hc im hyP hyH
      refine Set.mem_iUnion.mpr ⟨⟨im, k⟩, vec3 (γ * c0) (γ * c1) (γ * c2),
        ⟨mul_nonneg hγ_pos.le hc0, mul_nonneg hγ_pos.le hc1, mul_nonneg hγ_pos.le hc2,
          by simp only [vec3_0, vec3_1, vec3_2]; nlinarith⟩, ?_⟩
      change (γ * c0) • upVert d (d.fv im.val 0) + (γ * c1) • upVert d (d.fv im.val (k.val + 1)) +
        (γ * c2) • upVert d (d.fv im.val (k.val + 2)) = x
      calc _ = γ • (c0 • upVert d (d.fv im.val 0) + c1 • upVert d (d.fv im.val (k.val + 1)) +
            c2 • upVert d (d.fv im.val (k.val + 2))) := by ext r; simp; ring
        _ = γ • y := by rw [← hy_eq]
        _ = x := by simp [y, smul_smul, mul_inv_cancel₀ hγ_pos.ne']
  · exact Set.iUnion_subset fun idx => cert_cone_subset hc idx

/-- Distinct fan cones intersect in sets of Lebesgue measure zero. -/
theorem cert_cones_ae_disjoint (idx₁ idx₂ : TriIdx d) (hne : idx₁ ≠ idx₂) :
    volume (coneOf d idx₁ ∩ coneOf d idx₂) = 0 := by
  by_cases hi : idx₁.1 = idx₂.1
  · cases idx₁ with | mk i k₁ =>
    cases idx₂ with | mk i' k₂ =>
    dsimp only at hi; subst hi
    have hk_ne : k₁ ≠ k₂ := fun h => hne (by subst h; rfl)
    suffices hord : ∀ (a b : Fin ((d.f i.val).length - 2)), a.val < b.val →
        volume (coneOf d ⟨i, a⟩ ∩ coneOf d ⟨i, b⟩) = 0 by
      rcases lt_or_gt_of_ne (fun h => hk_ne (Fin.ext h)) with hlt | hgt
      · exact hord k₁ k₂ hlt
      · rw [Set.inter_comm]; exact hord k₂ k₁ hgt
    intro a b hab
    let L := (d.f i.val).length
    have hL : 3 ≤ L := (cert_face_wf hc i).1
    let p : Nat → R3 := fun t => upVert d (d.fv i.val t)
    let nray : R3 := r3Cross (p 0) (p (b.val + 1))
    have hdet_ray : 0 < r3Det (p 0) (p (b.val + 1)) (p (b.val + 2)) :=
      cert_cone_det_pos hc ⟨i, b⟩
    have hnray_ne : nray ≠ 0 := by
      intro h0
      have h1 : r3Dot nray (p (b.val + 2)) = r3Det (p 0) (p (b.val + 1)) (p (b.val + 2)) := by
        dsimp [nray]; rw [r3Det, r3Dot_cross_comm, r3Dot_cross_cycle]
      rw [h0, r3Dot_zero_left] at h1
      linarith
    have hsub : coneOf d ⟨i, a⟩ ∩ coneOf d ⟨i, b⟩ ⊆ {x : R3 | r3Dot nray x = 0} := by
      rintro x ⟨⟨c, ⟨hc0, hc1, hc2, _⟩, rfl⟩, ⟨e, ⟨he0, he1, he2, _⟩, heq⟩⟩
      have hor : ∀ s t : Nat, 1 ≤ s → s < t → t ≤ L - 1 →
          0 < r3Det (p 0) (p s) (p t) := by
        intro s t hs hst ht
        rw [r3Det_on_plane (cert_normal_ne_zero hc i)
          (cert_dot_on_face hc i (cert_fv_mem hc i 0))
          (cert_dot_on_face hc i (cert_fv_mem hc i s))
          (cert_dot_on_face hc i (cert_fv_mem hc i t))]
        have hh_pos : (0 : ℝ) < (d.off i.val : ℝ) := by exact_mod_cast cert_origin hc i
        apply mul_pos (div_pos hh_pos (r3Norm2_pos (cert_normal_ne_zero hc i)))
        refine convex_polygon_orient_pos (ofUPV3 (d.n i.val)) p L hL
          (fun m => by dsimp [p]; rw [cert_fv_per d i m])
          (fun m hm s' hs' h1 h2 => cert_conv_real hc i hm (cert_fv_mem hc i s')
            (cert_fv_ne hc i hs' hm h1)
            (fun hEq => by
              have hmod1 : (m + 1) % L < L := Nat.mod_lt _ (by omega)
              have hEq' : d.fv i.val s' = d.fv i.val ((m + 1) % L) := by
                rw [cert_fv_per d i (m + 1)]; exact hEq
              exact cert_fv_ne hc i hs' hmod1 h2 hEq'))
          ⟨(d.off i.val : ℝ), fun m => cert_dot_on_face hc i (cert_fv_mem hc i m)⟩
          hs hst ht
      have hdot_det : ∀ z : R3, r3Dot nray z = r3Det (p 0) (p (b.val + 1)) z := fun z => by
        dsimp [nray]; rw [r3Det, r3Dot_cross_comm, r3Dot_cross_cycle]
      have hle0 : r3Dot nray (tetMap (p 0) (p (a.val + 1)) (p (a.val + 2)) c) ≤ 0 := by
        change r3Dot nray (c 0 • p 0 + c 1 • p (a.val + 1) + c 2 • p (a.val + 2)) ≤ 0
        rw [r3Dot_add_right, r3Dot_add_right, r3Dot_smul_right, r3Dot_smul_right, r3Dot_smul_right,
          r3Dot_cross_left, mul_zero, zero_add]
        have hd1 : r3Dot nray (p (a.val + 1)) < 0 := by
          rw [hdot_det]
          have hswap : r3Det (p 0) (p (b.val + 1)) (p (a.val + 1)) =
              -r3Det (p 0) (p (a.val + 1)) (p (b.val + 1)) := by
            simp [r3Det, r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
          linarith [hor (a.val + 1) (b.val + 1) (by omega) (by omega) (by omega)]
        have hd2 : r3Dot nray (p (a.val + 2)) ≤ 0 := by
          by_cases heab : a.val + 2 = b.val + 1
          · rw [heab]; dsimp [nray]; rw [r3Dot_cross_right]
          · rw [hdot_det]
            have hswap : r3Det (p 0) (p (b.val + 1)) (p (a.val + 2)) =
                -r3Det (p 0) (p (a.val + 2)) (p (b.val + 1)) := by
              simp [r3Det, r3Dot, r3Cross, vec3_0, vec3_1, vec3_2]; ring
            linarith [hor (a.val + 2) (b.val + 1) (by omega) (by omega) (by omega)]
        nlinarith
      have hge0 : 0 ≤ r3Dot nray (tetMap (p 0) (p (b.val + 1)) (p (b.val + 2)) e) := by
        change 0 ≤ r3Dot nray (e 0 • p 0 + e 1 • p (b.val + 1) + e 2 • p (b.val + 2))
        rw [r3Dot_add_right, r3Dot_add_right, r3Dot_smul_right, r3Dot_smul_right, r3Dot_smul_right,
          r3Dot_cross_left, mul_zero, zero_add, r3Dot_cross_right, mul_zero, zero_add, hdot_det]
        exact mul_nonneg he2 hdet_ray.le
      have heq' : tetMap (p 0) (p (b.val + 1)) (p (b.val + 2)) e =
          tetMap (p 0) (p (a.val + 1)) (p (a.val + 2)) c := heq
      rw [heq'] at hge0
      exact le_antisymm hle0 hge0
    exact measure_mono_null hsub (hyperplane_volume_zero nray hnray_ne 0)
  · let nsep : R3 := (d.off idx₂.1.val : ℝ) • ofUPV3 (d.n idx₁.1.val) -
                     (d.off idx₁.1.val : ℝ) • ofUPV3 (d.n idx₂.1.val)
    have hnsep_ne : nsep ≠ 0 := by
      intro h0
      have hh1 : (0 : ℝ) < (d.off idx₁.1.val : ℝ) := by exact_mod_cast cert_origin hc idx₁.1
      have hh2 : (0 : ℝ) < (d.off idx₂.1.val : ℝ) := by exact_mod_cast cert_origin hc idx₂.1
      obtain ⟨w, hw1, hw2⟩ := cert_facesDistinct hc hi
      have hdot := congrArg (fun v => r3Dot v (upVert d w)) h0
      rw [r3Dot_zero_left] at hdot
      dsimp [nsep] at hdot
      rw [r3Dot_sub_left, r3Dot_smul_left, r3Dot_smul_left, cert_dot_on_face hc idx₁.1 hw1] at hdot
      have hlt := cert_dot_lt_of_not_mem hc idx₂.1 ((cert_face_wf hc idx₁.1).2.2 w hw1) hw2
      nlinarith
    have hsub : coneOf d idx₁ ∩ coneOf d idx₂ ⊆ {x : R3 | r3Dot nsep x = 0} := by
      rintro x ⟨hx1, hx2⟩
      have hratio_le : ∀ (a b : TriIdx d), x ∈ coneOf d a →
          r3Dot (ofUPV3 (d.n b.1.val)) x / (d.off b.1.val : ℝ) ≤
          r3Dot (ofUPV3 (d.n a.1.val)) x / (d.off a.1.val : ℝ) := by
        rintro a b ⟨c, ⟨hc0, hc1, hc2, _⟩, rfl⟩
        have hha : (0 : ℝ) < (d.off a.1.val : ℝ) := by exact_mod_cast cert_origin hc a.1
        have hhb : (0 : ℝ) < (d.off b.1.val : ℝ) := by exact_mod_cast cert_origin hc b.1
        have hs1 : r3Dot (ofUPV3 (d.n a.1.val))
            (c 0 • upVert d (triOf d a).1 + c 1 • upVert d (triOf d a).2.1 +
              c 2 • upVert d (triOf d a).2.2) / (d.off a.1.val : ℝ) = c 0 + c 1 + c 2 := by
          dsimp only [triOf]
          rw [r3Dot_add_right, r3Dot_add_right, r3Dot_smul_right, r3Dot_smul_right, r3Dot_smul_right,
            cert_dot_on_face hc a.1 (cert_fv_mem hc a.1 0),
            cert_dot_on_face hc a.1 (cert_fv_mem hc a.1 (a.2.val + 1)),
            cert_dot_on_face hc a.1 (cert_fv_mem hc a.1 (a.2.val + 2))]
          field_simp [hha.ne']
        change r3Dot (ofUPV3 (d.n b.1.val))
            (c 0 • upVert d (triOf d a).1 + c 1 • upVert d (triOf d a).2.1 +
              c 2 • upVert d (triOf d a).2.2) / (d.off b.1.val : ℝ) ≤
          r3Dot (ofUPV3 (d.n a.1.val))
            (c 0 • upVert d (triOf d a).1 + c 1 • upVert d (triOf d a).2.1 +
              c 2 • upVert d (triOf d a).2.2) / (d.off a.1.val : ℝ)
        rw [hs1, div_le_iff₀ hhb, r3Dot_add_right, r3Dot_add_right, r3Dot_smul_right,
          r3Dot_smul_right, r3Dot_smul_right]
        dsimp only [triOf]
        have ha' := cert_dot_le hc b.1 ((cert_face_wf hc a.1).2.2 _ (cert_fv_mem hc a.1 0))
        have hb' := cert_dot_le hc b.1 ((cert_face_wf hc a.1).2.2 _ (cert_fv_mem hc a.1 (a.2.val + 1)))
        have hc' := cert_dot_le hc b.1 ((cert_face_wf hc a.1).2.2 _ (cert_fv_mem hc a.1 (a.2.val + 2)))
        nlinarith
      have hratio : r3Dot (ofUPV3 (d.n idx₁.1.val)) x / (d.off idx₁.1.val : ℝ) =
          r3Dot (ofUPV3 (d.n idx₂.1.val)) x / (d.off idx₂.1.val : ℝ) :=
        le_antisymm (hratio_le idx₂ idx₁ hx2) (hratio_le idx₁ idx₂ hx1)
      have hh1 : (0 : ℝ) < (d.off idx₁.1.val : ℝ) := by exact_mod_cast cert_origin hc idx₁.1
      have hh2 : (0 : ℝ) < (d.off idx₂.1.val : ℝ) := by exact_mod_cast cert_origin hc idx₂.1
      rw [div_eq_div_iff hh1.ne' hh2.ne'] at hratio
      show r3Dot nsep x = 0
      dsimp [nsep]; rw [r3Dot_sub_left, r3Dot_smul_left, r3Dot_smul_left]; linarith
    exact measure_mono_null hsub (hyperplane_volume_zero nsep hnsep_ne 0)

theorem cert_isCompact : IsCompact (upToHPoly d).toSet := by
  rw [cert_toSet_eq_union hc]
  exact isCompact_iUnion fun idx => isCompact_tet _ _ _

theorem cert_isBounded : Bornology.IsBounded (upToHPoly d).toSet :=
  (cert_isCompact hc).isBounded

theorem cert_polyVol_eq : polyVol (upToHPoly d).toSet = (d.S : ℝ) / (6 * (d.D : ℝ) ^ 3) := by
  have hD_pos : (0 : ℝ) < (d.D : ℝ) := by exact_mod_cast cert_D_pos hc
  rw [cert_toSet_eq_union hc]
  have hunion : (⋃ idx : TriIdx d, coneOf d idx) = ⋃ idx ∈ (Finset.univ : Finset (TriIdx d)), coneOf d idx := by
    simp
  rw [hunion, polyVol_biUnion_ae_disjoint Finset.univ (coneOf d)
    (fun idx _ => measurableSet_tet _ _ _)
    (fun idx _ => (isCompact_tet _ _ _).measure_lt_top.ne)
    (fun i _ j _ hij => cert_cones_ae_disjoint hc i j hij)]
  have hterm : ∀ idx : TriIdx d,
      polyVol (coneOf d idx) = (d.tdet (triOf d idx) : ℝ) / (6 * (d.D : ℝ) ^ 3) := by
    intro idx
    rw [coneOf, polyVol_tet (cert_cone_det_pos hc idx), upVert_det_eq d (cert_D_pos hc)]
    simp [UP.Data.tdet]; ring
  simp_rw [hterm, ← Finset.sum_div]
  congr 1
  rw [UP.Data.S, foldl_add_eq_sum, zero_add, Int.cast_list_sum, List.map_map]
  simpa [Function.comp_def] using (sum_tris_eq_sum_triIdx d (fun t => (d.tdet t : ℝ))).symm

theorem cert_polyVol_pos : 0 < polyVol (upToHPoly d).toSet := by
  rw [cert_polyVol_eq hc]
  have hS : (0 : ℝ) < (d.S : ℝ) := by exact_mod_cast (cert_centroidOK hc).1
  have hD : (0 : ℝ) < (d.D : ℝ) := by exact_mod_cast cert_D_pos hc
  positivity

theorem cert_integral_eq :
    ∫ x in (upToHPoly d).toSet, x = (1 / (24 * (d.D : ℝ) ^ 4)) • ofUPV3 d.M := by
  have hD_pos : (0 : ℝ) < (d.D : ℝ) := by exact_mod_cast cert_D_pos hc
  rw [cert_toSet_eq_union hc]
  have hunion : (⋃ idx : TriIdx d, coneOf d idx) = ⋃ idx ∈ (Finset.univ : Finset (TriIdx d)), coneOf d idx := by
    simp
  rw [hunion, setIntegral_biUnion_ae_disjoint Finset.univ (coneOf d) (fun x : R3 => x)
    (fun idx _ => measurableSet_tet _ _ _)
    (fun idx _ => continuous_id.continuousOn.integrableOn_compact (isCompact_tet _ _ _))
    (fun i _ j _ hij => cert_cones_ae_disjoint hc i j hij)]
  have hterm : ∀ idx : TriIdx d,
      ∫ x in coneOf d idx, x =
      (1 / (24 * (d.D : ℝ) ^ 4)) •
        ofUPV3 (UP.smul (d.tdet (triOf d idx))
          (UP.add3 (d.x (triOf d idx).1) (d.x (triOf d idx).2.1) (d.x (triOf d idx).2.2))) := by
    intro idx
    rw [coneOf, setIntegral_tet (cert_cone_det_pos hc idx), upVert_det_eq d (cert_D_pos hc),
      ofUPV3_smul, ofUPV3_add3]
    simp only [upVert, UP.Data.tdet]
    ext r
    simp only [Pi.smul_apply, Pi.add_apply, smul_eq_mul]
    field_simp [hD_pos.ne']
  simp_rw [hterm, ← Finset.smul_sum]
  congr 1
  have hM := foldl_vadd_eq_sum d.tris
    (fun t => UP.smul (d.tdet t) (UP.add3 (d.x t.1) (d.x t.2.1) (d.x t.2.2))) (0, 0, 0)
  rw [UP.Data.M, hM, ofUPV3_zero, zero_add]
  exact (sum_tris_eq_sum_triIdx d
    (fun t => ofUPV3 (UP.smul (d.tdet t) (UP.add3 (d.x t.1) (d.x t.2.1) (d.x t.2.2))))).symm

theorem cert_centroid_eq : centroid (upToHPoly d).toSet = (d.E : ℝ)⁻¹ • ofUPV3 d.G := by
  have hS : (0 : ℝ) < (d.S : ℝ) := by exact_mod_cast (cert_centroidOK hc).1
  have hD : (0 : ℝ) < (d.D : ℝ) := by exact_mod_cast cert_D_pos hc
  have hE : (0 : ℝ) < (d.E : ℝ) := by exact_mod_cast cert_E_pos hc
  have hOK := congrArg ofUPV3 (cert_centroidOK hc).2
  rw [ofUPV3_smul, ofUPV3_smul] at hOK
  unfold centroid
  rw [cert_polyVol_eq hc, cert_integral_eq hc, smul_smul]
  have hM_eq : ofUPV3 d.M = ((4 * d.S * d.D : ℝ) / (d.E : ℝ)) • ofUPV3 d.G := by
    have : (d.E : ℝ) • ofUPV3 d.M = (4 * (d.S : ℝ) * (d.D : ℝ)) • ofUPV3 d.G := by
      simpa [Int.cast_mul] using hOK
    calc ofUPV3 d.M = (d.E : ℝ)⁻¹ • ((d.E : ℝ) • ofUPV3 d.M) := by
          rw [smul_smul, inv_mul_cancel₀ hE.ne', one_smul]
      _ = (d.E : ℝ)⁻¹ • ((4 * (d.S : ℝ) * (d.D : ℝ)) • ofUPV3 d.G) := by rw [this]
      _ = ((4 * (d.S : ℝ) * (d.D : ℝ)) / (d.E : ℝ)) • ofUPV3 d.G := by
          rw [smul_smul, div_eq_inv_mul]
  rw [hM_eq, smul_smul]
  congr 1
  field_simp [hS.ne', hD.ne', hE.ne']
  norm_num

theorem cert_irredundant : (upToHPoly d).Irredundant := by
  refine ⟨cert_normal_ne_zero hc, fun i => ?_⟩
  let x₀ : R3 := (1 / 3 : ℝ) •
    (upVert d (d.fv i.val 0) + upVert d (d.fv i.val 1) + upVert d (d.fv i.val 2))
  refine ⟨x₀, ?_, fun j hji => ?_⟩
  · change r3Dot (ofUPV3 (d.n i.val)) x₀ = (d.off i.val : ℝ)
    dsimp [x₀]
    rw [r3Dot_smul_right, r3Dot_add_right, r3Dot_add_right,
      cert_dot_on_face hc i (cert_fv_mem hc i 0),
      cert_dot_on_face hc i (cert_fv_mem hc i 1),
      cert_dot_on_face hc i (cert_fv_mem hc i 2)]
    ring
  · have hle0 := cert_dot_le hc j ((cert_face_wf hc i).2.2 _ (cert_fv_mem hc i 0))
    have hle1 := cert_dot_le hc j ((cert_face_wf hc i).2.2 _ (cert_fv_mem hc i 1))
    have hle2 := cert_dot_le hc j ((cert_face_wf hc i).2.2 _ (cert_fv_mem hc i 2))
    have hnot_all : ¬ (d.fv i.val 0 ∈ d.f j.val ∧ d.fv i.val 1 ∈ d.f j.val ∧
        d.fv i.val 2 ∈ d.f j.val) := by
      rintro ⟨h0j, h1j, h2j⟩
      have hL := (cert_face_wf hc i).1
      have harea := cert_conv_real hc i (t := 0) (c := d.fv i.val 2) (by omega)
        (cert_fv_mem hc i 2)
        (cert_fv_ne hc i (by omega) (by omega) (by omega))
        (cert_fv_ne hc i (by omega) (by omega) (by omega))
      have ha_i : r3Dot (ofUPV3 (d.n i.val)) (upVert d (d.fv i.val 1) - upVert d (d.fv i.val 0)) = 0 := by
        rw [r3Dot_sub_right, cert_dot_on_face hc i (cert_fv_mem hc i 1),
          cert_dot_on_face hc i (cert_fv_mem hc i 0), sub_self]
      have hb_i : r3Dot (ofUPV3 (d.n i.val)) (upVert d (d.fv i.val 2) - upVert d (d.fv i.val 0)) = 0 := by
        rw [r3Dot_sub_right, cert_dot_on_face hc i (cert_fv_mem hc i 2),
          cert_dot_on_face hc i (cert_fv_mem hc i 0), sub_self]
      have ha : r3Dot (ofUPV3 (d.n j.val)) (upVert d (d.fv i.val 1) - upVert d (d.fv i.val 0)) = 0 := by
        rw [r3Dot_sub_right, cert_dot_on_face hc j h1j, cert_dot_on_face hc j h0j, sub_self]
      have hb : r3Dot (ofUPV3 (d.n j.val)) (upVert d (d.fv i.val 2) - upVert d (d.fv i.val 0)) = 0 := by
        rw [r3Dot_sub_right, cert_dot_on_face hc j h2j, cert_dot_on_face hc j h0j, sub_self]
      obtain ⟨lam, hlam⟩ := eq_smul_of_orth_two harea.ne' ha_i hb_i ha hb
      have hheq : (d.off j.val : ℝ) = lam * (d.off i.val : ℝ) := by
        rw [← cert_dot_on_face hc j h0j, hlam, r3Dot_smul_left,
          cert_dot_on_face hc i (cert_fv_mem hc i 0)]
      have hlam_pos : 0 < lam := by
        have hi_pos : (0 : ℝ) < (d.off i.val : ℝ) := by exact_mod_cast cert_origin hc i
        have hj_pos : (0 : ℝ) < (d.off j.val : ℝ) := by exact_mod_cast cert_origin hc j
        nlinarith
      obtain ⟨w, hwi, hwj⟩ := cert_facesDistinct hc hji.symm
      have hw_eq : r3Dot (ofUPV3 (d.n j.val)) (upVert d w) = (d.off j.val : ℝ) := by
        rw [hlam, hheq, r3Dot_smul_left, cert_dot_on_face hc i hwi]
      have hlt := cert_dot_lt_of_not_mem hc j ((cert_face_wf hc i).2.2 w hwi) hwj
      linarith
    change r3Dot (ofUPV3 (d.n j.val)) x₀ < (d.off j.val : ℝ)
    dsimp [x₀]
    rw [r3Dot_smul_right, r3Dot_add_right, r3Dot_add_right]
    by_cases h0j : d.fv i.val 0 ∈ d.f j.val
    · by_cases h1j : d.fv i.val 1 ∈ d.f j.val
      · have h2j : d.fv i.val 2 ∉ d.f j.val := fun h => hnot_all ⟨h0j, h1j, h⟩
        have hlt := cert_dot_lt_of_not_mem hc j ((cert_face_wf hc i).2.2 _ (cert_fv_mem hc i 2)) h2j
        linarith
      · have hlt := cert_dot_lt_of_not_mem hc j ((cert_face_wf hc i).2.2 _ (cert_fv_mem hc i 1)) h1j
        linarith
    · have hlt := cert_dot_lt_of_not_mem hc j ((cert_face_wf hc i).2.2 _ (cert_fv_mem hc i 0)) h0j
      linarith

theorem cert_centroid_strict (i : Fin 14) :
    r3Dot ((upToHPoly d).N i) (centroid (upToHPoly d).toSet) < (upToHPoly d).h i := by
  have hE : (0 : ℝ) < (d.E : ℝ) := by exact_mod_cast cert_E_pos hc
  have hsi : (0 : ℝ) < (d.slack i.val : ℝ) := by exact_mod_cast cert_centroidInside hc i
  rw [cert_centroid_eq hc]
  change r3Dot (ofUPV3 (d.n i.val)) ((d.E : ℝ)⁻¹ • ofUPV3 d.G) < (d.off i.val : ℝ)
  rw [r3Dot_smul_right, r3Dot_ofUPV3]
  have hs : (d.slack i.val : ℝ) = (d.off i.val : ℝ) * (d.E : ℝ) - (UP.dot (d.n i.val) d.G : ℝ) := by
    simp [UP.Data.slack]
  have hlt : (UP.dot (d.n i.val) d.G : ℝ) < (d.off i.val : ℝ) * (d.E : ℝ) := by linarith
  have := mul_lt_mul_of_pos_left hlt (inv_pos.mpr hE)
  rwa [mul_comm (d.off i.val : ℝ), ← mul_assoc, inv_mul_cancel₀ hE.ne', one_mul] at this

/-- The concrete `Polytope` built from a rational certificate `UP.Cert d`. -/
noncomputable def polytopeOfCert (d : UP.Data) (hc : UP.Cert d) : Polytope where
  toSet := (upToHPoly d).toSet
  isPolytope := ⟨upToHPoly d, rfl⟩
  bounded := cert_isBounded hc
  vol_pos := cert_polyVol_pos hc

theorem polytopeOfCert_numFacets : (polytopeOfCert d hc).numFacets = 14 :=
  (polytopeOfCert d hc).numFacets_eq (upToHPoly d) rfl (cert_irredundant hc)
    (cert_centroid_strict hc)

theorem polytopeOfCert_mono : (polytopeOfCert d hc).Mono := by
  let P := upToHPoly d
  let g := (d.E : ℝ)⁻¹ • ofUPV3 d.G
  have hg : ∀ i, r3Dot (P.N i) g < P.h i := fun i => by
    have h1 := cert_centroid_strict hc i
    rw [cert_centroid_eq hc] at h1
    exact h1
  have heq : centroid P.toSet = g := cert_centroid_eq hc
  change centroid P.toSet ∈ interior P.toSet ∧
    ∃! F : Set R3, IsFacet P.toSet F ∧ StableFacet P.toSet F
  rw [P.mono_iff_polar (cert_irredundant hc) hg heq]
  have hpol_eq : ∀ i : Fin 14, P.polarRow g i = ((d.E : ℝ) / (d.slack i.val : ℝ)) • ofUPV3 (d.n i.val) := by
    intro i
    have hE : (0 : ℝ) < (d.E : ℝ) := by exact_mod_cast cert_E_pos hc
    simp only [HPoly.polarRow, P, upToHPoly, g, r3Dot_smul_right, r3Dot_ofUPV3]
    congr 1
    have hs : (d.slack i.val : ℝ) = (d.off i.val : ℝ) * (d.E : ℝ) - (UP.dot (d.n i.val) d.G : ℝ) := by
      simp [UP.Data.slack]
    have hsub : (d.off i.val : ℝ) - (d.E : ℝ)⁻¹ * (UP.dot (d.n i.val) d.G : ℝ) =
        (d.slack i.val : ℝ) / (d.E : ℝ) := by
      rw [hs]; field_simp [hE.ne']
    rw [hsub, inv_div]
  have hpol_dot : ∀ j k : Fin 14,
      r3Dot (P.polarRow g j) (P.polarRow g k) =
      ((d.E : ℝ) ^ 2 * (UP.dot (d.n j.val) (d.n k.val) : ℝ)) /
        ((d.slack j.val : ℝ) * (d.slack k.val : ℝ)) := by
    intro j k
    rw [hpol_eq j, hpol_eq k, r3Dot_smul_left, r3Dot_smul_right, r3Dot_ofUPV3]
    ring
  have hpol_norm : ∀ k : Fin 14,
      r3Norm2 (P.polarRow g k) =
      ((d.E : ℝ) ^ 2 * (UP.dot (d.n k.val) (d.n k.val) : ℝ)) /
        ((d.slack k.val : ℝ) ^ 2) := by
    intro k
    rw [← r3Dot_self, hpol_dot k k]; ring
  have hE : (0 : ℝ) < (d.E : ℝ) := by exact_mod_cast cert_E_pos hc
  let r : Fin 14 := ⟨d.root, cert_root_lt hc⟩
  refine ⟨r, fun j hjr => ?_, fun k hkr => ?_⟩
  · have hsr : (0 : ℝ) < (d.slack r.val : ℝ) := by exact_mod_cast cert_centroidInside hc r
    have hsj : (0 : ℝ) < (d.slack j.val : ℝ) := by exact_mod_cast cert_centroidInside hc j
    have hrs : (UP.dot (d.n j.val) (d.n r.val) : ℝ) * (d.slack r.val : ℝ) <
        (d.slack j.val : ℝ) * (UP.dot (d.n r.val) (d.n r.val) : ℝ) := by
      exact_mod_cast cert_rootStable hc j (fun h => hjr (Fin.ext h))
    rw [hpol_dot j r, hpol_norm r, div_lt_div_iff₀ (mul_pos hsj hsr) (sq_pos_of_pos hsr)]
    have hE2 : 0 < (d.E : ℝ) ^ 2 := sq_pos_of_pos hE
    nlinarith [mul_lt_mul_of_pos_left hrs (mul_pos hE2 hsr)]
  · obtain ⟨hwlt, hwne, hwu⟩ := cert_othersUnstable hc k (fun h => hkr (Fin.ext h))
    let j : Fin 14 := ⟨d.w k.val, hwlt⟩
    refine ⟨j, fun h => hwne (congrArg Fin.val h), ?_⟩
    have hsk : (0 : ℝ) < (d.slack k.val : ℝ) := by exact_mod_cast cert_centroidInside hc k
    have hsj : (0 : ℝ) < (d.slack j.val : ℝ) := by exact_mod_cast cert_centroidInside hc j
    have hle_r : (d.slack j.val : ℝ) * (UP.dot (d.n k.val) (d.n k.val) : ℝ) ≤
        (UP.dot (d.n j.val) (d.n k.val) : ℝ) * (d.slack k.val : ℝ) := by
      exact_mod_cast hwu
    rw [hpol_norm k, hpol_dot j k, div_le_div_iff₀ (sq_pos_of_pos hsk) (mul_pos hsj hsk)]
    have hE2 : 0 < (d.E : ℝ) ^ 2 := sq_pos_of_pos hE
    nlinarith [mul_le_mul_of_nonneg_left hle_r (mul_pos hE2 hsk).le]

end CertProof

end LeanGeom
