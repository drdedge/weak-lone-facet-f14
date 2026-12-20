/-!
# A rational certificate for UP (a monostable 14-facet body)

Self-contained: Lean core only (no `F14`, no other library). Everything is exact rational arithmetic,
with denominators cleared so that the kernel checks are on `Int`.

**Data** (`Data`). Fourteen planes `N_i·x ≤ h_i` (integer `N_i`, `h_i`; in the form of the task,
`a_i·x ≤ 1` with `a_i = N_i / h_i`); vertices `x_k = V_k / D` with integer numerators and one
common denominator `D > 0`; for each plane `i` the cycle `face i` of its vertices; a centroid
`g = G / E`; the index `root` of the stable facet; for every other facet `k` a witness `par k`.

**The certificate** `Cert d` (all quantifiers over explicit finite ranges, decided by the kernel):

1. `Shape`: 14 planes, 14 faces, 14 witnesses, `D > 0`, `E > 0`, `root < 14`.
2. `OriginInside`: `h_i > 0` (the origin is strictly inside every half-space).
3. `Feasible`: every vertex satisfies every inequality, `N_i·V_k ≤ h_i D`.
4. `Incidence`: equality `N_i·V_k = h_i D` holds **exactly** when `k` is listed in `face i`.
5. `SimpleVertices`: each vertex lies on exactly three planes, with linearly independent normals.
6. `FacesWF`: each face lists at least three distinct, valid vertex indices.
7. `Convex`: each face is a convex polygon, counter-clockwise seen from outside: for every
   consecutive pair `(a, b)` of `face i` (cyclically) every other vertex `c` of the face lies
   strictly to the left, `N_i·((x_b − x_a) × (x_c − x_a)) > 0`. In particular the face is genuinely
   two-dimensional and the cycle is the boundary of the convex polygon `conv(face i)`.
8. `EdgeMatch`: every directed edge `(a, b)` of a face occurs reversed, as `(b, a)`, in another
   face (a closed, consistently oriented surface).
9. `FacesDistinct`: for `i < j`, `face i` has a vertex that `face j` lacks.
10. `FanPositive`: in the fan triangulation of each face from its first vertex, every tetrahedron
    `(0, x_{f0}, x_{ft}, x_{f(t+1)})` has positive determinant.
11. `CentroidOK`: with `S = Σ det(V_a, V_b, V_c)` and `M = Σ det(V_a, V_b, V_c)·(V_a + V_b + V_c)`
    over the fan triangles, `S > 0` and `E·M = 4·S·D·G`, i.e. `g = M / (4 S D)`. This is the
    centroid of the union of the cones `conv(0, triangle)`: volume `S / (6 D³)`, cone centroids
    `(x_a + x_b + x_c) / 4`.
12. `CentroidInside`: `s_i = h_i E − N_i·G > 0` (the centroid is strictly inside).
13. `RootStable`: for every `j ≠ root`, `(N_j·N_r) s_r < s_j |N_r|²`.
14. `OthersUnstable`: for every `k ≠ root`, with `j = par k ≠ k`, `s_j |N_k|² ≤ (N_j·N_k) s_k`.

**Residuals.** With the centroid moved to the origin the planes are `q_i·y ≤ 1` with polar rows
`q_i = N_i / (h_i − N_i·g) = E N_i / s_i`, and
`q_j·q_k / |q_k|² = (N_j·N_k) s_k / (s_j |N_k|²)`. So 13 says `m_r < 0` and 14 says `m_k ≥ 0` for
`k ≠ r`, where `m_k = max_{j≠k} q_j·q_k/|q_k|² − 1` (multiply through by `s_j |N_k|² > 0`).
`residual` computes `m_k` directly in `Rat` from the same data, and `residual_spec` (per body)
checks the signs there too, independently of the clearing of denominators.

`CertStrict` replaces `≤` in 14 by `<` (every unstable facet has residual `> 0`).
-/

namespace UP

/-- Integer vectors. -/
abbrev V3 := Int × Int × Int

def dot (x y : V3) : Int := x.1 * y.1 + x.2.1 * y.2.1 + x.2.2 * y.2.2
def cross (x y : V3) : V3 :=
  (x.2.1 * y.2.2 - x.2.2 * y.2.1, x.2.2 * y.1 - x.1 * y.2.2, x.1 * y.2.1 - x.2.1 * y.1)
def sub (x y : V3) : V3 := (x.1 - y.1, x.2.1 - y.2.1, x.2.2 - y.2.2)
def add3 (x y z : V3) : V3 := (x.1 + y.1 + z.1, x.2.1 + y.2.1 + z.2.1, x.2.2 + y.2.2 + z.2.2)
def smul (c : Int) (x : V3) : V3 := (c * x.1, c * x.2.1, c * x.2.2)
def vadd (x y : V3) : V3 := (x.1 + y.1, x.2.1 + y.2.1, x.2.2 + y.2.2)
/-- `det(x, y, z) = x·(y × z)`. -/
def det (x y z : V3) : Int := dot x (cross y z)

/-- Certificate data; see the module docstring. -/
structure Data where
  N : List V3
  h : List Int
  D : Int
  V : List V3
  face : List (List Nat)
  G : V3
  E : Int
  root : Nat
  par : List Nat

namespace Data
variable (d : Data)
def n (i : Nat) : V3 := d.N.getD i (0, 0, 0)
def off (i : Nat) : Int := d.h.getD i 0
def x (k : Nat) : V3 := d.V.getD k (0, 0, 0)
def f (i : Nat) : List Nat := d.face.getD i []
def nv : Nat := d.V.length
/-- Vertex `t` (cyclically) of face `i`. -/
def fv (i t : Nat) : Nat := (d.f i).getD (t % (d.f i).length) 0
/-- Planes through vertex `k`. -/
def planesAt (k : Nat) : List Nat := (List.range 14).filter fun i => k ∈ d.f i
/-- Fan triangles of face `i`: `(f0, ft, f(t+1))` for `1 ≤ t ≤ len − 2`. -/
def fan (i : Nat) : List (Nat × Nat × Nat) :=
  ((List.range ((d.f i).length - 2)).map (· + 1)).map fun t => (d.fv i 0, d.fv i t, d.fv i (t + 1))
def tris : List (Nat × Nat × Nat) := (List.range 14).flatMap d.fan
def tdet (t : Nat × Nat × Nat) : Int := det (d.x t.1) (d.x t.2.1) (d.x t.2.2)
/-- `S = Σ det` over the fan triangles: `6 D³ · volume`. -/
def S : Int := d.tris.foldl (fun s t => s + d.tdet t) 0
/-- `M = Σ det · (V_a + V_b + V_c)`: `24 D⁴ · volume · centroid`. -/
def M : V3 := d.tris.foldl
  (fun s t => vadd s (smul (d.tdet t) (add3 (d.x t.1) (d.x t.2.1) (d.x t.2.2)))) (0, 0, 0)
/-- Centred slack `s_i = h_i E − N_i·G = E (h_i − N_i·g)`. -/
def slack (i : Nat) : Int := d.off i * d.E - dot (d.n i) d.G
def w (k : Nat) : Nat := d.par.getD k 0
end Data

open Data

def Shape (d : Data) : Prop :=
  d.N.length = 14 ∧ d.h.length = 14 ∧ d.face.length = 14 ∧ d.par.length = 14 ∧
  0 < d.D ∧ 0 < d.E ∧ d.root < 14
def OriginInside (d : Data) : Prop := ∀ i ∈ List.range 14, 0 < d.off i
def Feasible (d : Data) : Prop :=
  ∀ i ∈ List.range 14, ∀ k ∈ List.range d.nv, dot (d.n i) (d.x k) ≤ d.off i * d.D
def Incidence (d : Data) : Prop :=
  ∀ i ∈ List.range 14, ∀ k ∈ List.range d.nv, (dot (d.n i) (d.x k) = d.off i * d.D ↔ k ∈ d.f i)
def SimpleVertices (d : Data) : Prop :=
  ∀ k ∈ List.range d.nv, (d.planesAt k).length = 3 ∧
    det (d.n ((d.planesAt k).getD 0 0)) (d.n ((d.planesAt k).getD 1 0))
      (d.n ((d.planesAt k).getD 2 0)) ≠ 0
def FacesWF (d : Data) : Prop :=
  ∀ i ∈ List.range 14, 3 ≤ (d.f i).length ∧ (d.f i).Nodup ∧ ∀ k ∈ d.f i, k < d.nv
def Convex (d : Data) : Prop :=
  ∀ i ∈ List.range 14, ∀ t ∈ List.range (d.f i).length, ∀ c ∈ d.f i,
    c ≠ d.fv i t → c ≠ d.fv i (t + 1) →
      0 < dot (d.n i) (cross (sub (d.x (d.fv i (t + 1))) (d.x (d.fv i t)))
                             (sub (d.x c) (d.x (d.fv i t))))
def EdgeMatch (d : Data) : Prop :=
  ∀ i ∈ List.range 14, ∀ t ∈ List.range (d.f i).length, ∃ j ∈ List.range 14, j ≠ i ∧
    ∃ u ∈ List.range (d.f j).length, d.fv j u = d.fv i (t + 1) ∧ d.fv j (u + 1) = d.fv i t
def FacesDistinct (d : Data) : Prop :=
  ∀ i ∈ List.range 14, ∀ j ∈ List.range 14, i < j → ∃ k ∈ d.f i, k ∉ d.f j
def FanPositive (d : Data) : Prop := ∀ t ∈ d.tris, 0 < d.tdet t
def CentroidOK (d : Data) : Prop := 0 < d.S ∧ smul d.E d.M = smul (4 * d.S * d.D) d.G
def CentroidInside (d : Data) : Prop := ∀ i ∈ List.range 14, 0 < d.slack i
def RootStable (d : Data) : Prop :=
  ∀ j ∈ List.range 14, j ≠ d.root →
    dot (d.n j) (d.n d.root) * d.slack d.root < d.slack j * dot (d.n d.root) (d.n d.root)
def OthersUnstable (d : Data) : Prop :=
  ∀ k ∈ List.range 14, k ≠ d.root → d.w k < 14 ∧ d.w k ≠ k ∧
    d.slack (d.w k) * dot (d.n k) (d.n k) ≤ dot (d.n (d.w k)) (d.n k) * d.slack k
def OthersStrict (d : Data) : Prop :=
  ∀ k ∈ List.range 14, k ≠ d.root → d.w k < 14 ∧ d.w k ≠ k ∧
    d.slack (d.w k) * dot (d.n k) (d.n k) < dot (d.n (d.w k)) (d.n k) * d.slack k

/-! Decidability of each clause. -/
instance (d : Data) : Decidable (Shape d) := by unfold Shape; infer_instance
instance (d : Data) : Decidable (OriginInside d) := by unfold OriginInside; infer_instance
instance (d : Data) : Decidable (Feasible d) := by unfold Feasible; infer_instance
instance (d : Data) : Decidable (Incidence d) := by unfold Incidence; infer_instance
instance (d : Data) : Decidable (SimpleVertices d) := by unfold SimpleVertices; infer_instance
instance (d : Data) : Decidable (FacesWF d) := by unfold FacesWF; infer_instance
instance (d : Data) : Decidable (Convex d) := by unfold Convex; infer_instance
instance (d : Data) : Decidable (EdgeMatch d) := by unfold EdgeMatch; infer_instance
instance (d : Data) : Decidable (FacesDistinct d) := by unfold FacesDistinct; infer_instance
instance (d : Data) : Decidable (FanPositive d) := by unfold FanPositive; infer_instance
instance (d : Data) : Decidable (CentroidOK d) := by unfold CentroidOK; infer_instance
instance (d : Data) : Decidable (CentroidInside d) := by unfold CentroidInside; infer_instance
instance (d : Data) : Decidable (RootStable d) := by unfold RootStable; infer_instance
instance (d : Data) : Decidable (OthersUnstable d) := by unfold OthersUnstable; infer_instance
instance (d : Data) : Decidable (OthersStrict d) := by unfold OthersStrict; infer_instance

/-- **The UP certificate**: a 14-facet polytope with its vertices, faces and exact centroid, whose
only facet with strictly negative residual is `root` (every other residual `≥ 0`). -/
abbrev Cert (d : Data) : Prop :=
  Shape d ∧ OriginInside d ∧ Feasible d ∧ Incidence d ∧ SimpleVertices d ∧ FacesWF d ∧ Convex d ∧
  EdgeMatch d ∧ FacesDistinct d ∧ FanPositive d ∧ CentroidOK d ∧ CentroidInside d ∧
  RootStable d ∧ OthersUnstable d

/-- The certificate with every unstable residual strictly positive. -/
abbrev CertStrict (d : Data) : Prop := Cert d ∧ OthersStrict d

/-! ## The same quantities in `Rat` -/

/-- The centroid `g = G / E` as rationals. -/
def centroid (d : Data) : Rat × Rat × Rat := (mkRat d.G.1 d.E.toNat, mkRat d.G.2.1 d.E.toNat,
  mkRat d.G.2.2 d.E.toNat)

/-- The centroid recomputed in `Rat` from the vertices `V_k / D` by the cone-volume formula
`g = Σ det(x_a,x_b,x_c)(x_a+x_b+x_c) / (4 Σ det(x_a,x_b,x_c))`. -/
def centroidQ (d : Data) : Rat × Rat × Rat :=
  let q : V3 → Rat × Rat × Rat := fun v => (mkRat v.1 d.D.toNat, mkRat v.2.1 d.D.toNat,
    mkRat v.2.2 d.D.toNat)
  let dq : Rat × Rat × Rat → Rat × Rat × Rat → Rat := fun a b => a.1 * b.1 + a.2.1 * b.2.1 + a.2.2 * b.2.2
  let cq : Rat × Rat × Rat → Rat × Rat × Rat → Rat × Rat × Rat := fun a b =>
    (a.2.1 * b.2.2 - a.2.2 * b.2.1, a.2.2 * b.1 - a.1 * b.2.2, a.1 * b.2.1 - a.2.1 * b.1)
  let acc := d.tris.foldl (fun (s : Rat × Rat × Rat × Rat) t =>
    let a := q (d.x t.1); let b := q (d.x t.2.1); let c := q (d.x t.2.2)
    let dt := dq a (cq b c)
    (s.1 + dt, s.2.1 + dt * (a.1 + b.1 + c.1), s.2.2.1 + dt * (a.2.1 + b.2.1 + c.2.1),
      s.2.2.2 + dt * (a.2.2 + b.2.2 + c.2.2))) (0, 0, 0, 0)
  (acc.2.1 / (4 * acc.1), acc.2.2.1 / (4 * acc.1), acc.2.2.2 / (4 * acc.1))

/-- Polar row `q_i = N_i / (h_i − N_i·g)` in `Rat`, with `g = centroid d`. -/
def polar (d : Data) (i : Nat) : Rat × Rat × Rat :=
  let g := centroid d
  let n := d.n i
  let gap : Rat := (d.off i : Rat) - ((n.1 : Rat) * g.1 + (n.2.1 : Rat) * g.2.1 + (n.2.2 : Rat) * g.2.2)
  ((n.1 : Rat) / gap, (n.2.1 : Rat) / gap, (n.2.2 : Rat) / gap)

def dotQ (a b : Rat × Rat × Rat) : Rat := a.1 * b.1 + a.2.1 * b.2.1 + a.2.2 * b.2.2

/-- **Residual** `m_k = max_{j≠k} q_j·q_k / |q_k|² − 1`, in `Rat`. -/
def residual (d : Data) (k : Nat) : Rat :=
  let qk := polar d k
  let vals := ((List.range 14).filter (· ≠ k)).map fun j => dotQ (polar d j) qk / dotQ qk qk - 1
  vals.foldl max (vals.headD 0)

/-- The residual signs in `Rat`: `m_root < 0`, `m_k ≥ 0` otherwise. -/
def ResidualSigns (d : Data) : Prop :=
  residual d d.root < 0 ∧ ∀ k ∈ List.range 14, k ≠ d.root → 0 ≤ residual d k

instance (d : Data) : Decidable (ResidualSigns d) := by unfold ResidualSigns; infer_instance

end UP
