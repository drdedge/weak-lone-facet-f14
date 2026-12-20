### The bridge from `UP.Cert d` to `Mono K ∧ facets K = 14` (informal)

Let `P = {x : N_i·x ≤ h_i, i < 14}` and `Q = conv{x_k}`. Assumed facts (standard, not in Lean):
(F1) a face of a polytope is the convex hull of the polytope's points of a finite generating set
lying on it; a face of a face is a face; (F2) in a 3-polytope every edge lies in exactly two
facets, and the facet-adjacency graph is connected (it is the graph of the polar polytope,
Balinski/Steinitz; or: the boundary is a 2-sphere); (F3) a full-dimensional polytope is the
intersection of its facet half-spaces; (F4) cone decomposition from an interior point and the
tetrahedron volume/centroid formulas; (F5) the meaning of `Mono`: a homogeneous (uniform density,
so centre of mass = centroid of volume) convex polyhedron rests stably on facet `k` iff the foot of
the centroid on the plane of `k` lies in the relative interior of `k` (boundary contact unstable).

1. `Feasible` gives `Q ⊆ P`. So each plane `i` supports `Q`, and by `Incidence` and (F1)
   `F_i := Q ∩ {N_i·x = h_i} = conv(face i)`, a face of `Q`.
2. `Convex` makes `face i` a convex polygon with the listed cycle as its boundary (every other
   vertex strictly left of each consecutive pair): `F_i` is 2-dimensional, a facet of `Q`, and each
   consecutive pair is an edge of `F_i`, hence of `Q` (F1). `FacesDistinct`: the 14 `F_i` are
   distinct facets. `FanPositive` (`S > 0`): `Q` is 3-dimensional.
3. `EdgeMatch` and (F2): the other facet of `Q` at each edge of `F_i` is some `F_j` in the list,
   so the list is closed under adjacency; by connectivity it is **all** facets of `Q`. By (F3)
   `Q = P`, and `P` has exactly 14 facets. (`SimpleVertices` further gives 24 vertices, all simple.)
4. `OriginInside`: `0 ∈ int P`; by (F4), with the fan triangulation of each convex face,
   `vol P = S/(6D³)` and the centroid is `M/(4SD)`; `CentroidOK` says this is `g = G/E`.
5. Centred at `g` (`CentroidInside`) the planes are `q_i·y ≤ 1`, the foot on plane `k` is
   `p_k = q_k/|q_k|²`, and `q_j·p_k = q_j·q_k/|q_k|²`. `p_k ∈ relint F_k` iff `q_j·p_k < 1` for all
   `j ≠ k` (⇐: an open neighbourhood in the plane stays in `P`; ⇒: if `q_j·p_k = 1` at a relative
   interior point, `F_k ⊆ {q_j·y = 1}`, so `F_k ⊆ F_j`, impossible for distinct facets). So facet
   `k` is stable iff `m_k < 0`.
6. `RootStable` and `OthersUnstable`: exactly one facet is stable. With (F5), `P` (uniform density)
   is a monostable homogeneous convex polyhedron with 14 facets: `Mono P ∧ facets P = 14`.

What it assumes: (F1)–(F5) and that `Mono` / `facets` mean what they say in f14lean's docstrings
(contact convention of `F14/Defs.lean`). Nothing about trees, centring hypotheses, BR or CEN. In
`F14/UpBridge.lean` this is the hypothesis `CertBridge facets Mono := ∀ d, UP.Cert d → ∃ K,
Mono K ∧ facets K = 14`. The certificate in fact gives the strict form (every unstable residual
`> 0`), so the body is monostable under either contact convention.

