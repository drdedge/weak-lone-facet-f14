# Alternative exclusion for the remaining 6+6 parents

At dbd6ff53c there were 13 missing parent proofs. The [exact boxes](logs/shear-boxes-gcp.log) use scale 2^48 with coordinates u, p, v, rho, gamma. This note checks the geometric intersection of each box against the conditional sheared section theorem. It does not count the result as a completed cov4b search.

## Transfer

Use shared_terminal_axial at 11c40fd256bf8054e5647f5e6889098a393405a4, particularly SHEAR.md and the centred setting of README.md. The original c27up reduction is described in lf66d/cov4.py lines 6–12 at 28b58a761. Compare src/cov.rs, cov4_root and cov4_test with second enabled.

* A is the fourth pole, B the second. Two and four steps remain. The A predecessors at depths two and three have cosine at least W = 7926/10000. Their radius to cosine ratios are bounded by (1+W)/(2W) and (2+W)/(3W), both below 1175/1000. First poles satisfy the unit diameter ball by root comparison. These imply the required early ball.
* A has actual radius p. Keep the marked prefix condition 143p ≥ 50(1+u) and the depth-four cap p ≤ (3+u)/4 on feasible configurations. The verifier may discard infeasible parts of a box. The 13 boxes have 1/4 ≤ u ≤ 1/2, inside the seven-strip cover [0,13/20].
* B uses rho = 2q/(1+v) for actual radius q. The boxes lie within 1/10 ≤ v ≤ 4/5 and 4/5 ≤ rho ≤ 1. These bounds were checked by integer cross multiplication.
* Intersect the two gamma slabs with their exact rational domains [-1,-49/50] and [-49/50,-4/5]. They share the cut face. The outward dyadic upper endpoint -225179981368524/2^48 exceeds -4/5 by less than one grid unit. No physical point in these slabs needs that padding. With t = (1+gamma)/2 the resulting interval is [0,1/10].

The exclusion uses the existing comparison links and central-section inequality for a bounded full-dimensional body with centroid zero (centring_ineq, Lemma 5.2). It assumes the upstream marked-pivot reductions, including the prefix bound. This replay does not independently prove those inputs.

## Independent replay

All 29 manifest entries at the pinned shared_terminal_axial revision were checked. From that directory run the following with Node 20.19.2.

```sh
node shear.js 6 > replay.log && cmp replay.log shear.log
node shear.js --control
node shear.js --control-radius
```

The [GCP output](logs/shear-run6-gcp.log) matched shear.log byte for byte. The seven closed strips have 63,361 nodes and 31,684 leaves. Each tree satisfies the leaf identity. Joining the seven roots adds six internal nodes. The smallest strict gap is 8 millionths. Both mutated controls left unresolved boxes and exited 1 as expected. See [statuses](logs/shear-status-gcp.log), [moment control](logs/shear-run--control-gcp.log) and [radius control](logs/shear-run--control-radius-gcp.log).
