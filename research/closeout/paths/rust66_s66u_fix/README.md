# S66u corrected replay

All 11 bands passed across two Linux Spot workers with 1,005,802,733 nodes in total. Each log records the full cell count, leaf counts, minimum scaled ratio and checksum. Each completed tree satisfies `nodes + 1 == 2 * leaves`. Acceptance requires the floor of the ratio scaled by 10⁹ to exceed 10⁹ strictly.

The source started from the crate in `../rust66_s66u`. The feasibility test now rounds both upper products for Q upwards, including the product before division by R. The production path always uses the full outward M. Fixed point uses 40 fractional bits and exact wide integer products.

| Band | Cells | Nodes | Leaves | Minimum scaled ratio | Seconds |
|---|---:|---:|---:|---:|---:|
| [l23split](logs/l23split-gcp.log) | 1152 | 65,239,393 | 32,619,697 | 1,000,000,001 | 1047.049 |
| [l24broad_a](logs/l24broad_a-gcp.log) | 864 | 270,045,217 | 135,022,609 | 1,000,000,001 | 4768.473 |
| [l24broad_b1](logs/l24broad_b1-gcp.log) | 864 | 19,071,753 | 9,535,877 | 1,000,000,002 | 366.859 |
| [l24broad_b2](logs/l24broad_b2-gcp.log) | 432 | 26,471,889 | 13,235,945 | 1,000,000,001 | 849.741 |
| [l26region](logs/l26region-gcp.log) | 288 | 228,299,811 | 114,149,906 | 1,000,000,001 | 3899.179 |
| [l26mixed_a1](logs/l26mixed_a1-par-gcp.log) | 1152 | 100,633,051 | 50,316,526 | 1,000,000,001 | 3013.825 |
| [l26mixed_a2](logs/l26mixed_a2-gcp.log) | 1152 | 214,952,085 | 107,476,043 | 1,000,000,001 | 5272.903 |
| [l26mixed_b](logs/l26mixed_b-par-gcp.log) | 576 | 18,873,779 | 9,436,890 | 1,000,000,001 | 430.735 |
| [l26pivot_23](logs/l26pivot-par-gcp.log) | 1536 | 12,395,029 | 6,197,515 | 1,000,000,002 | 241.168 |
| [l26pivot_32](logs/l26pivot-par-gcp.log) | 1536 | 47,897,889 | 23,948,945 | 1,000,000,001 | 760.069 |
| [l26pivot_33](logs/l26pivot-par-gcp.log) | 1536 | 1,922,837 | 961,419 | 1,000,000,008 | 33.672 |

## Checks and replay

[Tiling](logs/tiling-gcp.log) covered nine grid cells. The [controls](logs/controls-gcp.log) rejected all four mutations. The inward rounding control uses the valid l26pivot_33 interval [0.240, 0.243]. In the log it caught N = 79048908506953, with the reduced M = 78542655990866 below N and the outward M = 79336016152390 above it. Which box is caught first depends on the thread schedule. A node limit alone cannot pass that control. The [intentional failure](logs/ctl-fail-exit-gcp.log) exited 1. See [worker A](logs/status-u-gcp.log) and [worker B](logs/status-par5-gcp.log) for exit codes. Worker A ran [l26mixed_a1](logs/status-par3-gcp.log) with three threads. Worker B ran [l26mixed_a2](logs/status-b-gcp.log) with three threads and the final two modes with five threads.

```sh
bin=$(mktemp -d)/s66u
rustc --edition 2021 -O -C overflow-checks=yes src/main.rs -o "$bin"
export PROVER_THREADS=5
for mode in tiling ctl-fail-exit controls l23split l24broad_a l24broad_b1 l24broad_b2 l26region l26mixed_a1 l26mixed_a2 l26mixed_b l26pivot; do
  rc=0
  "$bin" "$mode" || rc=$?
  if [ "$mode" = ctl-fail-exit ]; then test "$rc" = 1 || exit 1; else test "$rc" = 0 || exit 1; fi
done
sha256sum -c SHA256SUMS
```

## Domain Tiling Verification

Step 1 (`s in [0.24, 0.708]`, types `(2, 2)`, `(B_+, B_-) in [0.1, 1.4]^2`):
- `l23split`: `[0, 1]^2`, `Q in [1.50, 2.40]`, `R in [1, 1.86]`, cap `1.4251`, min ratio `1.20`
- `l24broad_a`: `[0.1, 1.0] x [1.0, 1.2]`, `Q in [1.50, 2.20]`, `R in [1, 1.50]`, cap `1.25`, min ratio `1.20`
- `l24broad_b1`: `[1.0, 1.2] x [0.1, 1.0]`, `Q in [1.50, 2.20]`, `R in [1, 1.50]`, cap `1.25`, min ratio `1.20`
- `l24broad_b2`: `[1.0, 1.2] x [1.0, 1.2]`, `Q in [1.50, 2.20]`, `R in [1, 1.50]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)
- `l26region`: `[1.2, 1.4]^2`, `Q in [1.50, 2.30]`, `R in [1, 1.55]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)
- `l26mixed_a1`: `[0.1, 1.0] x [1.2, 1.4]`, `Q in [1.50, 2.30]`, `R in [1, 1.55]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)
- `l26mixed_a2`: `[1.0, 1.2] x [1.2, 1.4]`, `Q in [1.50, 2.30]`, `R in [1, 1.55]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)
- `l26mixed_b`: `[1.2, 1.4] x [0.1, 1.2]`, `Q in [1.50, 2.30]`, `R in [1, 1.55]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)

Step 3 (`s in [0.24, 0.50]`, `Q in [1.37, 2.40]`, `R in [1, 1.76]`, cap `1.25`, predecessor lower bound `L(B)` for type 3 with `B <= 0.70`):
- `l26pivot_23`: types `(2, 3)`, `B_+ in [0.1, 1.4]`, `B_- in [-0.02, 1.3]`
- `l26pivot_32`: types `(3, 2)`, `B_+ in [-0.02, 1.3]`, `B_- in [0.1, 1.4]`
- `l26pivot_33`: types `(3, 3)`, `B_+, B_- in [-0.02, 1.3]`
