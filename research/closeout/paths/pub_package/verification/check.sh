#!/usr/bin/env bash
# check.sh — Fast-tier (<30s) integrity and exact-arithmetic verification harness.
#
# Usage:
#   bash research/closeout/paths/pub_package/verification/check.sh
#   bash research/closeout/paths/pub_package/verification/check.sh --with-lean
#
# Never writes inside the repository; runs all Python verifiers from /tmp
# under `python3 -IBS` (isolated, no site-packages, no bytecode).

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
PATHS_DIR="$(cd "$PKG_DIR/.." && pwd)"
REPO_ROOT="$(cd "$PATHS_DIR/../../.." && pwd)"

WITH_LEAN=0
for arg in "$@"; do
  case "$arg" in
    --with-lean) WITH_LEAN=1 ;;
    -h|--help)
      echo "Usage: bash $0 [--with-lean]"
      exit 0
      ;;
    *)
      echo "error: unknown argument '$arg'" >&2
      exit 2
      ;;
  esac
done

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

T_START=$(date +%s)

echo "=== [1/3] Verifying SHA256SUMS across closed packages ==="
CLOSED_PKGS=(
  f14lean
  l12_proofs
  census_audit
  cov4b_review
  lf48s
  rust66_audit
  rust66_r10deps_fix
  rust66_s66p_tail
  rust66_mixed_audit
  rust66_tail_audit
  rust48_s48k_linux
  rust57_s57k_linux
  lf48s_verify
  analytic_proofs
  spec_reconcile
  spec48
  spec57
  spec66
  shared_terminal_axial
)
if [[ "$WITH_LEAN" -eq 1 ]]; then
  CLOSED_PKGS+=(lean_geom)
fi

for pkg in "${CLOSED_PKGS[@]}"; do
  pkg_path="$PATHS_DIR/$pkg"
  if [[ ! -f "$pkg_path/SHA256SUMS" ]]; then
    echo "FAIL: missing $pkg_path/SHA256SUMS" >&2
    exit 1
  fi
  (cd "$pkg_path" && sha256sum -c --quiet SHA256SUMS)
  echo "  OK  $pkg/SHA256SUMS"
done

if [[ -f "$PKG_DIR/SHA256SUMS" ]]; then
  (cd "$PKG_DIR" && sha256sum -c --quiet SHA256SUMS)
  echo "  OK  pub_package/SHA256SUMS"
else
  echo "FAIL: missing pub_package/SHA256SUMS" >&2
  exit 1
fi

echo "=== [2/3] Running pub_package hygiene, locator, ledger, and syntax verifier ==="
(cd /tmp && python3 -IBS "$PKG_DIR/verify_pub.py")

echo "=== [3/3] Running closed fast exact-rational checkers (python3 -IBS from /tmp) ==="
FAST_SCRIPTS=(
  "$PATHS_DIR/rust66_audit/check_audit.py"
  "$PATHS_DIR/rust66_r10deps_fix/verify_fixes.py"
  "$PATHS_DIR/rust66_tail_audit/check_tail_audit.py"
  "$PATHS_DIR/rust66_mixed_audit/reconcile_mixed.py"
  "$PATHS_DIR/rust57_s57k_linux/check_s57k_audit.py"
  "$PATHS_DIR/l12_proofs/verify_l12_proofs.py"
  "$PATHS_DIR/census_audit/verify_census_audit.py"
  "$PATHS_DIR/treeledger/check_ledger.py"
)

for sc in "${FAST_SCRIPTS[@]}"; do
  name="$(basename "$(dirname "$sc")")/$(basename "$sc")"
  t0=$(date +%s)
  (cd /tmp && python3 -IBS "$sc" >/dev/null)
  t1=$(date +%s)
  echo "  PASS $name ($((t1 - t0))s)"
done

T_END=$(date +%s)
echo "ALL FAST CHECKS PASSED in $((T_END - T_START))s"
