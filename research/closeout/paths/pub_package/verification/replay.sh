#!/usr/bin/env bash
# replay.sh — Full clean-room replay tier staging into an isolated mktemp -d.
#
# Usage:
#   bash research/closeout/paths/pub_package/verification/replay.sh
#
# Optional environment variables:
#   REPLAY_MODE=all|lean|rust|python   (default: all)
#   LF_ARCHIVE_DIR=/path/to/zenodo     (external directory containing Lone_Facet_sources.zip and proof-data.zip)
#   RUN_PAPER_A_FULL=1                 (also run Paper A 4,766-tree full replay, ~751s)
#   REPLAY_ENV_OUT=/tmp/env.txt        (optional path to copy environment.txt)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
PATHS_DIR="$(cd "$PKG_DIR/.." && pwd)"
REPO_ROOT="$(cd "$PATHS_DIR/../../.." && pwd)"

REPLAY_MODE="${REPLAY_MODE:-all}"
RUN_PAPER_A_FULL="${RUN_PAPER_A_FULL:-0}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

STAGE="$(mktemp -d "${TMPDIR:-/tmp}/pub_replay.XXXXXX")"
cleanup() {
  rm -rf "$STAGE"
}
trap cleanup EXIT

ENV_LOG="$STAGE/environment.txt"

echo "=== [0/5] Recording clean-room environment and source SHA-256s ==="
{
  echo "timestamp_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "uname=$(uname -a)"
  echo "python3=$(python3 --version 2>&1 || echo missing)"
  echo "rustc=$(rustc --version 2>&1 || echo missing)"
  echo "lean=$(lean --version 2>&1 || echo missing)"
  echo "git_head=$(git -C "$REPO_ROOT" rev-parse HEAD 2>/dev/null || echo unknown)"
  echo "--- Rust solver source SHA-256s ---"
  if git -C "$REPO_ROOT" rev-parse --verify 6b7d2509 >/dev/null 2>&1; then
    for f in cov.rs main.rs tpk.rs tpk5.rs u256.rs; do
      h=$(git -C "$REPO_ROOT" show "6b7d2509:research/closeout/paths/rust66_s66p_tail/src/$f" | sha256sum | awk '{print $1}')
      echo "$h  6b7d2509:rust66_s66p_tail/src/$f"
    done
  fi
  for f in cov.rs main.rs tail13.rs tpk.rs tpk5.rs u256.rs; do
    if [[ -f "$PATHS_DIR/rust66_s66p_tail/src/$f" ]]; then
      sha256sum "$PATHS_DIR/rust66_s66p_tail/src/$f"
    fi
  done
  for f in deps.rs main.rs tpk.rs u256.rs; do
    if [[ -f "$PATHS_DIR/rust66_r10deps_fix/src/$f" ]]; then
      sha256sum "$PATHS_DIR/rust66_r10deps_fix/src/$f"
    fi
  done
  echo "--- LeanGem & F14 SHA-256s ---"
  if [[ -f "$PATHS_DIR/lean_geom/SHA256SUMS" ]]; then
    cat "$PATHS_DIR/lean_geom/SHA256SUMS"
  fi
  if [[ -f "$PATHS_DIR/f14lean/SHA256SUMS" ]]; then
    cat "$PATHS_DIR/f14lean/SHA256SUMS"
  fi
} > "$ENV_LOG"
cat "$ENV_LOG"
if [[ -n "${REPLAY_ENV_OUT:-}" ]]; then
  cp "$ENV_LOG" "$REPLAY_ENV_OUT"
fi

echo "=== [1/5] Running fast integrity + exact Python checks ==="
bash "$SCRIPT_DIR/check.sh" --with-lean

if [[ "$REPLAY_MODE" == "all" || "$REPLAY_MODE" == "python" ]]; then
  echo "=== [2/5] Running extended pure-Python verifiers ==="
  (cd /tmp && python3 -IBS "$PKG_DIR/verify_pub.py" --negative-controls)
  (cd /tmp && python3 -IBS "$PATHS_DIR/rust66_mixed_audit/reconcile_mixed.py" --negative-controls)
  (cd /tmp && python3 -IBS "$PATHS_DIR/cov4b_review/verify_cov4b_review.py")
  (cd /tmp && python3 -IBS "$PATHS_DIR/rust48_s48k_linux/check_s48k_audit.py")

  # Paper A verification (copied outside repo)
  PA_STAGE="$STAGE/thirteen-faces"
  cp -a "$REPO_ROOT/export/papers/thirteen-faces" "$PA_STAGE"
  (cd "$PA_STAGE" && python3 -I run.py)
  if [[ "$RUN_PAPER_A_FULL" -eq 1 ]]; then
    (cd "$PA_STAGE" && python3 -I run.py --full)
  fi

  # Archive-backed exact verifier (guarded by LF_ARCHIVE_DIR, never bundled)
  if [[ -n "${LF_ARCHIVE_DIR:-}" ]]; then
    SRC_ZIP="$LF_ARCHIVE_DIR/Lone_Facet_sources.zip"
    DATA_ZIP="$LF_ARCHIVE_DIR/proof-data.zip"
    if [[ -f "$SRC_ZIP" && -f "$DATA_ZIP" ]]; then
      echo "  Running lf48s_verify/verify_lf48s.py against external archive (read-only in memory)..."
      (cd /tmp && python3 -IBS "$PATHS_DIR/lf48s_verify/verify_lf48s.py" "$SRC_ZIP" "$DATA_ZIP" "$PATHS_DIR/lf48b")
    else
      echo "FAIL: LF_ARCHIVE_DIR set to '$LF_ARCHIVE_DIR' but expected zips missing" >&2
      exit 1
    fi
  else
    echo "  SKIP lf48s_verify/verify_lf48s.py (set LF_ARCHIVE_DIR to external Zenodo zip directory to run)"
  fi
fi

if [[ "$REPLAY_MODE" == "all" || "$REPLAY_MODE" == "lean" ]]; then
  echo "=== [3/5] Running Lean 4 rebuilds & tamper tests ==="
  if command -v lean >/dev/null 2>&1; then
    (cd "$PATHS_DIR/f14lean" && python3 -IBS verify.py)
    (cd "$PATHS_DIR/f14lean" && python3 -IBS verify.py --tamper)
    MATHLIB_CACHE="$PATHS_DIR/cpp_lean/real/.lake/packages"
    if [[ -d "$MATHLIB_CACHE" ]]; then
      (cd "$PATHS_DIR/f14lean" && python3 -IBS verify.py --real)
      LG_STAGE="$STAGE/lean_geom"
      cp -a "$PATHS_DIR/f14lean" "$STAGE/f14lean"
      cp -a "$PATHS_DIR/lean_geom" "$LG_STAGE"
      rm -rf "$LG_STAGE/.lake"
      mkdir -p "$LG_STAGE/.lake"
      ln -sfn "$MATHLIB_CACHE" "$LG_STAGE/.lake/packages"
      (cd "$LG_STAGE" && python3 -IBS verify.py && python3 -IBS verify.py --tamper)
    else
      echo "  SKIP Mathlib --real / LeanGeom rebuild (Mathlib cache not found at $MATHLIB_CACHE)"
    fi
  else
    echo "  SKIP Lean checks (lean not on PATH)"
  fi
fi

if [[ "$REPLAY_MODE" == "all" || "$REPLAY_MODE" == "rust" ]]; then
  echo "=== [4/5] Running clean-room Rust cross-OS replays (-O -C overflow-checks=yes) ==="
  if command -v rustc >/dev/null 2>&1; then
    if [[ -f "$PATHS_DIR/rust66_s66p_tail/src/tail13.rs" ]]; then
      rustc --edition 2021 -O -C overflow-checks=yes -D warnings "$PATHS_DIR/rust66_s66p_tail/src/tail13.rs" -o "$STAGE/tail13_bin"
      "$STAGE/tail13_bin"
      "$STAGE/tail13_bin" --parents
      ctl_rc=0
      "$STAGE/tail13_bin" --control > "$STAGE/tail13_ctl.out" 2>&1 || ctl_rc=$?
      test "$ctl_rc" -eq 1
      grep -F 'UNRESOLVED no_A_cut' "$STAGE/tail13_ctl.out"
    fi
    if [[ -f "$PATHS_DIR/rust66_s66p_tail/src/main.rs" ]]; then
      rustc --edition 2021 -O -C overflow-checks=yes "$PATHS_DIR/rust66_s66p_tail/src/main.rs" -o "$STAGE/rust66_tail_bin"
      "$STAGE/rust66_tail_bin" fifth_controls
      "$STAGE/rust66_tail_bin" l22_22
    fi
    if [[ -f "$PATHS_DIR/rust66_r10deps_fix/src/main.rs" ]]; then
      rustc --edition 2021 -O -C overflow-checks=yes "$PATHS_DIR/rust66_r10deps_fix/src/main.rs" -o "$STAGE/rust66_r10deps_fix_bin"
      "$STAGE/rust66_r10deps_fix_bin" selftest
      "$STAGE/rust66_r10deps_fix_bin" e17prefix
    fi
  else
    echo "  SKIP Rust replays (rustc not on PATH)"
  fi
fi

echo "=== [5/5] Clean-room replay complete ==="
