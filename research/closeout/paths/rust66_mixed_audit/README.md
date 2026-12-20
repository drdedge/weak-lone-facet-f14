# `rust66_mixed_audit` — Independent Audit of the 6+6 `c27up` Mixed Exact Rust Proof

Independent audit directory for the final `6+6` (`T7719`) `c27up` closure:
- **`8,179` direct exact `cov4b`/`tri2` parents** (`4,092` `g0a` + `4,087` `g0b`) from `research/closeout/paths/rust66_s66p_tail/` (pinned at `ec4c6f577`)
- **`13` standalone exact Rust sheared-section exclusions** (`4` `g0a` + `9` `g0b`) via `src/tail13.rs` (SHA-256 `a1ec1f110bcf47762bc3cff0e213531cdf62ee123ad48efbc0c7b856015b5113`, byte-identical to `@a7cd22086:research/closeout/paths/shared_terminal_axial/tail13.rs`)

See [`AUDIT.md`](AUDIT.md) for the full Jobs 1.1–1.9 adversarial audit and verdict (**`SOUND`**).

## Files

- `AUDIT.md` — full independent audit report (SHA-256, compile/replay, domain reconstruction, shear transfer proof, first-principles hypothesis check, line-by-line `tail13.rs` audit, exact mixed count reconciliation, the weak convention verdict).
- `reconcile_mixed.py` — standalone pure-stdlib zero-float (`python3 -IBS`) reconciliation verifier with 6 built-in negative controls.
- `logs/tail13-linux.log` — clean Linux replay transcript (`rustc 1.100.0 -O -C overflow-checks=yes -D warnings`) + `reconcile_mixed.py --negative-controls` output.
- `SHA256SUMS` — integrity manifest for this directory.

## Replay

```sh
# 1. Verify checksums
(cd research/closeout/paths/rust66_mixed_audit && sha256sum -c --quiet SHA256SUMS)
(cd research/closeout/paths/rust66_s66p_tail && sha256sum -c --quiet SHA256SUMS)

# 2. Run independent pure-stdlib exact reconciler + 6 negative controls (from /tmp)
(cd /tmp && python3 -IBS /path/to/weak-lone-facet-f14/research/closeout/paths/rust66_mixed_audit/reconcile_mixed.py --negative-controls)
# (or with the repo's absolute path)

# 3. Compile and replay standalone tail13.rs (zero warnings, overflow checks enabled)
rustc --edition 2021 -O -C overflow-checks=yes -D warnings \
  research/closeout/paths/rust66_s66p_tail/src/tail13.rs -o /tmp/tail13
/tmp/tail13             # expected rc=0, PASS nodes=13113 leaves=6557 empty=458 min_gap=56
/tmp/tail13 --parents   # expected rc=0, 13/13 individual PASS
/tmp/tail13 --control   # expected rc=1, stderr: UNRESOLVED no_A_cut ...
rm -f /tmp/tail13

# 4. Run upstream join checker
(cd research/closeout/paths/rust66_s66p_tail && python3 -IBS verify_join.py)
```
