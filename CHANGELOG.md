# Changelog

## 0.1.5 (2027-01-01)

Docs-only release; no code change from 0.1.4. The README, which is also the
crate's front page on docs.rs and crates.io, now explains the math behind the crate from
the intuition to the exact statements, with figures, references, runnable examples and the
numbers those examples print.

## 0.1.4 — 2026-12-29

Patch release on top of 0.1.3. No public API change.

### Fixed
- `EValue::guarded` / `EValue::guarded_product` computed `ln(1 − ε)` as
  `(1.0 − ε).ln()` and combined the two terms with `ln(Σ exp)`. Both lose
  most digits of `ε` when it is tiny (relative error ~1e-13 at
  `ε = 1e-15`). Both now use `ln_1p`, the same expression as
  `seqe-guard` 0.1.3 and its Python and TypeScript ports. At the
  suggested `ε` (0.0089, 0.01) results change by at most a few ulps;
  `examples/guarded.rs` prints the same numbers.
- 0.1.3 was not `rustfmt`-clean (`examples/guarded.rs`,
  `tests/prereg_guard.rs`). Formatted; the README's verbatim quote of
  `examples/guarded.rs` follows it (pinned by `tests/readme.rs`).

### Added
- `tests/guard_verdict_families.rs`: 0.1.3 checked the pre-registered
  verdict rule on paper 13's single recorded fixture. This applies the
  same four bounds to two seeded families of 2,000 runs × 400 steps with
  one exact zero at step 100: an external plug-in bettor (guarded min
  `log10 E` −2.77, worst drop 2.00 dex, cost −0.11%, steps inflation
  −1.1%) and κ = ½-calibrated p-values (−2.05, 2.00 dex, 0.20%, 0%).
  The guarded product recovers in every corrupted run, the naive one in
  none. It also measures type-I control, which 0.1.3 argued but did not
  test: a `Monitor` on the guarded product under the null rejects 2.65%
  and 2.05% of runs at α = 0.05.
- `tests/guard_properties.rs`: the guard equals `weighted_mean` of `E`
  and the e-value 1; on a betting factor it is exactly the smaller bet
  `(1 − ε)λ`; floor, ratio and move-toward-1 bounds; batch and running
  products agree through zeros and `1e-300`; every out-of-range `ε`
  (including NaN and ∞) is refused with `GuardEpsOutOfRange`.
- Unit tests for the log-space helper, including the tiny-`ε` cases
  (60-digit decimal references).
- This changelog.

### Known issue carried from 0.1.3
- 0.1.3 added `Error::GuardEpsOutOfRange` to `Error`, which is not
  `#[non_exhaustive]`. Code that matches `Error` exhaustively without a
  wildcard arm stopped compiling on a patch update. Removing the variant
  now would break 0.1.3 users the same way, so it stays. Marking `Error`
  `#[non_exhaustive]` is itself breaking and belongs in 0.2.0.

## 0.1.3 — 2026-12-28

- Bet cap for outside e-values: `EValue::guarded`,
  `EValue::guarded_product`, `DEFAULT_GUARD_EPS = 0.0089`,
  `Error::GuardEpsOutOfRange`; `tests/prereg_guard.rs` (paper 13's
  verdict rule on its recorded fixture), `examples/guarded.rs`,
  `docs/PREREG.md`, `docs/CLAIM-AUDIT.md`; README install snippet fixed.

## 0.1.2 and earlier

- `CONTRACT.md` and its compile-verified example (0.1.1, 0.1.2);
  anytime-valid e-values, betting e-processes and confidence sequences
  (0.1.0).
