//! The guard's verdict rule on two seeded scenario families (folded into
//! 0.1.4 from a parallel 0.1.3 build). `tests/prereg_guard.rs` applies the
//! same four bounds to paper 13's single recorded fixture; this file applies
//! them to 2,000 runs per family and adds a type-I check.
//!
//! The four thresholds were fixed in the publishing programme's Stage 2
//! rulings before this code was written; the two scenario families below
//! were fixed in this file before the first run and not tuned afterwards.
//! The rule tests robustness to one bad factor and the price paid for it.
//! It does not test detection speed against CUSUM, mixture SPRT or alpha
//! spending, nor behaviour under correlated data.
//!
//! Verdict rule, with `ε = RECOMMENDED_GUARD = 0.01` and `α = 0.05`:
//!
//! 1. Guarded minimum `log10 E` over every step of every corrupted run is
//!    above −300 (no float underflow, no frozen product).
//! 2. The worst single-step drop of the guarded `log10 E` is at most
//!    2.05 dex.
//! 3. In-distribution cost: on clean runs, the guarded mean final `ln E`
//!    is at least 98% of the naive one.
//! 4. Steps to threshold: on clean runs, the median first step at which the
//!    product reaches `1/α` grows by at most 25%.
//!
//! Families (N = 400 steps, R = 2000 seeds each, SplitMix64):
//!
//! * **A, betting factors.** `x ~ Bernoulli(0.7)`, null mean `m = 0.5`.
//!   A plug-in bettor outside the crate: `p̂` is the Laplace estimate from
//!   the past, `λ = clamp((p̂ − m)/(m(1 − m)), 0, 1.9)`, factor
//!   `1 + λ(x − m)` (always ≥ 0.05 in distribution).
//! * **B, calibrated p-values.** `p = u^(1/0.4)` (density `0.4 p^−0.6`),
//!   factor `0.5 · p^−0.5` (the κ = ½ calibrator).
//!
//! A corrupted run replaces the factor at step 100 with exactly 0.
//! Validity is checked separately: under the null (A with `x ~
//! Bernoulli(0.5)`, B with uniform `p`), a `Monitor` on the guarded product
//! rejects at most `α` plus three standard errors of the time.

mod common;

use common::{slack, SplitMix64};
use e_process::{EValue, Monitor};

/// Paper 13's pre-committed fraction (worst single-step loss 2.00 dex).
const RECOMMENDED_GUARD: f64 = 0.01;

const N: usize = 400;
const R: u64 = 2000;
const ALPHA: f64 = 0.05;
const BAD_STEP: usize = 100;

#[derive(Clone, Copy)]
enum Family {
    Betting { p: f64 },
    Calibrated { a: Option<f64> },
}

/// One run's factors (natural scale).
fn factors(family: Family, seed: u64) -> Vec<f64> {
    let mut rng = SplitMix64::new(seed);
    match family {
        Family::Betting { p } => {
            let m: f64 = 0.5;
            let (mut ones, mut n) = (0.0_f64, 0.0_f64);
            (0..N)
                .map(|_| {
                    let p_hat = (ones + 1.0) / (n + 2.0);
                    let lambda = ((p_hat - m) / (m * (1.0 - m))).clamp(0.0, 1.9);
                    let x = rng.bernoulli(p);
                    ones += x;
                    n += 1.0;
                    1.0 + lambda * (x - m)
                })
                .collect()
        }
        Family::Calibrated { a } => (0..N)
            .map(|_| {
                let u = 1.0 - rng.uniform(); // (0, 1]
                let pv = match a {
                    Some(a) => u.powf(1.0 / a),
                    None => u,
                };
                0.5 / pv.sqrt()
            })
            .collect(),
    }
}

/// Running log10 wealth for the naive and the guarded product.
fn paths(fs: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let (mut naive, mut guarded) = (EValue::ONE, EValue::ONE);
    let mut out = (Vec::with_capacity(fs.len()), Vec::with_capacity(fs.len()));
    for &f in fs {
        let e = EValue::new(f).unwrap();
        naive = EValue::product([naive, e]);
        guarded = EValue::product([guarded, e.guarded(RECOMMENDED_GUARD).unwrap()]);
        out.0.push(naive.ln() / std::f64::consts::LN_10);
        out.1.push(guarded.ln() / std::f64::consts::LN_10);
    }
    out
}

fn first_crossing(log10_path: &[f64]) -> usize {
    let thr = (1.0 / ALPHA).log10();
    log10_path
        .iter()
        .position(|&l| l >= thr)
        .map_or(N + 1, |i| i + 1)
}

fn median(mut v: Vec<usize>) -> f64 {
    v.sort_unstable();
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2] as f64
    } else {
        (v[n / 2 - 1] + v[n / 2]) as f64 / 2.0
    }
}

struct Verdict {
    min_log10: f64,
    worst_drop: f64,
    cost: f64,
    inflation: f64,
    recovered: f64,
    naive_recovered: f64,
}

fn run(family: Family, seed_base: u64) -> Verdict {
    let (mut min_log10, mut worst_drop) = (f64::INFINITY, 0.0_f64);
    let (mut recovered, mut naive_recovered) = (0u64, 0u64);
    let (mut sum_naive, mut sum_guarded) = (0.0, 0.0);
    let (mut cross_naive, mut cross_guarded) = (Vec::new(), Vec::new());
    for s in 0..R {
        let clean = factors(family, seed_base + s);

        // Clean run: cost and steps to threshold.
        let (n, g) = paths(&clean);
        sum_naive += n[N - 1];
        sum_guarded += g[N - 1];
        cross_naive.push(first_crossing(&n));
        cross_guarded.push(first_crossing(&g));

        // Corrupted run: one exact zero.
        let mut bad = clean;
        bad[BAD_STEP] = 0.0;
        let (n, g) = paths(&bad);
        let mut prev = 0.0;
        for &l in &g {
            min_log10 = min_log10.min(l);
            worst_drop = worst_drop.max(prev - l);
            prev = l;
        }
        let thr = (1.0 / ALPHA).log10();
        if g[BAD_STEP..].iter().any(|&l| l >= thr) {
            recovered += 1;
        }
        if n[BAD_STEP..].iter().any(|&l| l >= thr) {
            naive_recovered += 1;
        }
    }
    Verdict {
        min_log10,
        worst_drop,
        cost: 1.0 - sum_guarded / sum_naive,
        inflation: median(cross_guarded) / median(cross_naive) - 1.0,
        recovered: recovered as f64 / R as f64,
        naive_recovered: naive_recovered as f64 / R as f64,
    }
}

fn check(name: &str, v: &Verdict) {
    println!(
        "{name}: min log10 E {:.2}, worst drop {:.4} dex, cost {:.4}%, \
         steps-to-threshold inflation {:.2}%, guarded recovers after the zero in {:.1}% \
         (naive {:.1}%)",
        v.min_log10,
        v.worst_drop,
        100.0 * v.cost,
        100.0 * v.inflation,
        100.0 * v.recovered,
        100.0 * v.naive_recovered
    );
    assert!(v.min_log10 > -300.0, "{name}: rule 1");
    assert!(v.worst_drop <= 2.05, "{name}: rule 2");
    assert!(v.cost <= 0.02, "{name}: rule 3");
    assert!(v.inflation <= 0.25, "{name}: rule 4");
    // Not part of the rule; mathematical facts about the naive product.
    assert_eq!(
        v.naive_recovered, 0.0,
        "a zero factor ends the naive product"
    );
}

#[test]
fn verdict_rule_family_a_betting_factors() {
    check("A betting", &run(Family::Betting { p: 0.7 }, 1_000_000));
}

#[test]
fn verdict_rule_family_b_calibrated_p_values() {
    check(
        "B calibrated",
        &run(Family::Calibrated { a: Some(0.4) }, 2_000_000),
    );
}

fn null_rejection_rate(family: Family, seed_base: u64) -> f64 {
    let mut rejections = 0;
    for s in 0..R {
        let mut wealth = EValue::ONE;
        let mut mon = Monitor::new(ALPHA).unwrap();
        for f in factors(family, seed_base + s) {
            let e = EValue::new(f).unwrap().guarded(RECOMMENDED_GUARD).unwrap();
            wealth = EValue::product([wealth, e]);
            mon.observe(wealth);
        }
        if mon.rejected_at().is_some() {
            rejections += 1;
        }
    }
    rejections as f64 / R as f64
}

#[test]
fn guard_keeps_the_type_i_error_under_alpha() {
    for (name, family, seed) in [
        ("A null", Family::Betting { p: 0.5 }, 3_000_000),
        ("B null", Family::Calibrated { a: None }, 4_000_000),
    ] {
        let rate = null_rejection_rate(family, seed);
        println!("{name}: guarded rejection rate {rate:.4} (alpha {ALPHA})");
        assert!(rate <= ALPHA + slack(ALPHA, R as usize), "{name}: {rate}");
    }
}
