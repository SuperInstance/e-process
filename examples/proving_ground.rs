//! Seeded proving ground. Every number printed is a deterministic function
//! of the seeds below (SplitMix64, no dependencies).
//!
//! Run: `cargo run --release --example proving_ground`
//!
//! With `-- md` it prints the README's tables as markdown rows (checked
//! verbatim against README.md); with `-- json` it prints the data the
//! README's figures are drawn from (`docs/figures/make_figures.py`).

#[path = "../tests/common/mod.rs"]
mod common;

use common::{fixed_horizon_rejects, naive_peeking_rejects, SplitMix64};
use e_process::{Alternative, Bet, ConfidenceSequence, EProcess, EValue, MeanTest, Monitor};

const ALPHA: f64 = 0.05;
const Z: f64 = 1.959_964; // two-sided 5% normal quantile
const N: usize = 1000;

fn rate(hits: usize, reps: usize) -> String {
    format!("{:.4} ({hits}/{reps})", hits as f64 / reps as f64)
}

/// Run `reps` streams of length N from `draw`, peeking after every
/// observation; count streams whose e-process ever reached 1/alpha.
fn ever_rejects(
    seed: u64,
    reps: usize,
    bet: Bet,
    draw: impl Fn(&mut SplitMix64, f64) -> f64,
) -> usize {
    let mut rng = SplitMix64::new(seed);
    let mut hits = 0;
    for _ in 0..reps {
        let mut t = MeanTest::with_options(0.5, Alternative::TwoSided, bet, 0.5).expect("valid");
        let mut prev = 0.5;
        for _ in 0..N {
            let x = draw(&mut rng, prev);
            prev = x;
            t.observe(x).expect("in range");
        }
        hits += usize::from(t.has_crossed(ALPHA).expect("valid alpha"));
    }
    hits
}

// ------------------------------------------------------------------ 1
struct TypeOne {
    reps: usize,
    agrapa_bern: usize,
    plugin_bern: usize,
    agrapa_unif: usize,
    agrapa_mart: usize,
    naive: usize,
    fixed: usize,
}

fn type_one() -> TypeOne {
    let reps = 10_000;
    let bern = |r: &mut SplitMix64, _: f64| r.bernoulli(0.5);
    let unif = |r: &mut SplitMix64, _: f64| r.uniform();
    // Conditional mean 0.5 every step, spread depends on the last value.
    let mart = |r: &mut SplitMix64, prev: f64| {
        let a = if prev > 0.5 { 0.5 } else { 0.1 };
        if r.bernoulli(0.5) > 0.5 {
            0.5 + a
        } else {
            0.5 - a
        }
    };
    let agrapa_bern = ever_rejects(101, reps, Bet::Grapa, bern);
    let plugin_bern = ever_rejects(102, reps, Bet::PlugIn { alpha: ALPHA }, bern);
    let agrapa_unif = ever_rejects(103, reps, Bet::Grapa, unif);
    let agrapa_mart = ever_rejects(104, reps, Bet::Grapa, mart);
    let mut rng = SplitMix64::new(105);
    let (mut naive, mut fixed) = (0, 0);
    for _ in 0..reps {
        let xs: Vec<f64> = (0..N).map(|_| rng.bernoulli(0.5)).collect();
        naive += usize::from(naive_peeking_rejects(&xs, 0.5, 0.25, Z));
        fixed += usize::from(fixed_horizon_rejects(&xs, 0.5, 0.25, Z));
    }
    TypeOne {
        reps,
        agrapa_bern,
        plugin_bern,
        agrapa_unif,
        agrapa_mart,
        naive,
        fixed,
    }
}

// ------------------------------------------------------------------ 2
struct PowerRow {
    p: f64,
    power: f64,
    mean: f64,
    median: usize,
    fixed: f64,
}

fn power() -> (usize, Vec<PowerRow>) {
    let reps = 2000;
    let mut rows = Vec::new();
    for (k, p) in [0.55, 0.6, 0.7].into_iter().enumerate() {
        let mut rng = SplitMix64::new(200 + k as u64);
        let (mut hits, mut fixed_hits) = (0, 0);
        let mut stops = Vec::new();
        for _ in 0..reps {
            let xs: Vec<f64> = (0..N).map(|_| rng.bernoulli(p)).collect();
            fixed_hits += usize::from(fixed_horizon_rejects(&xs, 0.5, 0.25, Z));
            let mut t = MeanTest::new(0.5, Alternative::TwoSided).expect("valid");
            for (i, &x) in xs.iter().enumerate() {
                t.observe(x).expect("in range");
                if t.rejects_at(ALPHA).expect("valid alpha") {
                    hits += 1;
                    stops.push(i + 1);
                    break;
                }
            }
        }
        stops.sort_unstable();
        let mean = stops.iter().sum::<usize>() as f64 / stops.len().max(1) as f64;
        let median = stops.get(stops.len() / 2).copied().unwrap_or(0);
        rows.push(PowerRow {
            p,
            power: hits as f64 / reps as f64,
            mean,
            median,
            fixed: fixed_hits as f64 / reps as f64,
        });
    }
    (reps, rows)
}

// ------------------------------------------------------------------ 3
struct CsRow {
    t: usize,
    lower: f64,
    upper: f64,
    width: f64,
    wald: f64,
}

fn confidence_sequence() -> (Vec<CsRow>, usize, usize, usize) {
    let mut rng = SplitMix64::new(301);
    let mut cs = ConfidenceSequence::new(ALPHA).expect("valid");
    let mut sum = 0.0;
    let mut rows = Vec::new();
    for t in 1..=10_000usize {
        let x = rng.bernoulli(0.3);
        sum += x;
        cs.push(x).expect("in range");
        if [10, 100, 1000, 10_000].contains(&t) {
            let iv = cs.interval();
            let ph = sum / t as f64;
            let wald = 2.0 * Z * (ph * (1.0 - ph) / t as f64).sqrt();
            rows.push(CsRow {
                t,
                lower: iv.lower,
                upper: iv.upper,
                width: iv.width(),
                wald,
            });
        }
    }
    let (creps, cn) = (500, 500);
    let mut rng = SplitMix64::new(302);
    let mut misses = 0;
    for _ in 0..creps {
        let mut cs = ConfidenceSequence::new(ALPHA).expect("valid");
        for _ in 0..cn {
            cs.push(rng.bernoulli(0.3)).expect("in range");
            if cs.excludes(0.3) {
                misses += 1;
                break;
            }
        }
    }
    (rows, misses, creps, cn)
}

// ------------------------------------------------------------------ 4
fn compose() -> (usize, [usize; 3]) {
    let reps = 4000;
    let run = |seed: u64, mode: u8| {
        let mut rng = SplitMix64::new(seed);
        let mut hits = 0;
        for _ in 0..reps {
            let mut a = MeanTest::new(0.5, Alternative::TwoSided).expect("valid");
            let mut b = MeanTest::with_options(
                0.5,
                Alternative::TwoSided,
                Bet::PlugIn { alpha: ALPHA },
                0.5,
            )
            .expect("valid");
            let mut mon = Monitor::new(ALPHA).expect("valid");
            for _ in 0..N {
                let x = rng.bernoulli(0.5);
                a.observe(x).expect("in range");
                // mode 1: b sees an independent stream
                let y = if mode == 1 { rng.bernoulli(0.5) } else { x };
                b.observe(y).expect("in range");
                let e = match mode {
                    0 => EValue::mean([a.e_value(), b.e_value()]).expect("non-empty"),
                    1 => EValue::product([a.e_value(), b.e_value()]),
                    _ => EValue::product([a.e_value(), a.e_value()]),
                };
                mon.observe(e);
            }
            hits += usize::from(mon.rejected_at().is_some());
        }
        hits
    };
    (reps, [run(401, 0), run(402, 1), run(403, 2)])
}

// ------------------------------------------------------------------ 5
/// Peeking over a longer horizon: the naive z-test and the two-sided aGRAPA
/// e-process watch the *same* fair-coin streams; record each one's first
/// rejection time. Returns (reps, horizon, z first times, e first times).
fn peeking_long() -> (usize, usize, Vec<usize>, Vec<usize>) {
    let (reps, horizon) = (2000usize, 10_000usize);
    let mut rng = SplitMix64::new(106);
    let (mut zt, mut et) = (Vec::new(), Vec::new());
    for _ in 0..reps {
        let xs: Vec<f64> = (0..horizon).map(|_| rng.bernoulli(0.5)).collect();
        let mut sum = 0.0;
        let mut zfirst = None;
        for (i, &x) in xs.iter().enumerate() {
            sum += x;
            let t = (i + 1) as f64;
            let z = (sum / t - 0.5) / (0.25 / t).sqrt();
            if z.abs() >= Z {
                zfirst = Some(i + 1);
                break;
            }
        }
        // same rule as tests/common::naive_peeking_rejects
        assert_eq!(zfirst.is_some(), naive_peeking_rejects(&xs, 0.5, 0.25, Z));
        if let Some(t) = zfirst {
            zt.push(t);
        }
        let mut test = MeanTest::new(0.5, Alternative::TwoSided).expect("valid");
        for (i, &x) in xs.iter().enumerate() {
            test.observe(x).expect("in range");
            if test.has_crossed(ALPHA).expect("valid alpha") {
                et.push(i + 1);
                break;
            }
        }
    }
    (reps, horizon, zt, et)
}

fn by(times: &[usize], n: usize) -> usize {
    times.iter().filter(|&&t| t <= n).count()
}

fn main() {
    let mode = std::env::args().nth(1).unwrap_or_default();
    match mode.as_str() {
        "md" => print_md(),
        "json" => print_json(),
        _ => print_plain(),
    }
}

/// The original report (unchanged since 0.1.2).
fn print_plain() {
    let a = type_one();
    let reps = a.reps;
    println!("== 1. Type-I error under continuous peeking (H0: mean = 0.5 true, n = {N}, alpha = {ALPHA}, {reps} runs)");
    println!(
        "  e-process aGRAPA, Bernoulli(0.5)        : {}",
        rate(a.agrapa_bern, reps)
    );
    println!(
        "  e-process plug-in, Bernoulli(0.5)       : {}",
        rate(a.plugin_bern, reps)
    );
    println!(
        "  e-process aGRAPA, Uniform(0,1)          : {}",
        rate(a.agrapa_unif, reps)
    );
    println!(
        "  e-process aGRAPA, non-i.i.d. martingale : {}",
        rate(a.agrapa_mart, reps)
    );
    println!(
        "  naive z-test, peeked every step         : {}",
        rate(a.naive, reps)
    );
    println!(
        "  same z-test, one look at n = {N}       : {}",
        rate(a.fixed, reps)
    );

    let (reps, rows) = power();
    println!("\n== 2. Power (H0: mean = 0.5 two-sided, aGRAPA, stop at first crossing, horizon {N}, {reps} runs)");
    println!(
        "  true p | e-process power | mean stop | median stop | fixed-n z-test power at n={N}"
    );
    for r in &rows {
        println!(
            "  {:<6} | {:<15.4} | {:>9.1} | {:>11} | {:.4}",
            r.p, r.power, r.mean, r.median, r.fixed
        );
    }

    let (rows, misses, creps, cn) = confidence_sequence();
    println!("\n== 3. Confidence sequence for a Bernoulli(0.3) mean (alpha = {ALPHA}, seed 301)");
    println!("  n      | CS interval          | CS width | fixed-n Wald 95% CI width (not anytime-valid)");
    for r in &rows {
        println!(
            "  {:<6} | [{:.4}, {:.4}]     | {:.4}   | {:.4}",
            r.t, r.lower, r.upper, r.width, r.wald
        );
    }
    println!(
        "  time-uniform miscoverage over t = 1..{cn}: {}",
        rate(misses, creps)
    );

    let (reps, c) = compose();
    println!("\n== 4. Composition under the null (peeking every step, n = {N}, {reps} runs)");
    println!(
        "  mean of two tests on the same stream (valid)       : {}",
        rate(c[0], reps)
    );
    println!(
        "  product of tests on independent streams (valid)    : {}",
        rate(c[1], reps)
    );
    println!(
        "  product of a test with itself (INVALID, dependent) : {}",
        rate(c[2], reps)
    );
}

/// The README's tables, as markdown rows.
fn print_md() {
    let a = type_one();
    let r = a.reps;
    println!("| procedure | rejection rate |");
    println!("|---|---|");
    println!(
        "| e-process, aGRAPA, Bernoulli(0.5) | {} |",
        rate(a.agrapa_bern, r)
    );
    println!(
        "| e-process, plug-in bet, Bernoulli(0.5) | {} |",
        rate(a.plugin_bern, r)
    );
    println!(
        "| e-process, aGRAPA, Uniform(0, 1) | {} |",
        rate(a.agrapa_unif, r)
    );
    println!(
        "| e-process, aGRAPA, non-i.i.d. martingale null (spread depends on the past) | {} |",
        rate(a.agrapa_mart, r)
    );
    println!(
        "| **naive z-test, peeked every step** | **{}** |",
        rate(a.naive, r)
    );
    println!(
        "| same z-test, one look at `n = {N}` | {} |",
        rate(a.fixed, r)
    );

    println!();
    let (_, rows) = power();
    println!("| true mean | e-process power | mean stop | median stop | fixed-n z-test power |");
    println!("|---|---|---|---|---|");
    for p in &rows {
        println!(
            "| {:.2} | {:.4} | {:.1} | {} | {:.4} |",
            p.p, p.power, p.mean, p.median, p.fixed
        );
    }

    println!();
    let (rows, misses, creps, cn) = confidence_sequence();
    println!("| n | CS interval | CS width | fixed-n Wald 95% CI width (not anytime-valid) |");
    println!("|---|---|---|---|");
    for c in &rows {
        println!(
            "| {} | [{:.4}, {:.4}] | {:.4} | {:.4} |",
            c.t, c.lower, c.upper, c.width, c.wald
        );
    }
    println!();
    println!(
        "time-uniform miscoverage over t = 1..{cn}: {}",
        rate(misses, creps)
    );

    println!();
    let (reps, c) = compose();
    println!("| combination | rejection rate |");
    println!("|---|---|");
    println!(
        "| mean of two tests on the same stream (valid) | {} |",
        rate(c[0], reps)
    );
    println!(
        "| product of tests on independent streams (valid) | {} |",
        rate(c[1], reps)
    );
    println!(
        "| product of a test with itself (**invalid**: dependent) | {} |",
        rate(c[2], reps)
    );

    println!();
    let (reps, _, zt, et) = peeking_long();
    println!("| looks so far | naive z-test, peeked every step | e-process, aGRAPA, two-sided |");
    println!("|---|---|---|");
    for n in [10usize, 100, 1000, 10_000] {
        println!(
            "| {n} | {} | {} |",
            rate(by(&zt, n), reps),
            rate(by(&et, n), reps)
        );
    }
}

fn fmt_list(xs: impl IntoIterator<Item = f64>, digits: usize) -> String {
    xs.into_iter()
        .map(|x| {
            if x.is_finite() {
                format!("{x:.digits$}")
            } else {
                "null".to_string()
            }
        })
        .collect::<Vec<_>>()
        .join(",")
}

/// Data for docs/figures/make_figures.py.
fn print_json() {
    let mut out = String::from("{");

    // Wealth paths: two-sided aGRAPA, 8 null streams and 8 with mean 0.6.
    for (name, seed, p) in [("null", 501u64, 0.5), ("alt", 502, 0.6)] {
        let mut rng = SplitMix64::new(seed);
        let mut paths = Vec::new();
        for _ in 0..8 {
            let mut t = MeanTest::new(0.5, Alternative::TwoSided).expect("valid");
            let mut pts = vec![0.0];
            for i in 1..=600 {
                let e = t.observe(rng.bernoulli(p)).expect("in range");
                if i % 2 == 0 {
                    pts.push(e.ln() / std::f64::consts::LN_10);
                }
            }
            paths.push(format!("[{}]", fmt_list(pts, 3)));
        }
        out += &format!("\"paths_{name}\":[{}],", paths.join(","));
    }

    // Peeking: cumulative first-rejection curves on a log grid.
    let (reps, horizon, zt, et) = peeking_long();
    let mut grid = Vec::new();
    let mut n = 1.0f64;
    while (n as usize) <= horizon {
        grid.push(n as usize);
        n *= 1.12;
    }
    grid.push(horizon);
    grid.dedup();
    let z: Vec<f64> = grid
        .iter()
        .map(|&n| by(&zt, n) as f64 / reps as f64)
        .collect();
    let e: Vec<f64> = grid
        .iter()
        .map(|&n| by(&et, n) as f64 / reps as f64)
        .collect();
    out += &format!(
        "\"peek_n\":[{}],\"peek_z\":[{}],\"peek_e\":[{}],\"peek_reps\":{reps},",
        grid.iter()
            .map(|g| g.to_string())
            .collect::<Vec<_>>()
            .join(","),
        fmt_list(z, 4),
        fmt_list(e, 4)
    );

    // Confidence sequence funnel, seed 301 (the run of table 3).
    let mut rng = SplitMix64::new(301);
    let mut cs = ConfidenceSequence::new(ALPHA).expect("valid");
    let mut sum = 0.0;
    let mut marks = Vec::new();
    let mut n = 5.0f64;
    while n <= 10_000.0 {
        marks.push(n.round() as usize);
        n *= 1.25;
    }
    marks.push(10_000);
    marks.dedup();
    let mut rows = Vec::new();
    for t in 1..=10_000usize {
        let x = rng.bernoulli(0.3);
        sum += x;
        cs.push(x).expect("in range");
        if marks.contains(&t) {
            let iv = cs.interval();
            let ph = sum / t as f64;
            let half = Z * (ph * (1.0 - ph) / t as f64).sqrt();
            rows.push(format!(
                "[{t},{:.5},{:.5},{:.5},{:.5}]",
                iv.lower,
                iv.upper,
                (ph - half).max(0.0),
                (ph + half).min(1.0)
            ));
        }
    }
    out += &format!("\"cs\":[{}],", rows.join(","));

    // Bet cap on the recorded-failure fixture: 50 factors of 10^2.26, one
    // factor that underflowed to exactly 0, then (illustration only) 20 more
    // ordinary factors of 10^2.26.
    let eps = 0.01;
    let mut factors: Vec<EValue> = (0..50)
        .map(|_| EValue::new(10f64.powf(2.26)).expect("valid"))
        .collect();
    factors.push(EValue::new(0.0).expect("valid"));
    factors.extend((0..20).map(|_| EValue::new(10f64.powf(2.26)).expect("valid")));
    let (mut naive, mut guarded) = (vec![0.0], vec![0.0]);
    let (mut acc_n, mut acc_g) = (EValue::ONE, EValue::ONE);
    for &f in &factors {
        acc_n = EValue::product([acc_n, f]);
        acc_g = EValue::product([acc_g, f.guarded(eps).expect("valid eps")]);
        naive.push(acc_n.ln() / std::f64::consts::LN_10);
        guarded.push(acc_g.ln() / std::f64::consts::LN_10);
    }
    out += &format!(
        "\"cap_naive\":[{}],\"cap_guarded\":[{}]}}",
        fmt_list(naive, 3),
        fmt_list(guarded, 3)
    );
    println!("{out}");
}
