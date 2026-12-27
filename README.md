# e-process

**A test whose wealth stays below `1/α` with probability at least `1 − α`,
at every time at once, so you can look at your data after every
observation and stop whenever you like without inflating the error rate.**

This crate implements e-values, betting e-processes for the mean of
`[0, 1]`-valued observations, the confidence sequences you get by inverting
them, and the two ways of combining evidence (product and mean), with the
conditions under which each one is valid. It has no dependencies.

```toml
[dependencies]
e-process = "0.1.0"
```

---

## 1. Why it exists

**The question.** *How do I decide as early as possible whether a rate,
such as an agent's pass rate, a conversion rate, or an error rate, differs
from a reference value, when I will look at the evidence after every new
observation and stop when it looks convincing?*

Classical tests cannot answer this. A p-value is calibrated for a single
look at a sample size fixed in advance. If you look after every observation
and stop the first time `p < 0.05`, the chance of a false rejection is far
above 5%. In the proving ground below a 5% z-test checked after every one
of 1,000 fair-coin observations rejected the true null in **53.1%** of
10,000 runs. With one look at `n = 1000` it rejected in 5.3%.
Armitage, McPherson & Rowe (1969) analysed this problem, and Johari et al.
(2017) document it in online A/B testing. An agent that evaluates other
agents and stops early is this kind of peeker.

E-processes fix this at the level of the probability statement. The
guarantee holds uniformly over time, so any stopping rule is allowed,
including ones that depend on the data.

**What this crate is not.**

* It is not a fixed-sample test. If you know the sample size in advance and
  will look once, a classical test is more powerful: in the proving ground
  at true mean 0.55 the one-look z-test had power 0.90, while the e-process
  had 0.51 by the same horizon. Anytime validity costs power.
* It is not a model of drift. The null hypothesis says the *conditional
  mean is constant*. Change-point detection is a different problem.
* It is not a two-sample A/B library with variance reduction, sample-ratio
  checks, and so on. Paired comparisons reduce to it (see §5), but nothing
  more.
* It is not a conformal-prediction or risk-control library.

**Neighbours.** The search below was run with `cargo search` on 2026-12-27
for "e-value", "e-process", "confidence sequence", "anytime valid",
"sequential test", and "safe-testing":

| crate | version seen | what it is |
|---|---|---|
| `variable-stats` | 0.2.0 | statistics for an A/B platform; lists confidence sequences among fixed-horizon tests, CUPED, and SRM (methods not inspected here) |
| `risksieve` | 0.2.2 | finite-sample and anytime-valid *conformal risk control* certificates |
| `ruqu-quantum-monitor` | 0.1.32 | sequential MMD testing with e-values for quantum kernel coherence (domain-specific) |
| `wald` | not checked | listed in synergy-brainstorming `SCOUTING.md` row 7 (73 downloads); not inspected here |

None of these is a general, domain-free library of e-values, betting
martingales, and confidence sequences, and that gap is why this crate
exists (`SCOUTING.md` gap #7). If you need a full experimentation platform,
use a platform crate. If you need conformal risk control, use `risksieve`.

---

## 2. Theory

### 2.1 Setting and notation

Observations `X_1, X_2, …` take values in `[0, 1]`. `F_t` is the
information in `X_1, …, X_t` (`F_0` is trivial). A quantity is
**predictable** if its value at step `t` depends only on `F_{t−1}`. `m`
always denotes a candidate (null) mean, `α ∈ (0, 1)` a significance level,
and `ln` the natural logarithm.

The null hypotheses tested here are:

* `H0(m)`, two-sided: `E[X_t | F_{t−1}] = m` for every `t`. I.i.d. data
  with mean `m` is a special case, and so is any data whose spread changes
  with the past while the conditional mean stays at `m`.
* `H0≤(m)` (`Alternative::Greater`): `E[X_t | F_{t−1}] ≤ m` for every `t`.
  `H0≥(m)` (`Alternative::Less`) is the mirror image.

### 2.2 E-values

**Definition.** An *e-value* for `H0` is a random variable `E ≥ 0` with
`E_P[E] ≤ 1` for every `P ∈ H0`.

**Fact (Markov).** `P(E ≥ 1/α) ≤ α E[E] ≤ α`. So "reject when
`E ≥ 1/α`" is a level-`α` test, and `p = min(1, 1/E)` is a valid p-value.

**Combination.** Suppose `E_1, …, E_k` are e-values for the same `H0`.

* The **mean** `(1/k) Σ E_i` is an e-value whatever the dependence between
  the `E_i`, by linearity of expectation. The same holds for a weighted
  mean whose weights are fixed in advance.
* The **product** `Π E_i` is an e-value when the `E_i` are independent, or
  more generally when each `E_i` is an e-value conditionally on
  `E_1, …, E_{i−1}`. *Without that condition it is not an e-value.*
  Counterexample: let `E = 2` with probability 1/2 and `0` otherwise. Then
  `E[E] = 1` but `E[E·E] = 2`. The test
  `product_of_dependent_e_values_exact_counterexample` checks this.

### 2.3 Test supermartingales and Ville's inequality

**Definition.** A *test supermartingale* for `H0` is a process `K_0 = 1`,
`K_t ≥ 0`, with `E_P[K_t | F_{t−1}] ≤ K_{t−1}` for every `P ∈ H0`. If the
inequality is always an equality, it is a *test martingale*. An
*e-process* is a process `E_t ≥ 0` with `E_P[E_τ] ≤ 1` for every stopping
time `τ` and every `P ∈ H0`. Every test supermartingale is an e-process,
by optional stopping.

**Theorem (Ville 1939).** If `K` is a test supermartingale for `H0`, then
for every `P ∈ H0` and every `α ∈ (0, 1)`,

```text
P( there exists t ≥ 0 with K_t ≥ 1/α ) ≤ α.
```

*Proof sketch.* Fix `n` and let `τ` be the first `t ≤ n` with
`K_t ≥ 1/α`, or `n` if there is none. By optional stopping,
`E[K_τ] ≤ K_0 = 1`. On the event `max_{t≤n} K_t ≥ 1/α` we have
`K_τ ≥ 1/α`, and `K ≥ 0` everywhere, so Markov gives
`P(max_{t≤n} K_t ≥ 1/α) ≤ α`. Let `n → ∞` (continuity from below). ∎

**Consequences.**

* *First-crossing rule.* Rejecting the first time `K_t ≥ 1/α` is a
  level-`α` test, no matter how many looks you take. This is what
  `Monitor` and `MeanTest::has_crossed` implement.
* *Optional stopping.* For any stopping time `τ`, even one chosen by
  peeking, `P(K_τ ≥ 1/α) ≤ α`. This is `EProcess::rejects_at` evaluated
  when you stop.
* *Anytime p-value.* `p_t = min(1, 1 / max_{s≤t} K_s)` is non-increasing
  and satisfies `P(exists t: p_t ≤ a) ≤ a`
  (`MeanTest::anytime_p_value`).
* *Composition over time.* If `K^(1), …, K^(k)` are test supermartingales
  for `H0` with respect to the same filtration, their mean is one too, so
  Ville applies to the mean at every step, whatever their dependence. If
  they are built on independent data streams, their product is a test
  martingale (or supermartingale) for the joint filtration. Squaring a
  single process is not: `K² ≥ 1/α` as soon as `K ≥ 1/√α`.

### 2.4 Testing a bounded mean by betting

Start with wealth `K_0 = 1`. Before seeing `X_t`, choose a predictable bet
`λ_t` and update

```text
K_t = K_{t−1} · (1 + λ_t (X_t − m)).
```

**Lemma (martingale identity).** If `E[X_t | F_{t−1}] = m`, then
`E[1 + λ_t (X_t − m) | F_{t−1}] = 1 + λ_t (m − m) = 1`, because `λ_t` is
fixed given `F_{t−1}`. So `K` is a test martingale for `H0(m)`, provided
every factor is non-negative. That requires `λ_t ∈ [−1/(1−m), 1/m]`.
If `λ_t ≥ 0` and `E[X_t | F_{t−1}] ≤ m`, the expected factor is at most 1,
so `K` is a test supermartingale for the composite null `H0≤(m)`.

**This crate's convention.** Two non-negative bets are kept: `λ⁺_t` on the
"greater" side and `λ⁻_t` on the "less" side, with

```text
K⁺_t = Π (1 + λ⁺_i (X_i − m)),      0 ≤ λ⁺_i ≤ c/m,
K⁻_t = Π (1 − λ⁻_i (X_i − m)),      0 ≤ λ⁻_i ≤ c/(1−m),
two-sided:  K_t = (K⁺_t + K⁻_t) / 2.
```

`c ∈ (0, 1)` is the truncation fraction (`max_fraction`, default 1/2).
Truncation guarantees that **every factor is at least `1 − c > 0`**, so
the wealth never hits zero, and `ln K_t` is a finite sum of `ln_1p` terms.
Wealth is accumulated in that log form, so a run of a million steps that
drives `K_t` past `f64::MAX` keeps an exact finite logarithm. The
two-sided wealth is a mean of two test martingales on one filtration, so
it is a test martingale by §2.3.

**Bets** (all predictable; then truncated as above). The regularised
running estimates of Waudby-Smith & Ramdas (2024) are

```text
μ̂_t = (1/2 + Σ_{i≤t} X_i) / (t + 1),
σ̂²_t = (1/4 + Σ_{i≤t} (X_i − μ̂_i)²) / (t + 1),
```

and step `t` uses `μ̂_{t−1}` and `σ̂²_{t−1}`. Note that `σ̂² > 0` always.

* `Bet::Grapa` (aGRAPA, the default): `g = (μ̂ − m) / (σ̂² + (μ̂ − m)²)`,
  `λ⁺ = max(g, 0)` and `λ⁻ = max(−g, 0)`. This is a second-order
  approximation to the growth-rate-optimal bet, and it adapts to whichever
  side the data favour.
* `Bet::PlugIn { alpha }`: `λ⁺ = λ⁻ = sqrt(2 ln(2/α) / (σ̂²_{t−1} · t · ln(1+t)))`.
  It does not depend on `m`, which §2.5 needs.
* `Bet::Fixed(λ)`: a constant, useful for hand-checked examples.

### 2.5 Confidence sequences

**Definition.** A `(1 − α)` *confidence sequence* (CS) for `m*` is a
sequence of sets `C_t` with `P(exists t ≥ 1: m* ∉ C_t) ≤ α`. It is a
confidence interval that is valid at every time simultaneously.

**Construction (inverting the test).** Run the plug-in bets `λ_i`, which
do not depend on `m`, and for each candidate `m` set
`K⁺_t(m) = Π (1 + min(λ_i, c/m)(X_i − m))` and
`K⁻_t(m) = Π (1 − min(λ_i, c/(1−m))(X_i − m))`. Exclude `m` at time `t` if
`K⁺_t(m) ≥ 2/α` or `K⁻_t(m) ≥ 2/α`.

**Theorem (coverage).** Suppose `E[X_t | F_{t−1}] = m*` for all `t`. Then
`K⁺(m*)` and `K⁻(m*)` are test martingales. By Ville, each reaches `2/α`
with probability at most `α/2`, so `m*` is ever excluded with probability
at most `α`.

**Lemma (monotonicity).** `K⁺_t(m)` is non-increasing in `m` and `K⁻_t(m)`
is non-decreasing. *Proof.* Fix a factor `f(m) = 1 + min(λ, c/m)(x − m)`
with `x ∈ [0, 1]`. For `m ≤ c/λ`, `f(m) = 1 + λ(x − m)`, which is
decreasing. For `m ≥ c/λ`, `f(m) = 1 − c + c·x/m`, which is non-increasing
because `x ≥ 0`. `f` is continuous at `m = c/λ`, so it is non-increasing on
`[0, 1]`, and it is positive (`≥ 1 − c`). A product of positive
non-increasing functions is non-increasing. `K⁻` is the mirror image. ∎

So the excluded set is `[0, L) ∪ (U, 1]` and the CS is the interval
`[L, U]`. Each end is found by 60 steps of bisection, rounded outwards so
the reported interval contains every kept `m`. The **running
intersection** `∩_{s≤t} C_s` is also a valid CS and never widens. If the
model holds it becomes empty with probability at most `α`, so an empty
running interval is evidence that the conditional mean is not constant.

*Relation to the literature.* Waudby-Smith & Ramdas (2024) also define the
"hedged" CS `{m : θK⁺(m) + (1−θ)K⁻(m) < 1/α}`. The rule above, with
`θ = 1/2`, excludes a subset of what the hedged rule excludes, because
`max(K⁺, K⁻) ≥ 2/α` implies `(K⁺ + K⁻)/2 ≥ 1/α`. It is therefore a valid
but wider set. It was chosen because the monotonicity lemma makes it a
provable interval with exact bisection.

### 2.6 What is proved, what is tested, what is measured

| claim | status | pinned by |
|---|---|---|
| Expected wealth factor is 1 under `H0(m)` and ≤ 1 under `H0≤(m)` | proved (§2.4); checked exactly on a 19 × 21 grid of `m × λ` | `expected_factor_is_one_under_null_and_at_most_one_under_composite_null` |
| Every factor ≥ `1 − c`, log wealth finite | proved; adversarial sweep `c ∈ {0.1, 0.5, 0.9}` × 3 bets × 2 sides × 2,000 steps | `wealth_never_drops_more_than_one_minus_c_per_step` |
| No overflow on long runs | tested: 10⁶ steps, `ln K > 10⁵`, natural value saturates to `inf` | `million_step_run_stays_finite_in_log_space` |
| Two-sided wealth = mean of one-sided wealths | by construction; tested over 300 steps | `two_sided_is_mean_of_one_sided_wealths` |
| Ville type-I control under peeking | theorem; simulated (≤ α + 3σ Monte Carlo slack) for Bernoulli, Uniform, non-i.i.d. martingale, composite null, all three bets | `tests/simulation.rs` `type_one_error_*`, `one_sided_*` |
| Naive peeking inflates type-I | simulated (rate > 4α) | `naive_peeking_inflates_type_one_error` |
| Mean of dependent e-processes valid; product needs independence | proved (§2.2–2.3); exact counterexample; simulated both ways | `product_of_dependent_e_values_exact_counterexample`, `mean_of_dependent_*`, `product_of_*` |
| CS wealth monotone in `m` | proved (§2.5); swept over 1,001 grid points × 3 data sets | `cs_wealths_are_monotone_in_m` |
| CS interval agrees with pointwise exclusion | tested on 1,001 grid points | `interval_agrees_with_excludes` (unit) |
| CS time-uniform coverage | theorem; simulated | `confidence_sequence_time_uniform_coverage` |
| Running intersection nests and shrinks | by construction; tested over 2,000 steps | `confidence_sequence_shrinks_and_running_intersection_nests` |
| Power and CS width figures | measured only (§3), single seeded runs | `examples/proving_ground.rs` |

---

## 3. Worked examples

### 3.1 By hand, then peeking (`examples/basic.rs`, quoted verbatim)

```rust
use e_process::{Alternative, Bet, ConfidenceSequence, EProcess, MeanTest, Monitor, Verdict};

fn main() -> Result<(), e_process::Error> {
    // 1. A bet you can check by hand. Null mean m = 0.5, fixed bet
    //    lambda = 1: each 1 multiplies wealth by 1 + 1*(1 - 0.5) = 1.5,
    //    each 0 by 1 + 1*(0 - 0.5) = 0.5.
    let mut hand = MeanTest::with_options(0.5, Alternative::Greater, Bet::Fixed(1.0), 0.5)?;
    let e = hand.observe_all(&[1.0, 1.0, 0.0, 1.0])?;
    assert!((e.value() - 1.6875).abs() < 1e-12); // 1.5 * 1.5 * 0.5 * 1.5
    println!("hand-checkable wealth: {}", e.value());

    // 2. Peek after every observation and stop the moment the evidence
    //    is strong enough. Pass rates of an agent: did each task succeed?
    let outcomes = [
        1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0,
        1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
    ];
    let mut test = MeanTest::new(0.5, Alternative::Greater)?; // H0: pass rate <= 50%
    let mut monitor = Monitor::new(0.05)?;
    let mut cs = ConfidenceSequence::new(0.05)?;
    for &x in &outcomes {
        test.observe(x)?;
        let interval = cs.update(x)?;
        if let Verdict::Reject { at } = monitor.observe(test.e_value()) {
            println!(
                "rejected H0 after {at} tasks: e = {:.2}, 95% CS for pass rate [{:.3}, {:.3}]",
                test.e_value().value(),
                interval.lower,
                interval.upper
            );
            break;
        }
    }
    assert!(monitor.rejected_at().is_some());
    Ok(())
}
```

Output (`cargo run --example basic`):

```text
hand-checkable wealth: 1.6875
rejected H0 after 17 tasks: e = 21.18, 95% CS for pass rate [0.495, 1.000]
```

You can check part 1 by hand: the bet is `λ = 1 = c/m`, so the factors are
`1.5, 1.5, 0.5, 1.5` and the product is `1.6875`. The running maximum was
`1.5 · 1.5 = 2.25`, so the anytime p-value is `1/2.25 ≈ 0.444`.

In part 2 the one-sided aGRAPA test rejects "pass rate ≤ 50%" after 17
tasks (14 passes), while the two-sided 95% CS still reaches down to 0.495.
These are different procedures, and neither contradicts the other. The
test bets on one side with an adaptive bet and spends all of `α` there.
The CS splits `α` between two sides and uses the `m`-independent plug-in
bet. The test is the sharper tool for a yes/no question; the CS answers
"what values are still plausible?".

### 3.2 Proving ground (`examples/proving_ground.rs`)

Command: `cargo run --release --example proving_ground`. Measured on
2026-12-27 on an AMD Ryzen AI 9 HX 370 (x86_64, WSL2, rustc 1.93.1), with a
total runtime of about 4.4 s. All randomness comes from seeded SplitMix64,
so the counts are a deterministic function of the seeds. They depend on
`f64` `ln_1p`/`exp` only through exact threshold comparisons, so they are
expected, but not verified, to be identical on other platforms.

**Type-I error under continuous peeking.** `H0: mean = 0.5` is true,
`α = 0.05`, `n = 1000` observations, peeked after every one, 10,000 runs:

| procedure | rejection rate |
|---|---|
| e-process, aGRAPA, Bernoulli(0.5) | 0.0303 (303/10000) |
| e-process, plug-in bet, Bernoulli(0.5) | 0.0365 (365/10000) |
| e-process, aGRAPA, Uniform(0, 1) | 0.0260 (260/10000) |
| e-process, aGRAPA, non-i.i.d. martingale null (spread depends on the past) | 0.0276 (276/10000) |
| **naive z-test, peeked every step** | **0.5311 (5311/10000)** |
| same z-test, one look at `n = 1000` | 0.0527 (527/10000) |

**Power.** Two-sided aGRAPA, stop at the first crossing of 20, horizon
1,000, 2,000 runs per row. The last column is the one-look z-test at
`n = 1000`, which is valid only because it looks once:

| true mean | e-process power | mean stop | median stop | fixed-n z-test power |
|---|---|---|---|---|
| 0.55 | 0.5095 | 517.9 | 540 | 0.9015 |
| 0.60 | 0.9990 | 262.1 | 234 | 1.0000 |
| 0.70 | 1.0000 | 58.0 | 49 | 1.0000 |

**Confidence sequence**, Bernoulli(0.3), `α = 0.05`, a single run with
seed 301:

| n | CS interval | CS width | fixed-n Wald 95% CI width (not anytime-valid) |
|---|---|---|---|
| 10 | [0.1206, 0.8839] | 0.7633 | 0.6198 |
| 100 | [0.1739, 0.4355] | 0.2616 | 0.1697 |
| 1000 | [0.2402, 0.3475] | 0.1073 | 0.0561 |
| 10000 | [0.2723, 0.3163] | 0.0439 | 0.0179 |

Time-uniform miscoverage (the true mean excluded at *any* `t ≤ 500`, over
500 runs) was 0.0240 (12/500).

**Composition under the null.** Peeking every step, `n = 1000`, 4,000
runs:

| combination | rejection rate |
|---|---|
| mean of two tests on the same stream (valid) | 0.0310 (124/4000) |
| product of tests on independent streams (valid) | 0.0372 (149/4000) |
| product of a test with itself (**invalid**: dependent) | 0.1343 (537/4000) |

---

## Measured: watching a CRDT merge-conflict stream (Thor revisit, 2026-12-27)

From the same revisit (SuperInstance-papers,
`white-papers/thor-revisit/01-crdt-thor-revisit.md`): merge conflicts
arrive as a Bernoulli stream (honest rate 0.05). A windowed z-test
peeked after every event false-alarmed on **98–100%** of honest streams
at nominal alpha = 0.05 (60 trials). An e-process over the same stream
held false alarms to **0–6.7%** and detected an equivocating peer
(conflict rate 0.30) in 100% of trials. `examples/conflict_watch.rs`
runs the contrast against this crate: on the honest stream the
e-process never alarms while the peeked z-test alarms at event 1,546;
on the attacked stream the e-process alarms 164 events after onset.

## 4. API guide

Every fallible operation returns `Result<_, e_process::Error>`. No
library path panics on bad input, and there is no `unwrap`/`expect` in
library code.

### `EValue`: an e-value in log space

| operation | does | cost | fails when |
|---|---|---|---|
| `EValue::new(e)` / `EValue::from_ln(l)` | wrap a value / its log | O(1) | `e` negative, infinite or NaN / `l` NaN or `+inf` → `InvalidEValue` |
| `.ln()`, `.value()` | log (exact) / natural scale (saturates to `inf`) | O(1) | — |
| `.rejects(alpha)` | `E ≥ 1/α`, compared in log space | O(1) | `alpha ∉ (0,1)` → `AlphaOutOfRange` |
| `.p_value()` | `min(1, 1/E)` | O(1) | — |
| `EValue::product(iter)` | product; **needs independence** (§2.2) | O(n) | never; empty → `ONE` |
| `EValue::mean(iter)` | mean; valid under any dependence | O(n) | empty → `NoEValues` |
| `EValue::weighted_mean(iter of (w, e))` | fixed-weight mixture | O(n) | bad weight → `InvalidWeight`; Σw = 0 → `ZeroTotalWeight` |
| `ville_threshold(alpha)` | `1/α` | O(1) | `AlphaOutOfRange` |

### `MeanTest`: a betting e-process for a bounded mean (implements `EProcess`)

| operation | does | cost | fails when |
|---|---|---|---|
| `MeanTest::new(m, alt)` | aGRAPA, `c = 1/2` | O(1) | `m ∉ (0,1)` → `NullMeanOutOfRange` |
| `MeanTest::with_options(m, alt, bet, c)` | explicit bet and truncation | O(1) | also `MaxFractionOutOfRange`, `InvalidBet`, `AlphaOutOfRange` (plug-in level) |
| `.observe(x)` | absorb one observation, return the new e-value | O(1) | `x ∉ [0,1]` → `ObservationOutOfRange`; state unchanged |
| `.observe_all(&xs)` | batch; validated first, so atomic | O(n) | as above |
| `.e_value()`, `.steps()`, `.rejects_at(alpha)` | `EProcess` trait: current wealth, count, `K_t ≥ 1/α` | O(1) | `AlphaOutOfRange` |
| `.has_crossed(alpha)`, `.max_e_value()`, `.anytime_p_value()` | running-maximum decisions (§2.3) | O(1) | `AlphaOutOfRange` |
| `.e_value_greater()`, `.e_value_less()`, `.next_bets()` | the one-sided wealths and the next truncated bets | O(1) | — |

`Alternative::{Greater, Less, TwoSided}` and `Bet::{Grapa, PlugIn { alpha }, Fixed(λ)}` are as in §2.4.

### `ConfidenceSequence` and `Interval`

| operation | does | cost | fails when |
|---|---|---|---|
| `ConfidenceSequence::new(alpha)` / `with_max_fraction(alpha, c)` | level `1 − α` | O(1) | `AlphaOutOfRange`, `MaxFractionOutOfRange` |
| `.push(x)` | store an observation | O(1) amortised | `ObservationOutOfRange` |
| `.update(x)` | push, compute the interval, intersect into the running interval | O(t) | `ObservationOutOfRange` |
| `.interval()` | the CS at the current time | O(120 t) | — |
| `.running()` | the running intersection over `update` calls | O(1) | — |
| `.excludes(m)` | the level-α sequential test of `mean = m` | O(t) | — (out-of-range `m` → `true`) |
| `.ln_wealth_greater(m)`, `.ln_wealth_less(m)` | `ln K⁺_t(m)`, `ln K⁻_t(m)` | O(t) | — |
| `Interval::{width, contains, is_empty, intersect}`, `Interval::UNIT` | interval helpers; can be empty | O(1) | — |

### `Monitor` and `Verdict`

`Monitor::new(alpha)` (`AlphaOutOfRange`) and `.observe(e) -> Verdict` (O(1)) implement the first-crossing rule for
*any* stream of e-values, such as a `MeanTest`, a mean of several tests, or
a product of independent tests. `Verdict::Reject { at }` is latched at the
first crossing. You can also call `.rejected_at()`, `.looks()` and
`.max_e_value()`.

### Composition recipe

Advance every component by one step, take `EValue::mean` (any dependence)
or `EValue::product` (independent streams) of their current `e_value()`s,
and feed the result to one `Monitor`. Section 3.2 measures all three cases.

---

## 5. Honest limitations

* **Bounded observations only.** Values must lie in `[0, 1]`. Rescale
  data in a known range `[a, b]` with `(x − a)/(b − a)`. Unbounded or
  heavy-tailed data need different e-processes, which are not provided.
* **The null is a constant conditional mean.** If the mean drifts, the
  guarantees do not apply to any fixed `m`. For example, 40 ones followed
  by 360 zeros has overall mean 0.1, but the 95% CS at `t = 400` is about
  `[0.30, 0.39]`. The CS answers a question the data violate. An empty
  running intersection is the strongest symptom.
* **Two-sample comparisons are not built in.** For paired binary outcomes
  `(X_t, Y_t)`, `D_t = (X_t − Y_t + 1)/2 ∈ [0, 1]` has mean 1/2 exactly
  when `E[X_t] = E[Y_t]` (given the past), so `MeanTest::new(0.5, …)` on
  `D_t` is a valid paired test. Unpaired designs are not covered.
* **The CS is the union-bound relaxation** of the hedged betting CS
  (§2.5). It is valid but wider. Measured widths are 1.5–2.5 times the
  (non-anytime-valid) Wald interval at `n = 100…10000` (§3.2). The plug-in
  bet is not tuned to a known horizon.
* **The CS costs memory and time.** It stores every observation (O(t)
  memory). `interval()` costs about 120 passes over the data, so calling
  `update` after every one of `n` observations is O(n²) in total.
  `MeanTest` itself is O(1) per step and O(1) memory.
* **Conservative in practice.** Measured type-I rates were 0.026–0.037 at
  `α = 0.05` over 1,000 steps. Ville's bound is not tight for
  discrete-time, finite-horizon runs.
* **Lower power than fixed-horizon tests** when the horizon is known and
  you look only once (§3.2: 0.51 vs 0.90 at mean 0.55).
* **Floating point.** Wealth is exact up to `f64` rounding of `ln_1p`. The
  natural-scale `EValue::value()` saturates to `inf` above `e^709.78`;
  `ln()` does not. `EValue::product` clamps an (astronomically unlikely)
  `+inf` log sum to `f64::MAX`.
* **Platform.** The crate needs `std` (it uses `Vec` and
  `std::error::Error`) and has no `unsafe`. The declared MSRV is 1.70 but
  has only been built and tested with rustc 1.93.1.
* **Not provided:** mixture/universal-inference e-processes, e-values for
  composite parametric nulls, e-BH multiple testing, and change detection.

---

## 6. Interconnections

`e-process` is the anytime-valid layer of the honest-uncertainty line in
the SuperInstance estate. It fills
[synergy-brainstorming](https://github.com/SuperInstance/synergy-brainstorming)
`SCOUTING.md` gap #7.

* **[which-way](https://github.com/SuperInstance/which-way)** makes its
  claim hold by randomising each push with a coin, and then reports a
  fixed-sample answer at a level such as 0.05. When per-push evidence is
  scored into `[0, 1]`, a `MeanTest` on those scores lets you stop pushing
  the moment the evidence suffices, at the same level and without fixing
  the number of pushes in advance. The handoff is one `f64` in `[0, 1]`
  per push.
* **[by-bearing](https://github.com/SuperInstance/by-bearing)** answers
  "how far?" with `far = ∞` when the manoeuvre has not shown. The
  confidence sequence has the same discipline: `Interval::UNIT` before
  data, and an interval that shrinks only as fast as the evidence allows.
  "Not yet known" is a first-class answer in both.
* **[conservation-core](https://github.com/SuperInstance/conservation-core)**
  tracks budgets with a `Ledger`. Significance is a budget too: a family of
  monitors at levels `α_i` with `Σ α_i ≤ α` has family-wise error at most
  `α` by the union bound, and a fixed-weight `EValue::weighted_mean` spends
  one `α` across many e-processes. The shared quantity is the `α` share,
  an `f64`. Neither crate depends on the other.

---

## 7. References

* J. Ville. *Étude critique de la notion de collectif.* Gauthier-Villars,
  Paris, 1939. (Ville's inequality.)
* I. Waudby-Smith and A. Ramdas. "Estimating means of bounded random
  variables by betting." *Journal of the Royal Statistical Society,
  Series B* 86(1):1–27, 2024. arXiv:2010.09686. (aGRAPA, predictable
  plug-in bets, regularised estimates, hedged betting CS.)
* A. Ramdas, P. Grünwald, V. Vovk and G. Shafer. "Game-theoretic
  statistics and safe anytime-valid inference." *Statistical Science*
  38(4):576–601, 2023. arXiv:2210.01948.
* V. Vovk and R. Wang. "E-values: Calibration, combination and
  applications." *Annals of Statistics* 49(3):1736–1754, 2021. (Averaging
  and multiplying e-values.)
* P. Grünwald, R. de Heide and W. Koolen. "Safe testing." *Journal of the
  Royal Statistical Society, Series B*, 2024. arXiv:1906.07801.
* S. R. Howard, A. Ramdas, J. McAuliffe and J. Sekhon. "Time-uniform,
  nonparametric, nonasymptotic confidence sequences." *Annals of
  Statistics* 49(2):1055–1080, 2021.
* G. Shafer. "Testing by betting: a strategy for statistical and
  scientific communication." *Journal of the Royal Statistical Society,
  Series A* 184(2):407–431, 2021.
* P. Armitage, C. K. McPherson and B. C. Rowe. "Repeated significance tests
  on accumulating data." *Journal of the Royal Statistical Society,
  Series A* 132(2):235–244, 1969.
* R. Johari, P. Koomen, L. Pekelis and D. Walsh. "Peeking at A/B tests:
  why it matters, and what to do about it." *KDD* 2017.
* G. L. Steele Jr., D. Lea and C. H. Flood. "Fast splittable pseudorandom
  number generators." *OOPSLA* 2014. (SplitMix64, used by the tests.)

## License

MIT. See [LICENSE](LICENSE).
