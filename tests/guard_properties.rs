//! The bet cap's stated properties, one test each (folded into 0.1.4 from a
//! parallel 0.1.3 build; `tests/prereg_guard.rs` holds the verdict rule on
//! paper 13's fixture).

use e_process::{EValue, Error};

/// Paper 13's pre-committed fraction: worst single-step loss exactly 2 dex.
const RECOMMENDED_GUARD: f64 = 0.01;

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * (1.0 + a.abs().max(b.abs()))
}

const ES: [f64; 7] = [0.0, 1e-300, 0.05, 0.6, 1.0, 1.4, 1e12];

#[test]
fn guard_is_the_fixed_weight_mixture_with_one() {
    for eps in [1e-6, 0.01, 0.3, 0.9] {
        for e in ES {
            let e = EValue::new(e).unwrap();
            let g = e.guarded(eps).unwrap();
            let m = EValue::weighted_mean([(1.0 - eps, e), (eps, EValue::ONE)]).unwrap();
            assert!(close(g.ln(), m.ln()), "eps={eps} e={}", e.value());
        }
    }
}

#[test]
fn guard_on_a_betting_factor_is_the_smaller_bet() {
    // (1 − ε)(1 + λ(x − m)) + ε = 1 + (1 − ε)λ(x − m).
    let eps = RECOMMENDED_GUARD;
    for (lambda, m) in [(0.8, 0.5), (1.9, 0.5), (2.0, 0.5), (3.0, 0.3)] {
        for x in [0.0, 0.25, 1.0] {
            let f: f64 = 1.0 + lambda * (x - m);
            if f < 0.0 {
                continue;
            }
            let g = EValue::new(f).unwrap().guarded(eps).unwrap();
            let smaller = 1.0 + (1.0 - eps) * lambda * (x - m);
            assert!(close(g.value(), smaller), "lambda={lambda} x={x}");
        }
    }
}

#[test]
fn guard_bounds_hold() {
    for eps in [0.001, RECOMMENDED_GUARD, 0.2] {
        for e in ES {
            let g = EValue::new(e).unwrap().guarded(eps).unwrap().value();
            assert!(g >= eps * (1.0 - 1e-15), "floor: eps={eps} e={e}");
            assert!(
                g >= (1.0 - eps) * e * (1.0 - 1e-15),
                "ratio: eps={eps} e={e}"
            );
            // Guarding moves every factor towards 1, never past it.
            assert!((g - 1.0).abs() <= (e - 1.0).abs() * (1.0 + 1e-15) + 1e-15);
        }
    }
    // One zero factor costs exactly log10(1/eps) dex: 2 for the default.
    let g = EValue::new(0.0)
        .unwrap()
        .guarded(RECOMMENDED_GUARD)
        .unwrap();
    assert!(close(-g.ln() / std::f64::consts::LN_10, 2.0));
}

#[test]
fn guarded_product_matches_the_running_form_and_survives_zeros() {
    let es: Vec<EValue> = [3.0, 0.0, 2.0, 0.0, 5.0, 1e-300, 4.0]
        .iter()
        .map(|&e| EValue::new(e).unwrap())
        .collect();
    let batch = EValue::guarded_product(es.iter().copied(), RECOMMENDED_GUARD).unwrap();
    let mut running = EValue::ONE;
    for e in &es {
        running = EValue::product([running, e.guarded(RECOMMENDED_GUARD).unwrap()]);
    }
    assert!(close(batch.ln(), running.ln()));
    assert!(batch.ln().is_finite());
    assert_eq!(EValue::product(es.iter().copied()).value(), 0.0);
    assert_eq!(
        EValue::guarded_product(std::iter::empty(), RECOMMENDED_GUARD).unwrap(),
        EValue::ONE
    );
}

#[test]
fn guard_rejects_eps_outside_the_open_unit_interval() {
    let e = EValue::new(2.0).unwrap();
    for eps in [0.0, 1.0, -0.1, 1.5, f64::NAN, f64::INFINITY] {
        assert!(
            matches!(e.guarded(eps), Err(Error::GuardEpsOutOfRange { .. })),
            "eps={eps}"
        );
        assert!(EValue::guarded_product([e], eps).is_err());
    }
}

#[test]
fn guard_leaves_existing_behaviour_alone() {
    // The cap is opt-in: product and mean are unchanged.
    let es = [EValue::new(2.0).unwrap(), EValue::new(0.0).unwrap()];
    assert_eq!(EValue::product(es), EValue::new(0.0).unwrap());
    assert!(close(EValue::mean(es).unwrap().value(), 1.0));
}
