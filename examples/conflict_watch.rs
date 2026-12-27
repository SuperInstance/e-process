//! Conflict watch: monitor a CRDT merge-conflict stream with an
//! anytime-valid e-process instead of a peeked significance test.
//!
//! Why: in the Thor revisit of the CRDT intra-chip package
//! (SuperInstance-papers, 2026-12-27), a windowed z-test peeked after
//! every merge conflict false-alarmed on 98–100% of *honest* streams
//! (nominal alpha = 0.05), while the e-process in this crate held its
//! false-alarm rate at 0–6.7% over 60 trials and still detected an
//! equivocating peer 100% of the time (median delay ~1,550 conflict
//! events after onset at conflict rate 0.05 -> 0.30).
//!
//! This example runs one honest stream and one stream where a peer
//! starts equivocating at t=2500, and prints when each detector first
//! alarms. The z-test "detects" the bad peer instantly — because it
//! already alarmed on the honest stream long before. Only the
//! e-process alarm means anything.
//!
//! Run: cargo run --example conflict_watch --release

use e_process::{Alternative, EProcess, MeanTest, Monitor, Verdict};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn bernoulli(&mut self, p: f64) -> f64 {
        if (((self.next() >> 11) as f64) / (1u64 << 53) as f64) < p { 1.0 } else { 0.0 }
    }
}

const T: usize = 5000;
const T_STAR: usize = 2500;
const P0: f64 = 0.05;
const P_BAD: f64 = 0.30;

fn stream(seed: u64, inject: bool) -> Vec<f64> {
    let mut rng = Rng(seed);
    (0..T).map(|t| {
        let p = if inject && t >= T_STAR { P_BAD } else { P0 };
        rng.bernoulli(p)
    }).collect()
}

fn eprocess_alarm(xs: &[f64]) -> Option<usize> {
    let mut test = MeanTest::new(P0, Alternative::Greater).unwrap();
    let mut monitor = Monitor::new(0.05).unwrap();
    for &x in xs {
        test.observe(x).unwrap();
        if let Verdict::Reject { at } = monitor.observe(test.e_value()) {
            return Some(at as usize);
        }
    }
    None
}

fn peeked_z_alarm(xs: &[f64]) -> Option<usize> {
    let w = 200;
    let mut sum = 0.0;
    for (t, &x) in xs.iter().enumerate() {
        sum += x;
        if t >= w {
            sum -= xs[t - w];
            let phat = sum / w as f64;
            let z = (phat - P0) / (P0 * (1.0 - P0) / w as f64).sqrt();
            if z >= 1.645 { return Some(t); }
        }
    }
    None
}

fn main() {
    let honest = stream(0xD_11, false);
    let attacked = stream(0xD_11, true);
    println!("honest stream : e-process alarm {:?}, peeked-z alarm {:?}",
             eprocess_alarm(&honest), peeked_z_alarm(&honest));
    println!("attacked      : e-process alarm {:?} (delay {:?} after onset at {T_STAR}), \
              peeked-z alarm {:?}",
             eprocess_alarm(&attacked),
             eprocess_alarm(&attacked).map(|a| a as i64 - T_STAR as i64),
             peeked_z_alarm(&attacked));
}
