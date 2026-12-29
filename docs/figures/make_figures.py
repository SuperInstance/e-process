"""Rebuild every README figure from the crate's own output.

    python3 docs/figures/make_figures.py

Runs `cargo run --release --example proving_ground -- json` (a few seconds)
and draws the SVGs next to this file. Standard library only; svgkit.py is the
drawing helper.
"""

import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from svgkit import INK, INK2, SERIES, Svg  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
out = subprocess.run(
    ["cargo", "run", "--quiet", "--release", "--example", "proving_ground", "--", "json"],
    cwd=ROOT, check=True, capture_output=True, text=True).stdout
D = json.loads(out)
BLUE, ORANGE, AQUA = SERIES[0], SERIES[1], SERIES[2]
LOG20 = math.log10(20)


def save(svg, name):
    svg.save(os.path.join(HERE, name))
    print("wrote", name)


def swatch(s, x, y, color, head, sub=None):
    s.rect(x, y - 6, 22, 4, fill=color, rx=2)
    s.text(x + 28, y, head, size=12, fill=INK)
    if sub:
        s.text(x + 28, y + 16, sub, size=12, fill=INK2)


# ------------------------------------------------------- 1. wealth paths
s = Svg(780, 400, "Wealth paths of the two-sided aGRAPA e-process",
        "Sixteen runs of MeanTest(0.5, TwoSided) with alpha 0.05. Eight on fair-coin data wander "
        "below the 1/alpha = 20 line (one crosses it: a false alarm, which Ville's inequality allows "
        "at rate at most 5%); eight on data with mean 0.6 climb and cross.")
s.text(24, 28, "Betting against the null: the e-value of MeanTest (H0: mean = 0.5), 16 runs", size=14, weight=600)
s.text(24, 47, "Reject the first time the e-value reaches 1/α = 20. One unit up = evidence ten times stronger.",
       size=12, fill=INK2)
x0, y0, x1, y1 = 74, 70, 600, 330
m = s.frame(x0, y0, x1, y1, (0, 600), (-1, 10), [0, 100, 200, 300, 400, 500, 600],
            [0, 2, 4, 6, 8, 10], xlabel="observations", ylabel="log10 e-value")
_, ty = m(0, LOG20)
s.line(x0, ty, x1, ty, stroke=INK2, dash="5 4", sw=1.5)
s.text(x1 + 8, ty + 4, "1/α = 20", size=12, fill=INK)
first_null = []
for paths, col in [(D["paths_null"], BLUE), (D["paths_alt"], ORANGE)]:
    for p in paths:
        pts = [m(2 * i, v) for i, v in enumerate(p)]
        s.poly(pts, stroke=col, sw=1.6, extra='stroke-opacity="0.85"')
        for i, v in enumerate(p):
            if v >= LOG20:
                cx, cy = m(2 * i, v)
                s.circle(cx, cy, r=4.5, fill=col)
                if col == BLUE:
                    first_null.append((cx, cy))
                break
for cx, cy in first_null:
    ly = m(0, 3.9)[1]
    s.rect(cx + 18, ly - 13, 214, 19, fill="#ffffff", stroke="#e4e7eb", rx=4)
    s.text(cx + 26, ly + 1, "one null run crosses: a false alarm", size=11, fill=INK)
swatch(s, x1 + 8, m(0, 8)[1], ORANGE, "true mean 0.6:", "climbs, crosses")
swatch(s, x1 + 8, m(0, -0.2)[1] + 22, BLUE, "fair coin (the null):", "stays low")
s.text(24, 390, "Dots mark first crossings. Measured over 10,000 runs, the null crosses in 3.03% of runs (table below).",
       size=11, fill=INK2)
save(s, "wealth.svg")

# ------------------------------------------------------- 2. peeking
n, z, e = D["peek_n"], D["peek_z"], D["peek_e"]
s = Svg(780, 400, "Peeking after every observation: naive z-test against the e-process",
        f"Fraction of {D['peek_reps']} fair-coin runs in which each procedure has rejected the true null "
        "by n looks, n from 1 to 10,000 on a log axis. The naive 5% z-test keeps climbing; the "
        "e-process stays under 0.05.")
s.text(24, 28, "Look after every observation: who has cried wolf by n looks? (true null, α = 0.05)", size=14, weight=600)
s.text(24, 47, f"Same {D['peek_reps']} fair-coin streams for both procedures; stop at the first rejection.",
       size=12, fill=INK2)
x0, y0, x1, y1 = 74, 70, 590, 310
lx = lambda v: math.log10(v)  # noqa: E731
m0 = s.frame(x0, y0, x1, y1, (0, 4), (0, 0.7), [0, 1, 2, 3, 4], [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
             xlabel="looks so far (n, log scale)", ylabel="P(rejected by n)",
             xfmt=lambda v: f"{10 ** v:,.0f}", yfmt=lambda v: f"{v:.1f}")


def m(nv, y):
    return m0(lx(nv), y)


_, ay = m(1, 0.05)
s.line(x0, ay, x1, ay, stroke=INK2, dash="5 4", sw=1.5)
s.text(x1 + 8, ay + 14, "α = 0.05", size=12, fill=INK2)
s.poly([m(a, b) for a, b in zip(n, z)], stroke=ORANGE, sw=2)
s.poly([m(a, b) for a, b in zip(n, e)], stroke=BLUE, sw=2)
ex, ey = m(n[-1], z[-1])
s.circle(ex, ey, r=4.5, fill=ORANGE)
s.text(ex + 10, ey + 4, f"naive z-test: {z[-1]:.2f}", size=12, fill=INK)
ex, ey = m(n[-1], e[-1])
s.circle(ex, ey, r=4.5, fill=BLUE)
s.text(ex + 10, ey - 8, f"e-process: {e[-1]:.3f}", size=12, fill=INK)
s.text(24, 372, "The z-test is valid only if you look once, at a sample size fixed in advance. Peeked at, it eventually",
       size=11, fill=INK2)
s.text(24, 388, "rejects every true null (law of the iterated logarithm); the e-process is valid at every n at once.",
       size=11, fill=INK2)
save(s, "peeking.svg")

# ------------------------------------------------------- 3. CS funnel
cs = D["cs"]
s = Svg(800, 410, "Confidence sequence against the fixed-n Wald interval",
        "One run of Bernoulli(0.3) data, seed 301. The 95% confidence sequence (blue band) is wider "
        "than the Wald interval (orange lines) at every n, but it is valid at all n simultaneously.")
s.text(24, 28, "A confidence sequence: an interval you may read at every n (Bernoulli(0.3), one run)", size=14, weight=600)
s.text(24, 47, "Blue: ConfidenceSequence (95%, valid at all n at once). Orange: Wald 95% CI (valid at one fixed n).",
       size=12, fill=INK2)
x0, y0, x1, y1 = 74, 70, 620, 320
m0 = s.frame(x0, y0, x1, y1, (math.log10(5), 4), (0, 1), [1, 2, 3, 4], [0, 0.2, 0.4, 0.6, 0.8, 1.0],
             xlabel="observations n (log scale)", ylabel="mean",
             xfmt=lambda v: f"{10 ** v:,.0f}", yfmt=lambda v: f"{v:.1f}")


def m(nv, y):
    return m0(math.log10(nv), y)


band = [m(r[0], r[2]) for r in cs] + [m(r[0], r[1]) for r in reversed(cs)]
s.poly(band, stroke="none", fill="#cfe2f8", closed=True)
s.poly([m(r[0], r[1]) for r in cs], stroke=BLUE, sw=2)
s.poly([m(r[0], r[2]) for r in cs], stroke=BLUE, sw=2)
s.poly([m(r[0], r[3]) for r in cs], stroke=ORANGE, sw=2)
s.poly([m(r[0], r[4]) for r in cs], stroke=ORANGE, sw=2)
_, ty = m(5, 0.3)
s.line(x0, ty, x1, ty, stroke=INK2, dash="5 4", sw=1.5)
s.text(x1 + 8, ty + 4, "true mean 0.3", size=12, fill=INK2)
last = cs[-1]
s.text(x1 + 8, m(10000, last[2])[1] - 22, f"n = 10,000: CS [{last[1]:.3f}, {last[2]:.3f}]", size=11, fill=INK)
s.text(24, 382, "The price of reading the interval at every n is width: 1.5 to 2.5 times the Wald width here (table 3).",
       size=11, fill=INK2)
s.text(24, 398, "Reading the Wald interval after every observation is the peeking of the previous figure: its 95% does not hold.",
       size=11, fill=INK2)
save(s, "cs.svg")

# ------------------------------------------------------- 4. bet cap
nv, gv = D["cap_naive"], D["cap_guarded"]
s = Svg(780, 400, "The bet cap on the recorded failure",
        "log10 E of the naive product and of the guarded product (eps = 0.01) over the fixture: 50 "
        "factors of 10^2.26, one factor of exactly 0, then 20 more ordinary factors as an illustration. "
        "The naive product is 0 from the zero on and never recovers; the guarded one loses 2.00 dex.")
s.text(24, 28, "One factor of exactly 0: the naive product is blind forever, the capped one loses 2 dex", size=14, weight=600)
s.text(24, 47, "Fixture of §3.3 (50 factors of 10^2.26, then one 0), plus 20 more such factors to show what follows.",
       size=12, fill=INK2)
x0, y0, x1, y1 = 74, 70, 600, 300
m = s.frame(x0, y0, x1, y1, (0, 71), (-20, 170), [0, 10, 20, 30, 40, 50, 60, 70], [0, 40, 80, 120, 160],
            xlabel="factors multiplied in", ylabel="log10 E")
bx, _ = m(51, 0)
s.rect(bx, y0, x1 - bx, y1 - y0, fill="#f6f7f9", rx=0)
s.text(bx + 6, y0 + 14, "after the fixture", size=11, fill=INK2)
s.line(bx, y0, bx, y1, stroke=INK2, dash="3 3")
s.poly([m(i, v) for i, v in enumerate(nv) if v is not None], stroke=ORANGE, sw=4)
s.poly([m(i, v) for i, v in enumerate(gv)], stroke=BLUE, sw=2)
lx_, ly_ = m(50, nv[50])
zx, zy = m(51, -20)
s.line(lx_, ly_, zx, zy, stroke=ORANGE, sw=2, dash="4 3")
s.line(zx, zy, m(71, -20)[0], zy, stroke=ORANGE, sw=4)
s.text(m(53, -20)[0], zy - 10, "naive: E = 0, forever", size=12, fill=INK)
gx, gy = m(51, gv[51])
s.circle(gx, gy, r=4.5, fill=BLUE)
s.text(gx - 14, gy + 26, f"guarded: drops {gv[50] - gv[51]:.2f} dex at the zero", size=12, fill=INK, anchor="end")
ex, ey = m(71, gv[-1])
s.text(ex + 8, ey + 4, f"guarded: {gv[-1]:.1f}", size=12, fill=INK)
s.text(24, 362, "Guard: each factor e becomes (1 − ε)·e + ε ≥ ε (EValue::guarded, ε = 0.01), so one sample can cost at",
       size=11, fill=INK2)
s.text(24, 378, "most −log10 ε = 2 dex. Opt-in; the stake tax (1 − ε) on every ordinary factor is the price.",
       size=11, fill=INK2)
save(s, "betcap.svg")
