#!/usr/bin/env python3
"""
How feasible is the paper's own figure panel, as a function of the date the S1
sequence was in hand?

    python3 -I montecarlo.py          writes feasibility.json (about 40 seconds)
    python3 -I montecarlo.py --check  recomputes, compares with the file on disk,
                                      writes nothing, exits 1 on any difference

Requires numpy, pinned in requirements.txt. The generator is numpy's default
(PCG64) with a fixed seed, so a rerun reproduces every published number; only
the `generated` timestamp differs.

The page renders the curve from that file. Nothing here is hand-tuned to a
result: the stage ranges come from the evidence pack, one line each, and every
number the page shows is recomputed by this script.

WHAT IS MODELLED
----------------
Four stages run in series from the sequence being in hand to a stained section
photographed and written up:

    1  make the S1 antigen            (the in-house route)
    2  immunise, then fuse
    3  fuse, then screen a supernatant
    4  stain, photograph and write up

THE SHAPE INSIDE EACH RANGE
---------------------------
An earlier version used a uniform on every range, on the ground that a uniform
assumes least. It was dropped for two reasons. First: a
uniform gives a stage's record-fastest day the same weight as its typical day,
which is not neutral but generous to a fast run, and it compounds -- over four
stages, "everything at its published floor at once" comes out far commoner than
any laboratory would recognise. Second, and decisive: a task duration is not
symmetric. It has a hard floor and a long right tail, because work can always
run late and cannot run earlier than its fastest possible.

So each stage is now a SHIFTED distribution: the published fastest value is a
hard floor, and the spread sits above it.

  weibull    (default) duration = lo + lambda * W, W ~ Weibull(k=2). Density is
             zero at the floor, rises to a mode and falls away with a right
             tail. lambda is fitted so the published slow end is the 90th
             percentile, not the maximum: a published range describes ordinary
             practice, so a stage CAN run past it.
  lognormal  duration = lo + exp(mu + sigma*Z), sigma = 0.45, mu fitted the same
             way. A longer tail than the Weibull.
  peaked     a symmetric Beta(3,3) across the range, the PERT shape, bounded at
             both ends. Kept as the bounded comparison.
  uniform    every value in the range equally likely, nothing beyond it. Kept
             only as the generous-to-fast-runs comparison. It is NOT the page
             default and the page says why.

With w = hi - lo and q uniform on (0,1), G(q) being days above the floor:

  weibull    G(q) = w * (-ln(1-q) / ln 10) ** (1/k)
  lognormal  G(q) = w * exp(sigma * (z(q) - z(0.9))),  z the normal quantile
  peaked     G(q) = w * B(q),  B the Beta(3,3) quantile
  uniform    G(q) = w * q

The first two give G(0.9) = w, which is the 90th-percentile rule above.

Two consequences worth stating rather than discovering. The unbounded families
let a stage overrun its published slow end, which pushes the EARLY dates down a
little; and their floors are rare, which pushes the LATE dates down a lot. The
first runs against the page's finding and the second runs with it.

None of the four is sourced, so all four are published, the reader can switch
between them, and the lead number pools every one of them with equal weight.

CORRELATION, WHICH IS THE POINT
-------------------------------
The stages are not independent. A laboratory that compresses one stage because
it is in a hurry is more able to compress the others: the same urgency, the same
staffing, the same willingness to run at night. Drawing the stages independently
therefore understates both tails -- it makes a very fast run look rarer than it
is, and a comfortable fit look safer than it is.

So each run draws one latent urgency factor u ~ N(0,1), then for each stage

    z_i = sqrt(rho) * u  +  sqrt(1 - rho) * e_i ,   e_i ~ N(0,1)
    q_i = Phi(z_i)                                  (a uniform on 0..1)
    d_i = lo_i + G(q_i)                             (G as defined above)

and the chain is the sum of the d_i. This is a one-factor Gaussian copula: rho
is the correlation between any two z_i, not between the durations themselves.

rho is also the shared fraction of the variance of z: 0 is independence, 1 is one dial
that sets every stage at the same point in its range. The page lets a reader
move it, because we cannot source a value for it. Note which way it cuts:
raising rho makes a near-record run MORE likely and a comfortable fit LESS
certain, so it does not favour either reading of this paper.

WHAT IS NOT MODELLED, AND WHY
-----------------------------
  * The Sino Biological route. The methods attribute the S1 protein to that
    supplier, in a parenthesis and without saying it was bought, and the
    supplier says it sold from 22 January. That chain does not start on the
    date the sequence was in hand, so it is a fixed point rather than a curve,
    and the script reports it separately. The DATE the protein reached the
    laboratory is a control on the page, not a constant: a shipment before the
    catalogue listing is evidenced neither way, so the page reads this CDF at
    whatever date the reader sets.
  * The animal experiment (E24). The sections come from infected mice, so an
    infection, a 3-to-5-day course and a necropsy must also fit in the window.
    That clock needs the virus isolate rather than the sequence, so it runs in
    parallel and is reported beside the curve, not inside it.

READING THE OUTPUT
------------------
For a start date s and a deadline t the reported figure is P(total <= t - s in
whole days). It is conditional on the duration assumptions above. It is NOT a
probability for the date on which anyone held a sequence.

Sampling error: with N = 400,000 the standard error of any CDF value is at most
0.08 percentage points. The spread between the assumptions is far larger, and is
what the page's controls are for.

The configurations are drawn one after another from a single random stream, so
adding, removing or reordering SHAPES, PARAMS, RHOS or STAGES changes the draws
of everything after it, within sampling error. feasibility.json is described
field by field in DATA.md.
"""

import json
import math
import datetime as dt
import pathlib
import sys

import numpy as np

OUT = pathlib.Path(__file__).resolve().parent / "feasibility.json"

SEED = 20261219            # fixed: every published figure comes from this seed
N = 400_000                # draws per configuration

# ---------------------------------------------------------------- the priors
# lo, hi in days; `src` is an id in evidence.json; `note` is shown on the page.
STAGES = [
    {
        "key": "antigen",
        "label": "make the S1 antigen, in house",
        "lo": 7, "hi": 12, "src": None,
        "note": "Our own estimate for a routine expression and purification, not a figure "
                "anyone published. It is the one range here with no source behind it.",
    },
    {
        "key": "fuse",
        "label": "immunise, then fuse",
        "lo": 7, "hi": 14, "src": "E19,E22",
        "note": "Seven days is Yu 2005's single-shot intrasplenic route, fusing on day 7. "
                "Fourteen is the far end of RIMMS, which fuses 8 to 14 days after the "
                "first dose.",
    },
    {
        "key": "screen",
        "label": "fuse, then screen a supernatant",
        "lo": 8, "hi": 14, "src": "E26",
        "note": "A Harvard Medical School protocol puts hybridomas at 10 to 14 days after "
                "fusion; StemCell's manual has wells inspected about 8 to 11 days after "
                "fusion. Eight is the lowest figure either source gives.",
    },
    {
        "key": "tail",
        "label": "stain, photograph and write up",
        "lo": 1, "hi": 5, "src": "E20",
        "note": "Version 1 of the preprint used the unpurified supernatant of the clone, so "
                "nothing was expanded, purified or grown as ascites. This range is ours.",
    },
]

SHAPES = ["weibull", "lognormal", "peaked", "uniform"]
SHAPE_DEFAULT = "weibull"
HI_QUANTILE = 0.90         # the published slow end is this quantile, not the maximum

# The shape parameter of each unbounded family, swept so the page can offer it as a
# slider, because it matters more than anything else here. Against the 7 February
# deadline, moving the Weibull shape from 1.2 to 4 (at rho 0.5) moves the 11 January
# start from 15.8% of runs to 0.01%, where the whole sweep of the shared factor (at
# k = 2) moves it by about 7 points, from 0.1% to 7.3%. So this is the largest
# unsourced lever on the page, and it is in the reader's hand rather than fixed quietly.
#   weibull    k, the shape: 1 is an exponential with no interior mode, 4 is nearly
#              symmetric and tight around the middle of the range.
#   lognormal  sigma, the spread in log space: 0.2 is almost symmetric, 0.8 is a long
#              right tail with a mass of near-floor runs under it.
PARAMS = {
    "weibull": [1.2, 1.5, 2.0, 2.5, 3.0, 4.0],
    "lognormal": [0.20, 0.30, 0.45, 0.60, 0.80],
    "peaked": [0.0],       # no free parameter: Beta(3,3) is fixed
    "uniform": [0.0],      # no free parameter
}
PARAM_DEFAULT = {"weibull": 2.0, "lognormal": 0.45, "peaked": 0.0, "uniform": 0.0}
PARAM_LABEL = {"weibull": "shape k", "lognormal": "sigma", "peaked": "", "uniform": ""}

# The shared factor, every tenth from independence to a single dial. A slider, not
# three sampled points, because no value for it can be sourced.
RHOS = [round(0.1 * i, 1) for i in range(11)]
RHO_DEFAULT = 0.5

# The chain total is reported as a CDF on whole days, and the page reads every number
# it prints off that: a curve point is the CDF at the days between a start date and
# the deadline. One representation, so a date, a deadline and a start cannot drift
# apart in separate tables.
CDF_MAX = 140

DEADLINES = [
    {"key": "feb2", "date": "2020-02-02",
     "label": "2 February 2020, when Nature received the manuscript \u2014 the lead here",
     "src": "E03"},
    {"key": "feb7", "date": "2020-02-07",
     "label": "7 February 2020, the DOI stamp \u2014 no assumption about contents", "src": "E02,E23"},
    {"key": "feb11", "date": "2020-02-11",
     "label": "11 February 2020, when it appeared \u2014 the fallback", "src": "E01"},
]

MARKS = [
    {"date": "2019-12-27", "label": "27 Dec, the genome reaches a co-author institute", "src": "E10"},
    {"date": "2019-12-28", "label": "28 Dec, CAMS has analysed it and a genome is lodged", "src": "E11,E21"},
    {"date": "2020-01-05", "label": "5 Jan, the official account's first genome", "src": "E17"},
    {"date": "2020-01-11", "label": "11 Jan, the sequence is public", "src": "E13"},
]

GRID_FROM, GRID_TO = dt.date(2019, 12, 1), dt.date(2020, 2, 7)

# the paper's own account, which does not start from the sequence date
BOUGHT = {
    "on_sale": "2020-01-22",
    "src": "E04,E07",
    "note": 'The methods attribute the S1 protein to Sino Biological, in a parenthesis and without saying it was bought, and the supplier told the Chinese regulator it sold from 22 January 2020. That start date does not move with the date the sequence was in hand, so it is a point on the chart rather than part of the curve, and the page carries it as a control: the filings date a first sale, not a first shipment.',
}


def _phi(z: np.ndarray) -> np.ndarray:
    """Standard normal CDF, elementwise. scipy is not assumed; the rational approximation
    below (Abramowitz & Stegun 1964, 7.1.26, for erf) has |error| < 1.5e-7, which is ample for
    a probability the page prints to the nearest per cent."""
    s = np.sign(z)
    x = np.abs(z) / math.sqrt(2.0)
    t = 1.0 / (1.0 + 0.3275911 * x)
    y = 1.0 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t
                - 0.284496736) * t + 0.254829592) * t * np.exp(-x * x)
    return 0.5 * (1.0 + s * y)


# Beta(3,3) has a closed-form CDF, F(x) = 10x^3 - 15x^4 + 6x^5, so its inverse is
# a lookup on a fine grid rather than anything that needs scipy. The normal quantile
# is inverted the same way, off _phi.
_BG = np.linspace(0.0, 1.0, 20001)
_BF = 10 * _BG ** 3 - 15 * _BG ** 4 + 6 * _BG ** 5
_ZG = np.linspace(-6.0, 6.0, 40001)


def _norm_q(q: np.ndarray) -> np.ndarray:
    """Standard normal quantile, by interpolating the inverse of _phi on a grid
    from -6 to 6. Values outside the grid are clamped to its ends."""
    return np.interp(q, _phi(_ZG), _ZG)


_HI_Z = float(_norm_q(np.array([HI_QUANTILE]))[0])


def _shape(q: np.ndarray, shape: str, param: float, width: float) -> np.ndarray:
    """Days above the stage's floor, given a uniform 0..1 from the copula.

    `width` is the published slow end minus the floor, and each family is scaled
    so that end sits at HI_QUANTILE. Returns days, not a fraction of the range,
    because two of these families run past that end. `param` is the family's own
    shape parameter: k for the Weibull, sigma for the lognormal, unused by the
    two bounded families. The scaling is recomputed from it, so changing the
    parameter changes the shape of the spread and never where the range sits."""
    if shape == "uniform":
        return q * width
    if shape == "peaked":
        return np.interp(q, _BF, _BG) * width
    if shape == "weibull":
        s = (-math.log(1.0 - HI_QUANTILE)) ** (1.0 / param)
        return (width / s) * (-np.log1p(-np.clip(q, 0.0, 1 - 1e-12))) ** (1.0 / param)
    if shape == "lognormal":
        s = math.exp(param * _HI_Z)
        return (width / s) * np.exp(param * _norm_q(q))
    raise ValueError(shape)


def draw(rho: float, shape: str, param: float, rng: np.random.Generator,
         stages=None) -> np.ndarray:
    """Total chain length, N draws, with one shared factor across the stages.

    The shared factor is drawn across the stages and is not a transformation of
    the marginals: the shape parameter sets each stage's own spread, and rho sets
    how much of that spread is shared. They are separate steps, in that order,
    and neither normalises the other.

    rho     shared fraction of the latent variance, 0 to 1
    shape   one of SHAPES
    param   that family's shape parameter, see _shape
    rng     numpy Generator; its state advances, so call order matters
    stages  stages to sum, default all of STAGES
    returns an array of N chain lengths in days, not rounded"""
    u = rng.standard_normal(N)
    total = np.zeros(N)
    for st in (stages if stages is not None else STAGES):
        e = rng.standard_normal(N)
        z = math.sqrt(rho) * u + math.sqrt(1.0 - rho) * e
        total += st["lo"] + _shape(_phi(z), shape, param, st["hi"] - st["lo"])
    return total


def configs():
    """Every (shape, parameter, rho) the page can select, as key and values."""
    for sh in SHAPES:
        for p in PARAMS[sh]:
            for r in RHOS:
                yield f"{sh}|{p:g}|{r:g}", sh, p, r




def main(check: bool = False) -> int:
    """Run every configuration, then write feasibility.json, or with check=True
    compare against the file on disk and write nothing. Returns an exit code."""
    dates = []
    d = GRID_FROM
    while d <= GRID_TO:
        dates.append(d)
        d += dt.timedelta(days=1)

    grid = np.arange(CDF_MAX + 1)

    def as_cdf(tot: np.ndarray):
        """P(total <= n) for n = 0..CDF_MAX whole days; `tot` must be sorted."""
        return [round(float(np.searchsorted(tot, n, side="right")) / N, 4) for n in grid]

    # Two chains, each as a CDF on whole days. The second is the paper's own account:
    # the antigen supplied rather than made, so stages 2 to 4 only, counted from the day
    # the supplier says it went on sale.
    rng = np.random.default_rng(SEED)
    rng2 = np.random.default_rng(SEED + 1)
    cdf, bought_cdf, quant = {}, {}, {}
    for key, sh, p, r in configs():
        tot = np.sort(draw(r, sh, p, rng))
        cdf[key] = as_cdf(tot)
        quant[key] = {q: round(float(np.quantile(tot, q)), 1)
                      for q in (0.05, 0.25, 0.5, 0.75, 0.95)}
        bought_cdf[key] = as_cdf(np.sort(draw(r, sh, p, rng2, STAGES[1:])))

    default_key = f"{SHAPE_DEFAULT}|{PARAM_DEFAULT[SHAPE_DEFAULT]:g}|{RHO_DEFAULT:g}"

    # How hard would the laboratory have to have pushed? For each dated start, the
    # total the chain must come in at, and where that sits in the distribution.
    demand = {}
    for m in MARKS:
        md = dt.date.fromisoformat(m["date"])
        demand[m["date"]] = {
            dl["key"]: {
                "days": (dt.date.fromisoformat(dl["date"]) - md).days,
                "vs_median": round((dt.date.fromisoformat(dl["date"]) - md).days
                                   - quant[default_key][0.5], 1),
            } for dl in DEADLINES
        }

    out = {
        "generated": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "draws": N,
        "seed": SEED,
        "stages": STAGES,
        "rhos": [f"{r:g}" for r in RHOS],
        "rho_default": f"{RHO_DEFAULT:g}",
        "shapes": SHAPES,
        "shape_default": SHAPE_DEFAULT,
        "params": {sh: [f"{p:g}" for p in ps] for sh, ps in PARAMS.items()},
        "param_default": {sh: f"{p:g}" for sh, p in PARAM_DEFAULT.items()},
        "param_label": PARAM_LABEL,
        "robust_key": "robust",
        "cdf_max": CDF_MAX,
        "robust_note": "The Weibull and the lognormal, at EVERY one of their shape parameters, "
                       "pooled with equal weight at the shared factor the control is set to. "
                       "Averaging over the two default parameters alone is not this device and is "
                       "reported separately as a check: the shape parameter is the largest unsourced "
                       "choice in the model, so an average that holds it at one value is an average "
                       "over families and not over assumptions. The device is "
                       "robust Bayes: rather than lead with one set of assumptions, average over "
                       "the ones a reasonable person might hold; a similar approach can be found "
                       "in Michael Weissman's Bayesian comparison of the Covid origins hypotheses. "
                       "The bounded families, the peaked one and the uniform, are left out of the "
                       "pool because each forbids a stage running longer than any published value, "
                       "which real work does. They stay selectable as comparisons. They are also "
                       "the generous ones, so leaving them out lowers every figure rather than "
                       "raising it.",
        "shape_notes": {
            "weibull": "The page's default. Each stage's published fastest value is a hard floor, "
                       "and the spread above it is a Weibull, scaled so the published slow end is "
                       "the 90th percentile rather than the maximum. Right-skewed with a hard "
                       "floor, which is what a task duration looks like: work can run late, and "
                       "cannot run faster than its fastest possible. The shape k is a control: "
                       "below 2 the density piles up near the floor, above 2 it tightens towards "
                       "the middle of the range.",
            "lognormal": "The same hard floor, with a lognormal above it, scaled the same way. "
                         "Sigma is a control: 0.2 is nearly symmetric, 0.8 is a long right tail "
                         "with a great deal of mass close to the floor.",
            "peaked": "A symmetric Beta(3,3) across each range, the PERT shape with the mode at the "
                      "midpoint and zero density at both ends. Bounded, so no stage runs past its "
                      "published slow end. Kept as the bounded comparison.",
            "uniform": "Every value in a stage's range is equally likely and nothing lies beyond it. "
                       "Kept only for comparison, because it is generous to a fast run: it treats a "
                       "stage finishing at its published floor as no rarer than a typical one.",
        },
        "deadlines": DEADLINES,
        "marks": MARKS,
        "dates": [d.isoformat() for d in dates],
        "cdf": cdf,
        "bought": {**BOUGHT, "cdf": bought_cdf},
        "chain_days": {
            "min": sum(s["lo"] for s in STAGES),
            "published_sum": sum(s["hi"] for s in STAGES),
            "default_key": default_key,
            "quantiles": quant,
        },
        "demand": demand,
    }
    if check:
        fresh = json.loads(json.dumps(out))
        saved = json.loads(OUT.read_text(encoding="utf-8"))
        differ = sorted(k for k in fresh.keys() | saved.keys()
                        if k != "generated" and fresh.get(k) != saved.get(k))
        print("feasibility.json differs in: " + ", ".join(differ) if differ
              else f"feasibility.json reproduced exactly, {len(cdf)} configurations")
        return 1 if differ else 0

    with OUT.open("w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)

    # Everything below prints a summary to the terminal. The page does not read it.
    def p_at(store, key, start: str, end: str) -> float:
        """The page's lookup: the CDF at the whole days between two ISO dates."""
        n = (dt.date.fromisoformat(end) - dt.date.fromisoformat(start)).days
        return store[key][min(max(n, 0), CDF_MAX)] if n >= 0 else 0.0

    def pooled(store, start, end, param_w=None, param_l=None, rho=None):
        """Mean of ONE Weibull and ONE lognormal, by default at their default
        parameters. This is the check described in robust_note, not the page's lead
        figure, which averages all eleven parameter settings (poolAt in index.html)."""
        r = RHO_DEFAULT if rho is None else rho
        kw = PARAM_DEFAULT["weibull"] if param_w is None else param_w
        sg = PARAM_DEFAULT["lognormal"] if param_l is None else param_l
        return 0.5 * (p_at(store, f"weibull|{kw:g}|{r:g}", start, end)
                      + p_at(store, f"lognormal|{sg:g}|{r:g}", start, end))

    print(f"wrote feasibility.json  {len(cdf)} configurations, {N:,} draws each, "
          f"chain floor {out['chain_days']['min']} d, published slow ends sum to "
          f"{out['chain_days']['published_sum']} d")
    feb7 = "2020-02-07"
    print("  pooled at the defaults (k 2, sigma 0.45, rho 0.5), P(by 7 Feb):")
    for m in MARKS:
        print(f"    {m['date']}  {pooled(cdf, m['date'], feb7):.1%}")
    print(f"    bought 22 Jan {pooled(bought_cdf, BOUGHT['on_sale'], feb7):.2%}")
    print("  pooled averaged over the whole shared-factor sweep, P(by 7 Feb):")
    for m in MARKS:
        v = sum(pooled(cdf, m["date"], feb7, rho=r) for r in RHOS) / len(RHOS)
        print(f"    {m['date']}  {v:.1%}")
    print("  the shape parameter, at rho 0.5, P(by 7 Feb) from 5 Jan and 11 Jan:")
    for p in PARAMS["weibull"]:
        print(f"    weibull k={p:g}   "
              f"{p_at(cdf, f'weibull|{p:g}|0.5', '2020-01-05', feb7):.1%}  "
              f"{p_at(cdf, f'weibull|{p:g}|0.5', '2020-01-11', feb7):.1%}")
    for p in PARAMS["lognormal"]:
        print(f"    lognormal s={p:g} "
              f"{p_at(cdf, f'lognormal|{p:g}|0.5', '2020-01-05', feb7):.1%}  "
              f"{p_at(cdf, f'lognormal|{p:g}|0.5', '2020-01-11', feb7):.1%}")
    print("  the shared factor, at the default parameters, P(by 7 Feb) from 11 Jan:")
    for r in (RHOS[0], RHOS[5], RHOS[-1]):
        print(f"    rho={r:g}  {pooled(cdf, '2020-01-11', feb7, rho=r):.1%}")
    return 0


if __name__ == "__main__":
    sys.exit(main(check="--check" in sys.argv[1:]))
