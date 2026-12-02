# SPDX-License-Identifier: Apache-2.0
"""Simulation v3 (new in 0.2.10): does the risk-scale correction of protocol
addendum 5, section A, restore interval coverage?

Simulation v2 found both selection estimators biased toward zero by about 10%
(theta_W / theta = 0.906, theta_B / theta = 0.917 at theta = 0.69), which cut the
coverage of their 95% intervals to 0.39 and 0.82. Addendum 5 fixed a correction
before any real data: simulate the sim2 threshold generator at true
theta = theta_hat, take the attenuation a = mean(theta_hat_sim) / theta_hat,
report theta_hat / a, and divide the profile interval by a, widening each half
by the replicate SD of theta_hat_sim / a in quadrature. This module tests that
correction. Pre-registration: findings/sim3-prereg-2026-12-02.md.

How the correction is computed here. The real-data procedure runs 200
calibration replicates per fit. A simulation that did that for every outer
replicate would need about 200 times the compute, so sim3 computes the
calibration once per setting on a grid of true theta values (GRID, CAL_REPS
replicates each) and reads a and the SD off that grid by linear interpolation
(the mean through the origin below the first grid point, flat beyond the last).
With the same generator this is the per-fit procedure with less Monte Carlo
noise in a; the pre-registration states the difference.

Scenarios (sim2's generator, sim2.run_replicate unchanged; only H0 can change):
- T69, T30: sim2's threshold scenarios (theta 0.69, 0.30), calibrated on the
  base grid (g = 0.8, H0 = 0.04).
- T69H: twice the baseline cumulative hazard (H0 = 0.08), calibrated on a grid
  with the same H0 (an analyst sets it from the site's mean predicted risk).
- T69G: hidden-risk spread g = 1.2 (rho = 0.575, theta still 0.69), calibrated
  on the base grid, which assumes g = 0.8: the correction with the wrong g.
- TD: sim2's TD (death also tied to the hidden risk), calibrated on the base
  grid, which has no such link: the correction with the wrong death model.

Research code only. Synthetic people only. Information only, not medical
advice, not a medical device. Made with AI agents (Claude) working in MV2's
name (MV2, Munim, Inc.).
"""

import argparse
import json
import math
import os
import random
import time
from contextlib import contextmanager

from kfretransport import CODE_VERSION
from kfretransport import sim2

GRID = (0.15, 0.30, 0.45, 0.60, 0.75)
CAL_G = 0.8
RELIABLE = (0.70, 1.05)
BASE_H0 = 0.04

CALIBRATIONS = {
    "base": {"h0": 0.04},
    "risk2x": {"h0": 0.08},
}

SCENARIOS = {
    "T69": {"mechanism": "threshold", "g": 0.8, "rho": 0.8625, "beta_x": 0.0, "g_death": 0.0,
            "theta": 0.69, "h0": 0.04, "calibration": "base"},
    "T30": {"mechanism": "threshold", "g": 0.8, "rho": 0.375, "beta_x": 0.0, "g_death": 0.0,
            "theta": 0.30, "h0": 0.04, "calibration": "base"},
    "T69H": {"mechanism": "threshold", "g": 0.8, "rho": 0.8625, "beta_x": 0.0, "g_death": 0.0,
             "theta": 0.69, "h0": 0.08, "calibration": "risk2x"},
    "T69G": {"mechanism": "threshold", "g": 1.2, "rho": 0.575, "beta_x": 0.0, "g_death": 0.0,
             "theta": 0.69, "h0": 0.04, "calibration": "base"},
    "TD": {"mechanism": "threshold", "g": 0.8, "rho": 0.8625, "beta_x": 0.0, "g_death": 0.5,
           "theta": 0.69, "h0": 0.04, "calibration": "base"},
}
PRIMARY = ("T69", "T30", "T69H")


def cal_scenario(theta, h0):
    """The calibration generator: sim2's threshold model with g = CAL_G."""
    if not (0.0 < theta < CAL_G):
        raise ValueError("calibration theta must be in (0, %s)" % CAL_G)
    return {"mechanism": "threshold", "g": CAL_G, "rho": theta / CAL_G, "beta_x": 0.0,
            "g_death": 0.0, "theta": theta, "h0": h0}


@contextmanager
def baseline(h0):
    """Run sim2's generator with baseline 5-year cumulative hazard h0 (sim2 reads
    its module-level H0 when it draws each person). Restored afterwards."""
    old = sim2.H0
    sim2.H0 = h0
    try:
        yield
    finally:
        sim2.H0 = old


def one_replicate(task):
    """task = (label, scenario, replicate index, seed, people per site, site shares).
    The random stream depends only on (seed, label, index), so the result does
    not depend on how many worker processes are used."""
    label, sc, rep, seed, n, shares = task
    rng = random.Random("%d:%s:%d" % (seed, label, rep))
    with baseline(sc.get("h0", BASE_H0)):
        r = sim2.run_replicate(rng, sc, n, shares)
    return {k: r[k] for k in ("usable_sites", "theta_w", "ci_w", "theta_b", "ci_b", "edge_w")}


def cal_label(name, theta):
    return "cal-%s-%.2f" % (name, theta)


def build_tasks(names, seed, n, shares, reps, reps_secondary, cal_reps):
    needed = []
    for name in names:
        c = SCENARIOS[name]["calibration"]
        if c not in needed:
            needed.append(c)
    tasks = []
    for c in needed:
        for th in GRID:
            sc = cal_scenario(th, CALIBRATIONS[c]["h0"])
            for i in range(cal_reps):
                tasks.append((cal_label(c, th), sc, i, seed, n, tuple(shares)))
    for name in names:
        k = reps if name in PRIMARY else reps_secondary
        for i in range(k):
            tasks.append((name, SCENARIOS[name], i, seed, n, tuple(shares)))
    return tasks, needed


def run_tasks(tasks, workers=1):
    if workers <= 1:
        return [one_replicate(t) for t in tasks]
    from concurrent.futures import ProcessPoolExecutor
    from kfretransport import sim3 as _mod   # pickled by module name, not __main__
    with ProcessPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(_mod.one_replicate, tasks, chunksize=2))


# ---------------------------------------------------------------- correction
def _mean_sd(xs):
    v = [x for x in xs if x is not None]
    if not v:
        return None, None
    m = sum(v) / len(v)
    if len(v) < 2:
        return m, None
    return m, math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))


def _frac(flags):
    return sum(1 for f in flags if f) / len(flags) if flags else None


def curve(rows_by_theta, key):
    """Calibration points [{theta, mean, sd, n}] for estimator key
    ('theta_w' or 'theta_b'), one per grid value, in grid order."""
    pts = []
    for th in sorted(rows_by_theta):
        m, s = _mean_sd([r[key] for r in rows_by_theta[th]])
        n = len([r for r in rows_by_theta[th] if r[key] is not None])
        pts.append({"theta": th, "mean": m, "sd": s, "n": n})
    return pts


def _interp(xs, ys, x):
    """Linear interpolation, flat outside [xs[0], xs[-1]]."""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for i in range(1, len(xs)):
        if x <= xs[i]:
            w = (x - xs[i - 1]) / (xs[i] - xs[i - 1])
            return ys[i - 1] + w * (ys[i] - ys[i - 1])
    return ys[-1]


def attenuation(points, theta_hat):
    """a(theta_hat) = m(theta_hat) / theta_hat, with m the calibration mean
    interpolated linearly (through the origin below the first grid point, so
    a = a(first point) there and for theta_hat <= 0; a = a(last point) beyond
    the last grid point)."""
    xs = [p["theta"] for p in points]
    ms = [p["mean"] for p in points]
    if theta_hat <= xs[0]:
        return ms[0] / xs[0]
    if theta_hat >= xs[-1]:
        return ms[-1] / xs[-1]
    return _interp(xs, ms, theta_hat) / theta_hat


def sd_at(points, theta_hat):
    xs = [p["theta"] for p in points]
    return _interp(xs, [p["sd"] for p in points], theta_hat)


def correct(theta_hat, ci, points):
    """Addendum 5, section A.2: theta_hat / a; the interval halves divided by a
    and widened by sd / a in quadrature ('ci'); 'ci_plain' is the interval
    divided by a without widening (reported, not graded)."""
    a = attenuation(points, theta_hat)
    if not a > 0.0:
        raise ValueError("attenuation must be > 0")
    s = sd_at(points, theta_hat)
    tc = theta_hat / a
    lo_h = (theta_hat - ci[0]) / a
    hi_h = (ci[1] - theta_hat) / a
    sa = s / a
    return {"a": a, "theta": tc,
            "ci": [tc - math.sqrt(lo_h * lo_h + sa * sa), tc + math.sqrt(hi_h * hi_h + sa * sa)],
            "ci_plain": [ci[0] / a, ci[1] / a],
            "reliable": RELIABLE[0] <= a <= RELIABLE[1]}


def usable_points(points):
    """Calibration points with both a mean and an SD (a tiny run can lack them)."""
    return [p for p in points if p["mean"] is not None and p["sd"] is not None]


def summarize_scenario(rows, theta, curves):
    """curves = {"w": points, "b": points}. Without usable calibration points
    only the uncorrected values are summarised."""
    out = {"replicates": len(rows), "theta_true": theta}
    for k, tk, ck in (("w", "theta_w", "ci_w"), ("b", "theta_b", "ci_b")):
        pts = usable_points(curves[k])
        raw, cov_raw, corr, cov_c, cov_p, rel, aa = [], [], [], [], [], [], []
        failed = 0
        for r in rows:
            if r[tk] is None or r[ck] is None:
                continue
            raw.append(r[tk])
            cov_raw.append(r[ck][0] <= theta <= r[ck][1])
            if not pts:
                continue
            try:
                c = correct(r[tk], r[ck], pts)
            except ValueError:
                # no usable attenuation: counted as not covered and not reliable
                failed += 1
                cov_c.append(False)
                cov_p.append(False)
                rel.append(False)
                continue
            corr.append(c["theta"])
            cov_c.append(c["ci"][0] <= theta <= c["ci"][1])
            cov_p.append(c["ci_plain"][0] <= theta <= c["ci_plain"][1])
            rel.append(c["reliable"])
            aa.append(c["a"])
        m, s = _mean_sd(raw)
        mc, sc = _mean_sd(corr)
        out[k] = {"analysed": len(raw), "mean_raw": m, "sd_raw": s,
                  "coverage_raw": _frac(cov_raw), "mean_corrected": mc, "sd_corrected": sc,
                  "coverage_corrected": _frac(cov_c), "coverage_plain": _frac(cov_p),
                  "share_reliable": _frac(rel), "mean_a": _mean_sd(aa)[0],
                  "correction_failed": failed}
    return out


def grade(s):
    """Grades for Q1-Q7 of findings/sim3-prereg-2026-12-02.md. The prose there
    is the authority; this is a convenience copy."""
    def ok(c):
        return "PASS" if c else "FAIL"

    def near(x, t, tol):
        return x is not None and abs(x - t) <= tol

    def within(x, lo, hi):
        return x is not None and lo <= x <= hi

    def restored(name, k, tol):
        e = s[name][k]
        return (near(e["mean_corrected"], s[name]["theta_true"], tol)
                and within(e["coverage_corrected"], 0.85, 0.99))

    g69, g = s["T69"]["w"], s["T69G"]["w"]
    td = s["TD"]["w"]
    return {
        "Q1": ok(restored("T69", "w", 0.03)),
        "Q2": ok(restored("T30", "w", 0.03)),
        "Q3": ok(restored("T69H", "w", 0.03)),
        "Q4": ok(all(restored(n, "b", 0.05) for n in PRIMARY)),
        "Q5": ok(all(within(s[n][k]["share_reliable"], 0.95, 1.0)
                     for n in PRIMARY for k in ("w", "b"))),
        "Q6": ok(g["mean_raw"] is not None and g69["mean_raw"] is not None
                 and g["mean_raw"] < g69["mean_raw"]
                 and g["mean_corrected"] is not None and g["mean_corrected"] < 0.69),
        "Q7": ok(within(td["mean_corrected"], 0.57, 0.66)
                 and td["coverage_corrected"] is not None and td["coverage_corrected"] < 0.85),
    }


def analyse(tasks, results, needed):
    by_label = {}
    for t, r in zip(tasks, results):
        by_label.setdefault(t[0], []).append(r)
    cal = {}
    for c in needed:
        rows = {th: by_label.get(cal_label(c, th), []) for th in GRID}
        cal[c] = {"h0": CALIBRATIONS[c]["h0"], "g": CAL_G,
                  "w": curve(rows, "theta_w"), "b": curve(rows, "theta_b")}
    scen = {}
    for name, sc in SCENARIOS.items():
        if name not in by_label:
            continue
        cc = cal[sc["calibration"]]
        summary = summarize_scenario(by_label[name], sc["theta"], {"w": cc["w"], "b": cc["b"]})
        summary["params"] = sc
        summary["replicate_rows"] = by_label[name]
        scen[name] = summary
    return cal, scen


def main(argv=None):
    ap = argparse.ArgumentParser(description="Simulation v3: does the addendum-5 risk-scale "
                                 "correction restore coverage? (research only; synthetic data)")
    ap.add_argument("--reps", type=int, default=200, help="replicates per primary scenario")
    ap.add_argument("--reps-secondary", type=int, default=100,
                    help="replicates per secondary scenario (T69G, TD)")
    ap.add_argument("--cal-reps", type=int, default=60, help="calibration replicates per grid value")
    ap.add_argument("--n", type=int, default=sim2.N_PER_SITE, help="people per site")
    ap.add_argument("--seed", type=int, default=20261202)
    ap.add_argument("--scenarios", nargs="+", default=None, choices=sorted(SCENARIOS))
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out-dir", default="out")
    a = ap.parse_args(argv)
    names = list(a.scenarios) if a.scenarios else list(SCENARIOS)
    shares = sim2.SITE_SHARES
    tasks, needed = build_tasks(names, a.seed, a.n, shares, a.reps, a.reps_secondary,
                                a.cal_reps)
    print("tasks", len(tasks), "workers", a.workers, flush=True)
    t0 = time.time()
    results = run_tasks(tasks, a.workers)
    seconds = time.time() - t0
    cal, scen = analyse(tasks, results, needed)
    out = {"code_version": CODE_VERSION, "design": "sim3 (findings/sim3-prereg-2026-12-02.md)",
           "reps": a.reps, "reps_secondary": a.reps_secondary, "cal_reps": a.cal_reps,
           "n_per_site": a.n, "seed": a.seed, "site_shares": list(shares), "grid": list(GRID),
           "reliable_range": list(RELIABLE), "workers": a.workers, "seconds": round(seconds, 1),
           "calibration": cal, "scenarios": scen}
    if set(SCENARIOS) <= set(scen):
        out["grades"] = grade(scen)
    os.makedirs(a.out_dir, exist_ok=True)
    path = os.path.join(a.out_dir, "sim3.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print(json.dumps(out.get("grades", {}), sort_keys=True))
    print("wrote", path)
    return out


if __name__ == "__main__":
    main()
