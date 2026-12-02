# SPDX-License-Identifier: Apache-2.0
# Tests for sim3.py (0.2.10): scenarios, the baseline switch, determinism, the
# calibration curve, the addendum-5 correction and the grading arithmetic, on
# invented numbers worked by hand in the comments.
import math
import random
import unittest

from kfretransport import sim2
from kfretransport.sim3 import (GRID, SCENARIOS, attenuation, baseline, build_tasks,
                                cal_scenario, correct, curve, grade, one_replicate, sd_at,
                                summarize_scenario)

# calibration points: a(0.2) = .18/.2 = .9, a(0.4) = .36/.4 = .9, a(0.6) = .57/.6 = .95
P = [{"theta": 0.2, "mean": 0.18, "sd": 0.03, "n": 60},
     {"theta": 0.4, "mean": 0.36, "sd": 0.04, "n": 60},
     {"theta": 0.6, "mean": 0.57, "sd": 0.05, "n": 60}]


class TestScenarios(unittest.TestCase):
    def test_theta_is_g_times_rho(self):
        for name, sc in SCENARIOS.items():
            self.assertAlmostEqual(sc["g"] * sc["rho"], sc["theta"], places=12, msg=name)
            self.assertLess(sc["rho"], 1.0)
        self.assertEqual(SCENARIOS["T69H"]["h0"], 0.08)
        self.assertEqual(SCENARIOS["T69G"]["calibration"], "base")

    def test_cal_scenario(self):
        sc = cal_scenario(0.6, 0.08)
        self.assertAlmostEqual(sc["rho"], 0.75, places=12)
        self.assertEqual((sc["g"], sc["h0"], sc["g_death"], sc["beta_x"]), (0.8, 0.08, 0.0, 0.0))
        for bad in (0.0, 0.8, -0.1):
            with self.assertRaises(ValueError):
                cal_scenario(bad, 0.04)
        for th in GRID:
            self.assertLess(cal_scenario(th, 0.04)["rho"], 1.0)


class TestBaseline(unittest.TestCase):
    def test_restores(self):
        self.assertEqual(sim2.H0, 0.04)
        with baseline(0.08):
            self.assertEqual(sim2.H0, 0.08)
        self.assertEqual(sim2.H0, 0.04)
        with self.assertRaises(RuntimeError):
            with baseline(0.08):
                raise RuntimeError("boom")
        self.assertEqual(sim2.H0, 0.04)

    def test_doubles_the_cumulative_hazard(self):
        # same draws per person (3 gauss, 2 expovariate, 1 uniform) whatever H0 is, so
        # each person keeps x and the testing band; -ln(1 - p) doubles exactly
        a = sim2.simulate_site(random.Random(5), 50, 0.3, SCENARIOS["T69"])
        with baseline(0.08):
            b = sim2.simulate_site(random.Random(5), 50, 0.3, SCENARIOS["T69"])
        for pa, pb in zip(a, b):
            self.assertEqual(pa[0], pb[0])
            self.assertAlmostEqual(-math.log1p(-pb[3]) / -math.log1p(-pa[3]), 2.0, places=9)


class TestReplicate(unittest.TestCase):
    def test_deterministic_and_restores_h0(self):
        sc = dict(SCENARIOS["T69H"])
        t = ("T69H", sc, 0, 7, 2000, (0.2, 0.4, 0.6))
        a = one_replicate(t)
        b = one_replicate(t)
        self.assertEqual(a, b)
        self.assertEqual(set(a), {"usable_sites", "theta_w", "ci_w", "theta_b", "ci_b", "edge_w"})
        self.assertEqual(sim2.H0, 0.04)

    def test_build_tasks(self):
        tasks, needed = build_tasks(["T69", "T69H"], 1, 100, (0.2, 0.4), 3, 2, 2)
        self.assertEqual(needed, ["base", "risk2x"])
        self.assertEqual(len(tasks), 2 * 5 * 2 + 3 + 3)
        self.assertEqual(tasks[0][0], "cal-base-0.15")
        self.assertAlmostEqual(tasks[0][1]["rho"], 0.1875, places=12)
        self.assertEqual(tasks[10][0], "cal-risk2x-0.15")
        self.assertEqual(tasks[10][1]["h0"], 0.08)
        self.assertEqual([t[0] for t in tasks[20:]], ["T69"] * 3 + ["T69H"] * 3)
        self.assertEqual([t[2] for t in tasks[20:]], [0, 1, 2, 0, 1, 2])
        tasks, needed = build_tasks(["T69G", "TD"], 1, 100, (0.2, 0.4), 3, 2, 1)
        self.assertEqual(needed, ["base"])
        self.assertEqual(len(tasks), 5 + 2 + 2)


class TestCorrection(unittest.TestCase):
    def test_curve(self):
        rows = {0.4: [{"theta_w": 0.3, "theta_b": None}, {"theta_w": 0.4, "theta_b": 0.5}],
                0.2: [{"theta_w": 0.2, "theta_b": 0.1}, {"theta_w": None, "theta_b": 0.3}]}
        w = curve(rows, "theta_w")
        self.assertEqual([p["theta"] for p in w], [0.2, 0.4])
        self.assertEqual((w[0]["mean"], w[0]["sd"], w[0]["n"]), (0.2, None, 1))
        self.assertAlmostEqual(w[1]["mean"], 0.35, places=12)
        self.assertAlmostEqual(w[1]["sd"], math.sqrt(0.005), places=12)
        b = curve(rows, "theta_b")
        self.assertAlmostEqual(b[0]["mean"], 0.2, places=12)
        self.assertAlmostEqual(b[0]["sd"], math.sqrt(0.02), places=12)
        self.assertEqual((b[1]["mean"], b[1]["n"]), (0.5, 1))

    def test_attenuation(self):
        self.assertAlmostEqual(attenuation(P, 0.1), 0.9, places=12)
        self.assertAlmostEqual(attenuation(P, -0.3), 0.9, places=12)
        # 0.5: m = .36 + .5 * (.57 - .36) = .465; a = .465 / .5 = .93
        self.assertAlmostEqual(attenuation(P, 0.5), 0.93, places=12)
        self.assertAlmostEqual(attenuation(P, 0.8), 0.95, places=12)
        self.assertAlmostEqual(sd_at(P, 0.5), 0.045, places=12)
        self.assertAlmostEqual(sd_at(P, 0.1), 0.03, places=12)
        self.assertAlmostEqual(sd_at(P, 0.9), 0.05, places=12)

    def test_correct(self):
        c = correct(0.5, [0.44, 0.58], P)
        # a .93; theta 0.5 / .93; low half sqrt(.06^2 + .045^2) / .93 = .075 / .93;
        # high half sqrt(.08^2 + .045^2) / .93 = sqrt(.008425) / .93 = .0917878 / .93
        self.assertAlmostEqual(c["a"], 0.93, places=12)
        self.assertAlmostEqual(c["theta"], 0.5 / 0.93, places=12)
        self.assertAlmostEqual(c["ci"][0], 0.425 / 0.93, places=9)
        self.assertAlmostEqual(c["ci"][1], 0.636331, places=6)
        self.assertAlmostEqual(c["ci_plain"][0], 0.44 / 0.93, places=12)
        self.assertAlmostEqual(c["ci_plain"][1], 0.58 / 0.93, places=12)
        self.assertTrue(c["reliable"])
        low = correct(0.3, [0.25, 0.35], [{"theta": 0.2, "mean": 0.12, "sd": 0.03, "n": 9}])
        self.assertAlmostEqual(low["a"], 0.6, places=12)        # .12 / .2
        self.assertAlmostEqual(low["theta"], 0.5, places=12)
        self.assertFalse(low["reliable"])
        with self.assertRaises(ValueError):
            correct(0.3, [0.2, 0.4], [{"theta": 0.2, "mean": -0.02, "sd": 0.03, "n": 9}])

    def test_summarize_scenario(self):
        rows = [{"theta_w": 0.5, "ci_w": [0.44, 0.58], "theta_b": None, "ci_b": None},
                {"theta_w": 0.6, "ci_w": [0.55, 0.65], "theta_b": 0.5, "ci_b": [0.4, 0.6]}]
        s = summarize_scenario(rows, 0.55, {"w": P, "b": P})
        w = s["w"]
        self.assertEqual((s["replicates"], w["analysed"], s["b"]["analysed"]), (2, 2, 1))
        self.assertAlmostEqual(w["mean_raw"], 0.55, places=12)
        self.assertAlmostEqual(w["sd_raw"], math.sqrt(0.005), places=12)
        self.assertEqual(w["coverage_raw"], 1.0)          # both raw intervals hold .55
        # row 2: a = .57 / .6 = .95; theta .6 / .95 = .631579; low half
        # sqrt(.05^2 + .05^2) / .95 = .074432 -> .557147 > .55: not covered (plain .578947 too)
        self.assertEqual(w["coverage_corrected"], 0.5)
        self.assertEqual(w["coverage_plain"], 0.5)
        self.assertAlmostEqual(w["mean_corrected"], (0.5 / 0.93 + 0.6 / 0.95) / 2, places=12)
        self.assertAlmostEqual(w["mean_a"], 0.94, places=12)
        self.assertEqual(w["share_reliable"], 1.0)
        self.assertEqual(s["b"]["coverage_corrected"], 1.0)
        self.assertIsNone(s["b"]["sd_raw"])
        self.assertEqual(w["correction_failed"], 0)
        # no usable calibration points: raw values only
        none = summarize_scenario(rows, 0.55, {"w": [], "b": [{"theta": 0.2, "mean": None,
                                                               "sd": None, "n": 0}]})
        self.assertAlmostEqual(none["w"]["mean_raw"], 0.55, places=12)
        self.assertIsNone(none["w"]["mean_corrected"])
        self.assertIsNone(none["w"]["coverage_corrected"])
        self.assertIsNone(none["b"]["coverage_corrected"])
        # a negative calibration mean: both W corrections fail and count as misses
        neg = summarize_scenario(rows, 0.55, {"w": [{"theta": 0.2, "mean": -0.02, "sd": 0.03,
                                                     "n": 9}], "b": P})
        self.assertEqual(neg["w"]["correction_failed"], 2)
        self.assertEqual((neg["w"]["coverage_corrected"], neg["w"]["share_reliable"]), (0.0, 0.0))
        self.assertIsNone(neg["w"]["mean_corrected"])
        self.assertEqual(neg["b"]["coverage_corrected"], 1.0)


GOOD = {
    "T69": {"theta_true": 0.69,
            "w": {"mean_corrected": 0.69, "coverage_corrected": 0.95, "share_reliable": 1.0,
                  "mean_raw": 0.625},
            "b": {"mean_corrected": 0.70, "coverage_corrected": 0.94, "share_reliable": 1.0}},
    "T30": {"theta_true": 0.30,
            "w": {"mean_corrected": 0.30, "coverage_corrected": 0.96, "share_reliable": 1.0},
            "b": {"mean_corrected": 0.29, "coverage_corrected": 0.95, "share_reliable": 1.0}},
    "T69H": {"theta_true": 0.69,
             "w": {"mean_corrected": 0.68, "coverage_corrected": 0.93, "share_reliable": 0.99},
             "b": {"mean_corrected": 0.67, "coverage_corrected": 0.92, "share_reliable": 1.0}},
    "T69G": {"theta_true": 0.69, "w": {"mean_raw": 0.58, "mean_corrected": 0.64}},
    "TD": {"theta_true": 0.69, "w": {"mean_corrected": 0.61, "coverage_corrected": 0.5}},
}


class TestGrade(unittest.TestCase):
    def test_all_pass(self):
        self.assertEqual(set(grade(GOOD).values()), {"PASS"})
        self.assertEqual(sorted(grade(GOOD)), ["Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7"])

    def test_failures(self):
        bad = {k: {kk: (dict(vv) if isinstance(vv, dict) else vv) for kk, vv in v.items()}
               for k, v in GOOD.items()}
        bad["T69"]["w"]["coverage_corrected"] = 0.995     # over-covers: above 0.99
        bad["T69H"]["b"]["mean_corrected"] = 0.60         # 0.09 from 0.69 > 0.05
        bad["T30"]["w"]["share_reliable"] = 0.90
        bad["T69G"]["w"]["mean_raw"] = 0.63               # not below T69's 0.625
        bad["TD"]["w"]["coverage_corrected"] = 0.90
        g = grade(bad)
        self.assertEqual([g[q] for q in ("Q1", "Q4", "Q5", "Q6", "Q7")], ["FAIL"] * 5)
        self.assertEqual((g["Q2"], g["Q3"]), ("PASS", "PASS"))
        bad["T30"]["w"]["mean_corrected"] = None
        self.assertEqual(grade(bad)["Q2"], "FAIL")


if __name__ == "__main__":
    unittest.main()
