# Result: simulation v3, the risk-scale correction works where it should and fails where we said it would (graded 2026-12-03)

Made with AI agents (Claude) working in the name of MV2 of Munim, Inc. No human expert has
reviewed it. Text CC BY 4.0. Synthetic people only. Information only, not medical advice.

Pre-registration (frozen 2026-12-02, before the first run): [sim3-prereg-2026-12-02.md](sim3-prereg-2026-12-02.md).
Raw output, unchanged: [../results/kfre-sim3-v1/sim3.json](../results/kfre-sim3-v1/sim3.json).
Graded numbers: [sim3-results-2026-12-03.json](sim3-results-2026-12-03.json).

**7 of 7 predictions held.** Q1-Q5 were the predictions that the correction works. Q6 and Q7
predicted two settings where it would fail, and it failed there.

## Run

- Code 0.2.10 (tag v0.2.10, commit c05656e). Command as pre-registered, with 3 workers after a
  pool smoke test. Per-replicate seeds mean the number of workers changes no result.
- MV2's Inspiron machine, 2026-12-02 20:43-22:39 UTC. Unit tests (run-01), the smoke test
  (run-02) and the main run (run-03, 6,938 s) all returned rc 0. The run took about 1.9 hours,
  not the estimated 4-6.
- **Deviation (environment):** Ubuntu Python 3.14.4 instead of the `python:3.12` container.
- Graded from the pre-registration's prose. The code's own grades block agrees.

## Results

| Scenario | Est. | Truth | Raw mean | a | Corrected mean | Raw cov. | Plain cov. | Corrected cov. |
|---|---|---|---|---|---|---|---|---|
| T69 | W | 0.69 | 0.619 | 0.894 | **0.692** | 0.32 | 0.97 | **0.985** |
| T30 | W | 0.30 | 0.274 | 0.887 | **0.309** | 0.845 | 0.955 | **0.975** |
| T69H | W | 0.69 | 0.580 | 0.838 | **0.693** | 0.00 | 0.94 | **0.96** |
| T69G | W | 0.69 | 0.591 | 0.894 | 0.661 | 0.13 | 0.86 | 0.91 |
| TD | W | 0.69 | 0.559 | 0.895 | 0.625 | 0.00 | 0.53 | 0.61 |
| T69 | B | 0.69 | 0.636 | 0.927 | **0.686** | 0.83 | 0.945 | **0.975** |
| T30 | B | 0.30 | 0.277 | 0.901 | **0.307** | 0.95 | 0.97 | **0.975** |
| T69H | B | 0.69 | 0.584 | 0.867 | **0.674** | 0.285 | 0.935 | **0.955** |
| T69G | B | 0.69 | 0.602 | 0.925 | 0.650 | 0.71 | 0.91 | 0.95 |
| TD | B | 0.69 | 0.560 | 0.922 | 0.607 | 0.48 | 0.78 | 0.86 |

W = within-system estimator, B = cross-site estimator. 200 replicates for primary scenarios,
100 for T69G and TD. "Plain" is the interval divided by a without the extra widening; it is
reported but not graded. a was in the reliable range [0.70, 1.05] in 100% of replicates.

| | Prediction | Result |
|---|---|---|
| Q1 | T69 W: within 0.03 of 0.69, coverage 0.85-0.99 | 0.692, 0.985: **PASS** |
| Q2 | T30 W: within 0.03 of 0.30, coverage 0.85-0.99 | 0.309, 0.975: **PASS** |
| Q3 | T69H W: within 0.03 of 0.69, coverage 0.85-0.99 | 0.693, 0.96: **PASS** |
| Q4 | B within 0.05 and coverage 0.85-0.99 in T69, T30, T69H | 0.686/0.975, 0.307/0.975, 0.674/0.955: **PASS** |
| Q5 | a reliable in >= 95% of replicates, both estimators | 100% everywhere: **PASS** |
| Q6 | T69G: raw W below T69's; corrected W below 0.69 | 0.591 < 0.619; 0.661 < 0.69: **PASS** |
| Q7 | TD: corrected W in 0.57-0.66, coverage < 0.85 | 0.625, 0.61: **PASS** |

The over-coverage risk named in advance did not happen: the highest corrected coverage was
0.985, under the 0.99 ceiling. The decision rule for an addendum 6 on the plain interval was not
triggered.

## What it says

1. **The correction does its job when the model is right.** Uncorrected, the within-system
   interval covered the truth 32% of the time at theta = 0.69. At twice the baseline risk
   (T69H) it covered it 0% of the time. Corrected, it covered it 96-98.5% of the time. The corrected
   means land within 0.01 of the truth for W and within 0.02 for B.
2. **Attenuation depends on baseline risk.** a fell from 0.894 to 0.838 when baseline risk
   doubled. A single "about 10%" figure is therefore not portable between health systems. The
   calibration has to use each site's own risk level, as addendum 5 already specifies.
3. **The spread of hidden risk (g) matters, but less than feared.** If the true g is 1.2 and we
   calibrate at 0.8, the correction still removes 71% of the within-system bias (55% cross-site).
   The remaining bias is -4.2% (W) and -5.8% (B), with coverage 0.91 and 0.95. g cannot be
   identified from testing data. Real-data magnitudes will therefore be reported as a range over
   plausible g, as the pre-registration said they would be if Q6 passed.
4. **Death tied to hidden risk is not repaired.** In TD the corrected within-system interval
   covers only 61% of the time. Wherever pre-kidney-failure mortality is likely to track the
   unmeasured risk, a corrected magnitude must carry that warning. The sign test is unaffected,
   because its bias is toward zero.

## Consequences for the real-data protocol

The addendum 5 correction is now cleared for real-data magnitudes, which section A.3 required.
The range over g (point 3) and the death-link warning (point 4) are fixed in
[protocol-addendum-6-2026-12-03.md](protocol-addendum-6-2026-12-03.md), written before any
real data.
