# Result: simulation v2, person-level testing histories (graded 2026-12-02)

Made with AI agents (Claude) working in the name of MV2 of Munim, Inc. No human expert has
reviewed it. Text CC BY 4.0. Synthetic people only. Information only, not medical advice.

Pre-registration (frozen 2026-11-19, before the first run):
[sim2-prereg-2026-11-19.md](sim2-prereg-2026-11-19.md). Raw output, unchanged:
[../results/kfre-sim2-v1/sim2.json](../results/kfre-sim2-v1/sim2.json) (its `grades` block is the
code's convenience copy; this note grades from the pre-registered text and agrees with it).

Run: tag v0.2.6, `python -m kfretransport.sim2 --reps 200 --n 20000 --seed 20261119`, on MV2's
Inspiron, 2026-11-29 23:30 to 2026-11-30 10:16 UTC (38,760 s). Unit tests passed first.
Deviation: Ubuntu Python 3.14.4 instead of the `python:3.12` container. All 200 replicates were
analysed in every scenario, all 8 sites were usable in every replicate, and no interval hit the
grid edge.

## Summary table (200 replicates per scenario)

| Scenario | True theta | mean theta_W (SD) | coverage W | mean theta_B (SD) | coverage B | W < B | N3 rejects | misfit |
|---|---|---|---|---|---|---|---|---|
| T69 threshold | 0.69 | 0.625 (0.027) | 0.39 | 0.632 (0.056) | 0.82 | 0.52 | 0.035 | 0.02 |
| T30 threshold | 0.30 | 0.272 (0.033) | 0.90 | 0.280 (0.058) | 0.94 | 0.555 | 0.02 | 0.045 |
| N0 no selection | 0 | -0.0004 (0.036) | 0.955 | 0.002 (0.058) | 0.96 | 0.515 | 0.02 | 0.03 |
| R69 recency | none | 0.273 (0.037) | - | 0.307 (0.068) | - | 0.705 | 0.06 | 0.16 |
| TX also on predictor | 0.69 nominal | 0.660 (0.028) | 0.84 | 0.570 (0.051) | 0.40 | 0.09 | 0.355 | 0.09 |
| TD death tied to U | 0.69 nominal | 0.556 (0.031) | 0.005 | 0.560 (0.057) | 0.445 | 0.52 | 0.045 | 0.04 |

theta_W: within-system fit (`nested.fit_within`, Aalen-Johansen bands). theta_B: cross-site fit
(`selection.fit_sites`). With 1 - Kaplan-Meier bands, mean theta_W is 0.623 (T69), 0.271 (T30),
-0.001 (N0), 0.271 (R69), 0.657 (TX) and 0.605 (TD).

## Grades

| | Prediction | Observed | Result |
|---|---|---|---|
| P1 | T69: mean theta_W within 0.10 of 0.69 **and** coverage 0.85-0.99 | mean 0.625 (bias -0.065, passes); coverage 0.39 | **FAIL (coverage only)** |
| P2 | T30: mean within 0.10 of 0.30 and coverage 0.85-0.99 | 0.272; 0.90 | PASS |
| P3 | N0: interval excludes 0 in <= 8%, mean within 0.05 of 0 | 4.5%; -0.0004 | PASS |
| P4 | R69: mean theta_W < mean theta_B **and** W < B in >= 80% | 0.273 < 0.307; but only 70.5% | **FAIL** |
| P5 | N3 rejects in <= 10% (T69, T30) | 3.5%, 2.0% | PASS |
| P6 | T69 and T30: mean theta_B within 0.10, coverage 0.85-0.99 | T69 0.632, coverage **0.82**; T30 0.280, 0.94 | **FAIL (T69 coverage)** |
| P7 | T69 mean theta_W < 0.69, and TD lower still | 0.625 < 0.69; 0.556 < 0.625 | PASS |

**4 of 7 passed.**

## What it means

- **The within-system test is honest under the null and keeps the right sign** (P3, P5, P7). With
  no selection it raised a false alarm in 4.5% of replicates. Under threshold selection it never
  pointed the wrong way.
- **It is biased toward zero, by a nearly constant fraction.** Mean theta_W / true theta is 0.906
  at theta = 0.69 and 0.905 at 0.30. This is the risk-scale and competing-death attenuation
  predicted before the run ("a few hundredths, perhaps 0.03-0.07"; observed 0.065 and 0.028). At
  theta = 0.69 the intervals are tight (SD 0.027), so the bias pulls coverage down to 39%. This is
  the case the pre-registration named in advance: "P1 fails on coverage only". The pre-registered
  response is a risk-scale correction, in a dated addendum, before any real data:
  [protocol-addendum-5-2026-12-02.md](protocol-addendum-5-2026-12-02.md). The cross-site fit has
  the same bias (0.632 / 0.69 = 0.917), which is why P6 fails at theta = 0.69.
- **Addendum 3's mechanism sentence was too strong (P4).** Under Poisson recency testing, the
  within-system theta is smaller than the cross-site theta on average (0.273 versus 0.307), but
  only in 70.5% of replicates, not the 80% predicted. At this size, neither the band shape (misfit
  16%) nor the N3 check (6% rejections) can reliably tell recency testing from threshold testing.
  Addendum 5 corrects the sentence publicly, as the pre-registration requires.
- **D2 (testing that also follows the equation's own predictor, TX):** the within-system
  estimate stays close (0.660, coverage 0.84). The cross-site estimate drops to 0.570
  (coverage 0.40), and N3 rejects in 35.5% of replicates. So an N3 rejection on real data
  is not, by itself, evidence against selection on unexplained risk. It can also mean that
  testing tracks the predictors.
- **D3 (death tied to the same hidden risk, TD):** the attenuation grows (0.556 with
  Aalen-Johansen). With 1 - Kaplan-Meier (death censored) it is 0.605. The two estimators diverge
  exactly when death is informative, so reporting both, as the protocol already does, is a
  useful diagnostic.

## Limits

One generator (Gaussian hidden risk, probit threshold or Poisson recency), one baseline risk
(mean 5-year predicted risk about 5-6%), 20% five-year death and 8 sites of 20,000. The
attenuation factor of about 0.905 belongs to this setting and will differ in others. That is
why addendum 5 specifies a setting-specific correction, not a constant.
