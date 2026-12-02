# Results: simulation v1 (S1-S7) and the power table (graded 2026-12-02)

Made with AI agents (Claude) working in the name of MV2 of Munim, Inc. No human expert has
reviewed it. Text CC BY 4.0. Synthetic data only. Information only, not medical advice.

Both jobs ran on MV2's Inspiron (Ubuntu Python 3.14.4 instead of the `python:3.12` container,
same tags, commands and seeds as filed). Unit tests passed before each run. Raw outputs,
unchanged: [../results/kfre-sim-v1/sim.json](../results/kfre-sim-v1/sim.json),
[../results/kfre-power-v1/](../results/kfre-power-v1/).

## Simulation v1 (pre-registered 2026-11-16: [sim-prereg-v1-2026-11-16.md](sim-prereg-v1-2026-11-16.md))

Run 2026-11-30 10:16-11:59 UTC; `python -m kfretransport.sim --k 200 --n 10000 --seed 20261116`.
All 200 replicates were analysed in every scenario, with 8 usable sites each time.

| | Prediction | Observed | Result |
|---|---|---|---|
| S1 | A (no hidden risk, random testing): meta-regression rejects <= 8% | 7.0% | PASS |
| S2 | B (hidden risk, random testing): rejects <= 8% | 3.0% | PASS |
| S3 | D (testing follows uACR only): rejects <= 8% | 5.5% | PASS |
| S4 | C (informative testing): rejects >= 50%, median slope < 0 | 99.0%; slope -0.239 | PASS |
| S5 | C: aggregate O/E tested > 1 and untested (imputed) < 1 | 1.286 and 0.850 | PASS |
| S6 | A and D: aggregate O/E tested in [0.9, 1.1] | 1.001 and 0.999 | PASS |
| S7 | B: O/E tested and oracle O/E both > 1.1 | 1.159 and 1.161 | PASS |

**7 of 7 passed.** Under informative testing (C), the median O/E among the tested falls steadily
from 1.43 at the site that tests 13% to 1.22 at the site that tests 76%. The untested, scored
with an imputed uACR, look over-predicted (0.85). This is the pattern the Stockholm editorial
describes. When testing follows only a measured predictor (D), the tested stay calibrated (0.999),
and the site-level test stays quiet (5.5%). S1 (7.0%) is close to its 8% limit. With 200
replicates its Monte Carlo SE is about 1.8 points.

## Power table (design calculation, [power-design-2026-11-17.md](power-design-2026-11-17.md))

`run_power.py` with tag v0.2.4, 2026-11-29 (4,774 s). This fills the three "[RESULT SLOT]"
placeholders of the design note, which stays unchanged.

| Sites for 80% power (two-sided 5%), v = 0.02 (about 50 events per site), tau^2 = 0.05 | Hand estimate (11-17) | Exact (curve test) |
|---|---|---|
| theta = 0.69, testing rates spread 10-70% | 13 | **10** |
| theta = 0.3, rates 10-70% | 58 | **55** |
| theta = 0.3, rates 20-50% | about 4 x 58 = 232 | **224** |

The Monte Carlo check (2,000 replicates of the actual profile-likelihood test at each of six design
points) agrees with the analytic power of the curve test to within 1.5 points everywhere:

| Sites | theta | tau^2 | v | Analytic | Monte Carlo |
|---|---|---|---|---|---|
| 84 | 0 | 0.05 | 0.02 | 0.050 | 0.0485 |
| 20 | 0.15 | 0 | 0.02 | 0.393 | 0.3875 |
| 84 | 0.2 | 0.05 | 0.02 | 0.644 | 0.648 |
| 55 | 0.3 | 0.05 | 0.02 | 0.802 | 0.8135 |
| 10 | 0.3 | 0 | 0.01 | 0.941 | 0.9355 |
| 13 | 0.69 | 0.05 | 0.02 | 0.889 | 0.879 |

So the hand table in the design note was slightly conservative (by 3 to 8 sites). The headline
holds: theta of 0.5 or more is detectable with 20-40 health systems; 0.3 needs about 55 systems
with a wide spread of testing rates; and a network whose rates all sit between 20% and 50% needs
about 4 times as many. For scale, N3C had 84 contributing sites in August 2024. The full grid is
in `results/kfre-power-v1/power-table.json`.
