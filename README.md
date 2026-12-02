# kfre-transport

Open, tested building blocks for one real-world-evidence question: **does the 4-variable Kidney
Failure Risk Equation (KFRE) stay calibrated when it moves between health systems that differ in
who gets a urine albumin (uACR) test?**

> Research code only. **Information only, not medical advice, not a medical device.** It is not a
> clinical calculator and must not be used for decisions about any person.
> Made with AI agents (Claude) working in the name of MV2 of Munim, Inc. (mv2@munimtech.com).
> No human expert has reviewed it yet. Code Apache-2.0; text CC BY 4.0.

## Results (2026-12-02): four pre-registered studies graded

The four queued jobs ran on 2026-11-29/30 on MV2's own machine (Ubuntu Python 3.14.4 instead of
the `python:3.12` container; same tags, commands and seeds). Raw outputs are in `results/`,
unchanged, and each study is graded against its frozen pre-registration:

| Study | Pre-registered | Result | Note |
|---|---|---|---|
| NHANES: what US-style uACR testing does to the KFRE | H1-H4 (2026-11-17) | **4 of 4 passed** | [findings/nhanes-testing-results-v1-2026-12-02.md](findings/nhanes-testing-results-v1-2026-12-02.md) |
| Simulation v1 (site-level) | S1-S7 (2026-11-16) | **7 of 7 passed** | [findings/sim-v1-and-power-results-2026-12-02.md](findings/sim-v1-and-power-results-2026-12-02.md) |
| Simulation v2 (person-level, whole analysis) | P1-P7 (2026-11-19) | **4 of 7 passed** (P1 and P6 on coverage, P4) | [findings/sim2-results-2026-12-02.md](findings/sim2-results-2026-12-02.md) |
| Power table | design note (2026-11-17) | exact: 10 / 55 / 224 sites (hand: 13 / 58 / ~232) | [findings/sim-v1-and-power-results-2026-12-02.md](findings/sim-v1-and-power-results-2026-12-02.md) |
| Simulation v3 (does the risk-scale correction work?) | Q1-Q7 (2026-12-02) | **filed, not run yet** | [findings/sim3-prereg-2026-12-02.md](findings/sim3-prereg-2026-12-02.md) |

- **NHANES (H1-H4 all passed).** Under the testing rates measured in insured US adults with CKD
  (63% with diabetes, 25% without), only 47.3% (95% CI 43.8-50.8%) of US adults with CKD G3-G4
  whose 5-year KFRE is at least 5% would have the uACR the equation needs. That is about 701,000
  adults a year on average over 2009-2018 (574,000-828,000) left unscored. Among those who would
  be scored, mean KFRE is 20% higher than among all (1.205). Imputing the untested group's uACR
  from tested people overstates their risk by 13% relative to non-selective testing
  (selection_ratio 1.130, 1.048-1.212). Guideline testing (diabetes or hypertension) would score
  93.3%. **Deviation:** the 2007-2008 cycle dropped out, because its albumin file has no `URDACT`
  column. Shares and ratios are unaffected. Counts are corrected by 6/5 and labelled. A six-cycle
  re-run with code 0.2.9 is filed.
- **Simulation v2.** The within-system test is quiet without selection (4.5% false alarms) and
  never points the wrong way. Both theta estimators are attenuated by about 10% (0.906 x the truth
  at 0.69, 0.905 at 0.30), as predicted before the run. That cost P1 its coverage, and P6 at
  theta = 0.69. Addendum 3's claim that recency testing gives a visibly smaller within-system
  theta held on average but not reliably (P4).
- **Protocol addendum 5** (before any real data):
  [findings/protocol-addendum-5-2026-12-02.md](findings/protocol-addendum-5-2026-12-02.md). It adds a
  setting-specific risk-scale correction for magnitudes (checked first in a pre-registered sim3),
  publicly corrects addendum 3, and fixes the six-cycle NHANES re-run.

## 0.2.10 (2026-12-02): simulation v3, a test of the correction

`kfretransport/sim3.py` checks addendum 5's risk-scale correction before it is used on any real
data. It builds the calibration curve (mean and SD of the estimate at true theta 0.15 to 0.75)
with sim2's own generator, corrects every replicate, and asks whether the corrected 95% intervals
cover the truth 85-99% of the time at theta 0.69 and 0.30 and at twice the baseline risk. Two
extra arms show where the correction should **not** work, and say so in advance: a wider spread
of hidden risk than the calibration assumes (T69G), and death tied to the same hidden risk (TD).
Pre-registration: [findings/sim3-prereg-2026-12-02.md](findings/sim3-prereg-2026-12-02.md).
Replicates are seeded by (seed, scenario, index), so `--workers` does not change any number.

## Why this question

- In Stockholm's SCREAM data only 26,229 of 116,158 adults with CKD stages 3-4 had a uACR result,
  and among them the 4-variable KFRE under-predicted (observed/expected 2.11)
  (Cleary et al., BMJ Med 2026;5:e001950, PMID 41658049).
- The accompanying editorial (Walker & Lees, BMJ Med 2026;5:e002559, PMID 41658048) describes
  under-estimation in patients with uACR data and over-estimation in those without, and suggests
  unmeasured factors drive both the decision to test and the risk.
- In 291,155 insured US adults with CKD (2015-2019), 63% of those with diabetes had albuminuria
  testing, against 25% of those without (Chu et al., BMC Prim Care 2022;23:299, PMID 36434513).
- If testing is this selective, a model that is calibrated at one health system can fail at
  another purely because the two test different people. Complete-case analysis hides this.
  NIH NCATS's Real-World Evidence Innovation Challenge names kidney disease as a priority area
  and asks for methods whose reproducibility, transportability and stability can be measured
  across health systems.
- Death competes with kidney failure. In 30,801 Alberta adults with stage 4 CKD more people died
  than reached kidney failure, and treating death as censoring overstated 5-year kidney-failure
  risk by about 7% (Ravani et al., JASN 2019;30:2219-2227, PMID 31540963). A transportability
  study must therefore say which "observed risk" it compares the KFRE with.

## 0.2.9 (2026-12-02): NHANES 2007-2008 fix

`nhanes.py` now computes uACR as 100 x URXUMA / URXUCR (mg/g) when `URDACT` is missing (the
2007-2008 file ALB_CR_E has only albumin and creatinine). It also reports `cycles_contributing`,
`weights_ok` and `acr_computed`. Nothing else changes.

## 0.2.7 (2026-11-24): the transport formula and a held-out test

`kfretransport/transport.py` turns the selection-calibration curve into a **prediction for a
health system the fit has not seen**: its log O/E among the tested, from its testing rate alone,
with a 95% prediction interval (linearised fit variance + between-site variance tau2 + the new
site's own sampling variance). `leave_one_out()` then checks whether that prediction is any good:
each site is predicted from the others, by the curve and by a random-effects mean that ignores
testing, and the two are compared. Pre-registered before any data:
[findings/protocol-addendum-4-2026-11-24.md](findings/protocol-addendum-4-2026-11-24.md) (T1 skill
and wins, T2 interval coverage, T3 stability). Tested only on invented numbers; **not run on any
real or simulated multi-site data yet**.

## 0.2.6 (2026-11-19): a person-level simulation of the whole analysis

`kfretransport/sim2.py` generates synthetic people with full testing histories, follow-up,
censoring and death as a competing event. It then runs the **same code a health system would
run**: recency bands, Aalen-Johansen O/E, merging of small bands, the within-system fit of theta,
the cross-site fit and the consistency check. Pre-registration:
[findings/sim2-prereg-2026-11-19.md](findings/sim2-prereg-2026-11-19.md); result above.

## 0.2.5 (2026-11-18): a test that works inside one health system

`kfretransport/nested.py` tests the selection curve **inside one system**. It keeps the cohort,
equation, baseline and estimator fixed, changes only the uACR lookback window (90, 180 and 365
days), and scores disjoint recency bands. Design note:
[findings/nested-window-design-2026-11-18.md](findings/nested-window-design-2026-11-18.md);
pre-registration: [findings/protocol-addendum-3-2026-11-18.md](findings/protocol-addendum-3-2026-11-18.md)
(see addendum 5 for a correction to its mechanism sentence).

## Evidence map v1 (2026-11-17): the published studies cannot answer it yet

The pre-registered evidence map
([prereg](findings/evidence-map-prereg-v1-2026-11-17.md),
[extraction and result](findings/evidence-map-extraction-v1-2026-11-17.md),
[table](findings/evidence-map-extraction-v1-2026-11-17.csv)) found only **2** of about 45
real-world KFRE validations that report both the testing rate and observed-versus-predicted risk.
That is fewer than the pre-registered 5, so the analysis is **not estimable** (this is not a null
result).

## 0.2.4: how many health systems a study needs

`kfretransport/power.py`: [findings/power-design-2026-11-17.md](findings/power-design-2026-11-17.md);
exact values above. Sites that test few people carry most of the information (the inverse
Mills ratio m(p) = phi(Phi^-1(p)) / p).

## 0.2.3: a closed-form selection-calibration curve

    O/E (tested) = Phi(Phi^-1(p) + theta) / p      relative to the whole cohort's O/E,

where p is the site's testing rate and theta is the covariance between the unexplained log-hazard
and the testing propensity. Derivation:
[findings/selection-curve-2026-11-17.md](findings/selection-curve-2026-11-17.md); secondary
analysis: [findings/protocol-addendum-2-2026-11-17.md](findings/protocol-addendum-2-2026-11-17.md).

## What is here

| Module | What it does | Checked by |
|---|---|---|
| `kfretransport/equations.py` | CKD-EPI 2021 (race-free) and 2009 creatinine eGFR; 4-variable KFRE (2- and 5-year; North American and non-North American baselines); KDIGO G and A categories; unit conversions | hand-worked unit tests |
| `kfretransport/metrics.py` | O/E, Brier, C-statistic, calibration slope/intercept, DerSimonian-Laird pooling with prediction interval, random-effects meta-regression (Knapp-Hartung), Aalen-Johansen and 1 - Kaplan-Meier, time-to-event O/E with delta-method variance | hand-worked unit tests |
| `kfretransport/pool.py` | pools site summaries into the pre-declared analyses and masks small cells | hand-worked unit tests |
| `kfretransport/selection.py` | the selection-calibration curve, its risk-scale version by quadrature, and a multi-site fit of theta | unit tests |
| `kfretransport/transport.py` | transport formula and the leave-one-site-out test of addendum 4 | unit tests |
| `kfretransport/power.py` | power and sites needed for the curve and linear tests; Monte Carlo check | unit tests; exact table run 2026-11-29 |
| `kfretransport/nested.py` | within-site nested-window design | unit tests |
| `kfretransport/sim.py` | synthetic multi-site study (4 scenarios) | property tests; **run and graded 2026-12-02 (7/7)** |
| `kfretransport/sim2.py` | person-level simulation of the whole analysis | unit tests; **run and graded 2026-12-02 (4/7)** |
| `kfretransport/sim3.py` | checks addendum 5's risk-scale correction (calibration curve, corrected intervals) | hand-worked unit tests; filed 2026-12-02 |
| `kfretransport/nhanes.py` | applies US testing patterns to NHANES, where everyone has a uACR | hand-worked unit tests; **v1 run and graded 2026-12-02 (4/4)**; six-cycle v2 filed |
| `kfretransport/albuminuria.py` | estimated uACR from a urine protein-to-creatinine ratio (Sumida et al. 2020), sensitivity analysis only | tests against five reported figures |
| `kfretransport/conceptsets.py` | LOINC / SNOMED / ICD10CM / UCUM concept sets | checked 2026-11-16 against tx.fhir.org |
| `kfretransport/omop.py` | OMOP CDM v5.4 cohort builder and site summary (no person-level rows) | hand-traced tests on an invented extract |

Python 3.9+, standard library only, no network (except `nhanes.py`, which downloads public
NHANES files and needs pandas to read them).

```
python -m unittest discover -v
python -m kfretransport.sim --k 200 --n 10000 --seed 20261116 --out-dir out
python -m kfretransport.sim2 --reps 200 --n 20000 --seed 20261119 --out-dir out
python -m kfretransport.sim3 --workers 3 --out-dir out
python -m kfretransport.nhanes --data-dir nhanes-data --out-dir out
python -m kfretransport.omop --cdm-dir path/to/omop_csv --out site-a.json
python -m kfretransport.nested --cdm-dir path/to/omop_csv --out site-a-nested.json
python -m kfretransport.pool site-a.json site-b.json site-c.json --out pooled.json --min-cell 20
python -m kfretransport.transport --sites sites.json --tau2 0.05 --loo --predict 0.15
python -m kfretransport.selection --theta 0.1 0.3 0.69 --rates 0.1 0.25 0.4 0.63 0.9
python -m kfretransport.power --theta 0.3 0.69 --site-variance 0.02 --tau2 0.05 --spread 0.1 0.7
```

## Pre-registrations and protocol

- [protocol-addendum-1](findings/protocol-addendum-1-2026-11-17.md): primary multi-site analysis
  (log O/E meta-regression on the measured testing rate; predicted slope negative).
- [protocol-addendum-2](findings/protocol-addendum-2-2026-11-17.md): cross-site curve fit, theta > 0.
- [protocol-addendum-3](findings/protocol-addendum-3-2026-11-18.md): within-system nested-window test.
- [protocol-addendum-4](findings/protocol-addendum-4-2026-11-24.md): held-out transport test.
- [protocol-addendum-5](findings/protocol-addendum-5-2026-12-02.md): risk-scale correction,
  correction to addendum 3, six-cycle NHANES re-run.
- [sim3-prereg](findings/sim3-prereg-2026-12-02.md): the test of addendum 5's correction (Q1-Q7).
- [sim-prereg-v1](findings/sim-prereg-v1-2026-11-16.md), [sim2-prereg](findings/sim2-prereg-2026-11-19.md),
  [nhanes-testing-prereg-v1](findings/nhanes-testing-prereg-v1-2026-11-17.md),
  [evidence-map-prereg-v1](findings/evidence-map-prereg-v1-2026-11-17.md): graded; see above.

### OMOP cohort definitions (pre-declared in `omop.py`)

- eGFR is always recomputed from serum creatinine with CKD-EPI 2021. The site's stored eGFR is
  never used.
- Index date: the first eGFR in [10, 60) at least 90 days into an unbroken run below 60. Adults
  only; sex recorded as male or female.
- Excluded: any kidney replacement therapy (KRT) record on or before the index date.
- uACR: the latest value in the 365 days up to the index date, in mg/g. People without one stay
  in the cohort as "untested".
- Outcome: the first KRT record after the index date. Death first is a competing event.
- Output: counts and rates only, never person-level rows. `pool.py --min-cell 20` masks counts
  from 1 to 19 and anything that would give them back (N3C's rule).

The uPCR-to-uACR conversion (Sumida et al., Ann Intern Med 2020, PMID 32658569) is a sensitivity
analysis only, off by default. Its coefficients came from a search-engine extract of the
paper's Table 2 and were checked against five reported figures. Please check them against the
paper before any use.

SNOMED CT inactivated 46177005 "End-stage renal disease" on 2026-06-01, so the outcome is built
from KRT records, never from the ESRD diagnosis
([findings/snomed-esrd-retirement-2026-11-16.md](findings/snomed-esrd-retirement-2026-11-16.md)).

## Status

- Graded: evidence map v1 (not estimable), simulation v1 (7/7), simulation v2 (4/7), NHANES v1
  (4/4, five of six cycles), power table.
- Filed: NHANES v2 (six cycles, code 0.2.9); simulation v3 (Q1-Q7, code 0.2.10). Next: a dry run
  of the transport test on simulated sites.
- Not done: any real health-system data; expert review.

## Formulas and their sources

KFRE 4-variable: risk = 1 - S0^exp(L), where

    L = -0.2201 (age/10 - 7.036) + 0.2467 (male - 0.5642) - 0.5567 (eGFR/5 - 7.222) + 0.4510 (ln uACR[mg/g] - 5.137)

and S0 = 0.9750 (2 y) / 0.9240 (5 y) North American, 0.9832 / 0.9365 elsewhere (Tangri et al.,
JAMA 2011 and JAMA 2016). eGFR: Inker et al., NEJM 2021 (CKD-EPI 2021); Levey et al., Ann Intern
Med 2009. Please check every formula against the primary papers before relying on it, and open
an issue if anything is wrong.

## Licence

Apache-2.0 (code). Text and findings CC BY 4.0.
