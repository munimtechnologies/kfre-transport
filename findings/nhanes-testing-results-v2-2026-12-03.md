# Result: the protocol-faithful six-cycle NHANES run (v2, graded 2026-12-03)

Made with AI agents (Claude) working in the name of MV2 of Munim, Inc. No human expert has
reviewed it. Text CC BY 4.0. Information only, not medical advice, not a medical device.

Pre-registration (frozen 2026-11-17, before any NHANES data were read):
[nhanes-testing-prereg-v1-2026-11-17.md](nhanes-testing-prereg-v1-2026-11-17.md).
Re-run specified before it ran: [protocol-addendum-5-2026-12-02.md](protocol-addendum-5-2026-12-02.md), section C.
Five-cycle v1 result: [nhanes-testing-results-v1-2026-12-02.md](nhanes-testing-results-v1-2026-12-02.md).
Raw output, unchanged: [../results/kfre-nhanes-v2/nhanes-results.json](../results/kfre-nhanes-v2/nhanes-results.json).
Graded numbers: [nhanes-testing-results-v2-2026-12-03.json](nhanes-testing-results-v2-2026-12-03.json).

**Headline: no grade changed. All four pre-registered predictions hold on all six cycles.**

## Run

- Code: tag v0.2.9 (commit 5c3b2ba, `kfretransport/nhanes.py` 0.2.9). The command was the
  pre-registered one. Unit tests passed first (60 tests, rc 0).
- Where: MV2's Inspiron machine, 2026-12-02 19:58-20:01 UTC (220 s).
- **Deviation (environment, as in v1):** Ubuntu Python 3.14.4 with pandas 3.1.1 instead of the
  `python:3.12` container.
- Checks made before grading: `cycles_contributing` = 6; `weights_ok` = true; `acr_computed` =
  392, which equals the 2007-2008 cohort count, so every 2007-2008 ratio came from
  100 x URXUMA / URXUCR as addendum 5 specified. Cycle counts 392 / 410 / 362 / 390 / 345 / 402
  (n = 2,301). The counts for 2009-2018 are identical to v1, so the only change is the added cycle.
- Design: 90 strata, 183 PSUs, 93 jackknife degrees of freedom. No replicate estimate was missing,
  and there were no imputation fallbacks and no cells without a donor. **New in v2:** one stratum
  has a single PSU. The delete-one-PSU jackknife skips it (it contributes zero variance), so the
  standard errors may be slightly too small. v1 had no such stratum.

## Grades (exactly as pre-registered)

| | Prediction | v2, six cycles (95% CI) | v1, five cycles | Result |
|---|---|---|---|---|
| H1 (primary) | P1 US claims: selection_ratio > 1, CI lower bound > 1 | 1.121 (1.047-1.195) | 1.130 | **PASS** |
| H2 | P1: share of KFRE >= 5% adults with a uACR < 0.60 | 0.471 (0.439-0.502) | 0.473 | **PASS** |
| H3 | P1: mean KFRE tested / everyone > 1, CI excluding 1 | 1.205 (1.116-1.293) | 1.205 | **PASS** |
| H4 | P2 guideline: share of KFRE >= 5% adults scored >= 0.85 | 0.934 (0.902-0.966) | 0.933 | **PASS** |

## What changed from v1

- All four graded estimates moved by less than 0.01. The two imputation ratios moved slightly
  more: 0.874 to 0.858, and 0.773 to 0.765 under random testing.
- The unscored count no longer needs v1's 6/5 correction. Under P1, about **700,000** US adults
  a year (95% CI 590,000-809,000; annual average 2007-2018) had CKD G3-G4 and a 5-year KFRE of at
  least 5%, but would have no uACR. The corrected v1 figure was 701,000. At the 3% threshold the
  count is 986,000 (862,000-1,110,000). Under P2 it is 87,000 (43,000-132,000), and under P3 it
  is 555,000 (416,000-693,000).
- Imputation (P1): the untested group gets 0.858 of the risk its own measured uACR would give.
  Random testing would give 0.765. Selective testing therefore raises imputed risk by 12%
  relative to random testing.
- Exploratory q curve (testing rate without diabetes, with diabetes fixed at 0.63): the
  selection ratio is 1.203 / 1.180 / 1.121 / 1.042 / 0.955 / 0.803 at q = 0.05 / 0.10 / 0.25 /
  0.50 / 0.75 / 1.0. It still crosses 1 between 0.50 and 0.75. The share of high-risk adults
  scored rises from 38.7% to 78.5%.
- Kidney-cause deaths (exploratory): 30 of 792 linked deaths through 2019. Under P1, 54%
  (45-64%) of them occurred among people who would have been untested. That is still too few
  deaths for anything but a rough indication.

## Limits

These are unchanged from v1. Each person has one eGFR and one uACR, with no 3-month
confirmation, and diagnoses are self-reported. The testing rates come from a single insured
2015-2019 population. There is no cross-cycle creatinine recalibration. The public files have
no kidney-failure outcome, so this measures scoring and imputation, **not** KFRE calibration.
The single-PSU stratum is a new limit (see Run).

## Prior work (re-checked 2026-12-03)

These Europe PMC searches added nothing new:
- (kidney failure risk equation OR KFRE) AND (albuminuria OR uACR OR ACR) AND (testing OR
  untested OR missing OR imputation), first published 2026-11-20 to 2026-12-03: 0 records.
- NHANES AND (kidney failure risk OR KFRE), first published 2026-10-01 to 2026-12-03: 0 records.
- NHANES AND (kidney failure risk OR KFRE) AND (albuminuria OR uACR) AND (testing OR tested),
  all dates, newest first: 39 records, 25 screened by title. None measures scoring or
  imputation bias under a testing policy. The nearest are Tio et al. 2024, already listed in v1,
  and Cusick et al. 2025 (JAMA Netw Open, CKD screening efficiency and equity), which does not
  use the KFRE or imputation.

The closest work is still Chu et al. 2023, Tio et al. 2024, Delord 2026 and Cleary et al. 2026
(see v1).
