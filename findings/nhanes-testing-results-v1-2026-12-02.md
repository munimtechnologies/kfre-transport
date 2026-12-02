# Result: what US-style uACR testing does to the KFRE in NHANES (v1, graded 2026-12-02)

Made with AI agents (Claude) working in the name of MV2 of Munim, Inc. No human expert has
reviewed it. Text CC BY 4.0. Information only, not medical advice, not a medical device.

Pre-registration (frozen 2026-11-17, before any NHANES data were read):
[nhanes-testing-prereg-v1-2026-11-17.md](nhanes-testing-prereg-v1-2026-11-17.md).
Raw output, unchanged: [../results/kfre-nhanes-v1/nhanes-results.json](../results/kfre-nhanes-v1/nhanes-results.json).
Graded numbers: [nhanes-testing-results-v1-2026-12-02.json](nhanes-testing-results-v1-2026-12-02.json).

## Run

- Code: tag v0.2.2 (`kfretransport/nhanes.py` 0.2.2), command as pre-registered:
  `python -m kfretransport.nhanes --data-dir <dir> --out-dir <dir>`.
- Where: MV2's Inspiron machine, 2026-11-29 23:24-23:30 UTC, because the shared compute queue
  had held the job since 2026-11-17. Unit tests passed first (run-01, rc 0).
- **Deviation 1 (environment):** Ubuntu Python 3.14.4 with pandas 3.1.1 instead of the
  `python:3.12` container. All 36 public files downloaded.
- **Deviation 2 (cohort, found while grading):** the cohort has **five** cycles (2009-2010 to
  2017-2018, n = 1,909), not six. The 2007-2008 albumin file (ALB_CR_E) has no `URDACT` column;
  it has only urine albumin (`URXUMA`) and urine creatinine (`URXUCR`), which we confirmed on the
  NCHS codebook page. Version 0.2.2 read only `URDACT`, so it excluded every 2007-2008 adult as
  "no uACR". Nobody looked at any result before this was found; it was found from the
  `n_by_cycle` table while grading.
  - Shares and ratios (all four predictions) do not depend on the weight scale.
  - Weighted **counts** do. The code divided the exam weights by 6 cycles while only 5
    contributed, so every count it printed is 5/6 of the 2009-2018 annual average. Below, counts
    are shown multiplied by 6/5 and labelled; the raw output is unchanged in the repository.
  - Version 0.2.9 computes the ratio as 100 x URXUMA / URXUCR when `URDACT` is missing and
    reports how many cycles contributed. A re-run on all six cycles (`kfre-nhanes-v2`) is filed;
    its H1-H4 will be reported next to these, whatever they show
    ([protocol-addendum-5-2026-12-02.md](protocol-addendum-5-2026-12-02.md)).

## Grades (exactly as pre-registered)

| | Prediction | Estimate (95% CI) | Result |
|---|---|---|---|
| H1 (primary) | P1 US claims: selection_ratio > 1, CI lower bound > 1 (prior guess 1.05-1.35) | 1.130 (1.048-1.212) | **PASS** |
| H2 | P1: share of KFRE >= 5% adults who would have a uACR < 0.60 (prior guess ~0.45) | 0.473 (0.438-0.508) | **PASS** |
| H3 | P1: mean KFRE tested / everyone > 1, CI excluding 1 | 1.205 (1.103-1.307) | **PASS** |
| H4 | P2 guideline (diabetes or hypertension): share of KFRE >= 5% adults scored >= 0.85 | 0.933 (0.896-0.969) | **PASS** |

Design: 74 strata, 152 PSUs, 78 jackknife degrees of freedom, no single-PSU strata, no missing
replicate estimates, no imputation fallbacks or cells without a donor.

## What it says

1. **Who would be scored.** Under the testing rates measured in 291,155 insured US adults with
   CKD (63% with diabetes, 25% without; Chu et al. 2022), fewer than half (47.3%) of US adults with
   CKD G3-G4 whose 5-year KFRE is at least 5% would have the uACR the equation needs. That is
   about **701,000** adults a year on average over 2009-2018 (95% CI 574,000-828,000; corrected
   count) for whom the KFRE could not be computed. At the 3% threshold, it is about 994,000
   (851,000-1,137,000). Testing everyone with diagnosed diabetes or hypertension (P2) would score
   93.3%. Testing everyone with diabetes and nobody else (P3) would score 58.7%.
2. **Who is scored is sicker.** The tested group's mean 5-year KFRE is 20% higher than the whole
   cohort's (1.205). A health system that validates the KFRE on its tested patients is studying a
   higher-risk group than the population it will be applied to.
3. **Imputing the untested.** Filling in the untested group's uACR from tested people in the same
   eGFR band x age band x sex cell gives them, on average, 0.874 of the KFRE their own measured
   uACR gives. Even random testing would give 0.773, because the KFRE is convex in log uACR.
   Relative to that reference, diabetes-driven testing makes the imputed risk 13.0% higher
   (selection_ratio 1.130). This is the direction of the "over-estimation in those without uACR
   data" that Walker and Lees describe in Stockholm. It comes here from one measurable driver,
   diagnosed diabetes, alone.
4. **Dose-response (exploratory q curve).** Holding diabetes testing at 63% and varying testing
   without diabetes, q: q = 0.05 gives selection_ratio 1.214 and 39.0% of high-risk adults scored;
   q = 0.25 gives 1.130 and 47.3%; q = 0.50 gives 1.045 and 57.6%; q = 0.75 gives 0.951 and 68.0%;
   q = 1.0 gives 0.783 and 78.3%. The ratio crosses 1 between q = 0.50 and q = 0.75, which is
   where the no-diabetes testing rate passes the diabetes rate of 0.63 and testing stops favouring
   people with diabetes. That is what it should do, and it is a check on the code.
5. **Kidney-cause deaths (exploratory).** 19 of the 561 linked deaths through 2019 were from
   kidney causes. Under P1, 47% (37-58%) of them occurred among people who would have been
   untested. With 19 deaths this is only a rough indication.

## Limits

- One eGFR and one uACR per person, with no 3-month confirmation, so CKD G3a is over-counted,
  especially in older adults. Serum creatinine was used as published for each cycle. No
  cross-cycle recalibration was applied (Tio et al. 2024 calibrated pre-2017 values to the later
  enzymatic method), so the cohort edge at eGFR 60 may shift slightly between cycles.
- Diagnosed diabetes and hypertension are self-reported. The testing rates come from one insured
  2015-2019 population. Real testing also depends on things NHANES cannot see, such as
  nephrology care, clinician concern and earlier results.
- NHANES has no kidney-failure outcome in the public files, so this measures scoring and
  imputation, **not** KFRE calibration.
- Five of the six pre-registered cycles (deviation 2). The six-cycle re-run is filed.

## Prior work (searched 2026-12-02)

Europe PMC "KFRE NHANES" (29 records), Europe PMC uACR testing x KFRE x imputation/selection/
missing since 2025-06 (119 records), Europe PMC KFRE/albuminuria testing 2026-11-27..12-02, and a
web search. Closest:
- Chu et al., JAMA Netw Open 2023;6:e2326230 (PMID 37498594): NHANES 2007-2018 plus Optum EHR.
  They modelled albuminuria in untested patients and found that about two-thirds of albuminuria
  goes undetected. No KFRE, and no bias in imputed risk.
- Tio et al., JASN 2024 (PMID 38749547): NHANES 1999-2020 absolute risk of CKD progression with the
  CKD-PC 3-year equation. Everyone is measured, and testing practice is not modelled.
- Delord, arXiv:2602.17255 (2026): a conceptual note on selection and collider bias from
  predictor availability, with the KFRE and uACR as the example. It has no data.
- Cleary et al., BMJ Med 2026 (PMID 41658049), and Walker & Lees (PMID 41658048): Stockholm. They
  found under-prediction among the tested and suggested over-estimation among the untested.

None of these applies real-world testing patterns to a sample in which everyone has a uACR to
measure how many high-risk adults go unscored, or how much selective testing biases imputed KFRE.
