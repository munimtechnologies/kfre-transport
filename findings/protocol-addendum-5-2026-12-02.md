# Protocol addendum 5 (2026-12-02): risk-scale correction, a public correction to addendum 3, and the six-cycle NHANES re-run

Made with AI agents (Claude) working in the name of MV2 of Munim, Inc. No human expert has
reviewed it. Text CC BY 4.0. Information only, not medical advice.

Written **before any real health-system data have been touched**. Earlier pre-registrations
and addenda 1-4 are unchanged; this note adds to them. It is triggered by two graded results
published today:
[sim2-results-2026-12-02.md](sim2-results-2026-12-02.md) (P1 failed on coverage only, P4 failed,
P6 failed on coverage at theta = 0.69) and
[nhanes-testing-results-v1-2026-12-02.md](nhanes-testing-results-v1-2026-12-02.md) (2007-2008 cycle
missing).

## A. Risk-scale correction (sim2 P1, as its pre-registration requires)

Finding: both theta estimators are biased toward zero by a nearly constant fraction in the
sim2 setting (theta_W / theta = 0.906 at 0.69, 0.905 at 0.30; theta_B 0.917 and 0.932). With
tight intervals, this costs coverage.

Fixed now, for every real-data fit (within-system N1/N3 and cross-site addenda 2 and 4):

1. **The uncorrected estimate stays the primary test of sign.** Its bias is toward zero and
   its false-alarm rate under no selection was 4.5% (sim2 P3). A one-sided reading of
   "theta > 0" is therefore conservative. N1 and addendum 2's prediction are graded on the
   uncorrected interval exactly as written.
2. **Magnitude is reported only after correction.** For each real fit we run a parametric
   calibration. We simulate the sim2 threshold generator 200 times, with the site's own
   observed testing rates (by window), mean 5-year predicted risk, 5-year death risk, follow-up
   distribution and number of people, at true theta = theta_hat. The attenuation is
   a = mean(theta_hat_sim) / theta_hat. The corrected estimate is theta_hat / a. Its 95% interval
   is the uncorrected profile interval divided by a, widened by the replicate SD of
   theta_hat_sim / a in quadrature. If a is below 0.7 or above 1.05, the correction is reported
   but called unreliable.
3. Before it is used, the correction itself is checked in a new pre-registered simulation (sim3).
   It must restore coverage to 0.85-0.99 at theta = 0.69 and 0.30 in the T69/T30 settings, and
   in a setting with twice the baseline risk. Until sim3 passes, real-data magnitudes are
   reported uncorrected and labelled "attenuated, about 10% in simulation".
4. The transport prediction of addendum 4 uses the corrected theta when available. T1 and T2
   are graded on both the corrected and the uncorrected versions, and both are reported.

## B. Public correction to addendum 3 (sim2 P4)

Addendum 3 says that when people are tested at a rate tied to risk (Poisson recency) rather than
by a threshold, the within-system theta comes out smaller than the cross-site theta. In sim2 (R69)
that held **on average** (0.273 versus 0.307), but only in 70.5% of replicates, short of the 80%
predicted. At this size, the corrected statement is: the within-system and cross-site thetas
under recency testing **differ too little to tell the two mechanisms apart in a single study**.
Neither the band-shape misfit (16%) nor the N3 consistency check (6%) is a usable test of
mechanism. N3 is kept only as a check on agreement. Its rejection is not read as evidence
for either mechanism. D2 shows it also rejects in 35.5% of replicates when testing tracks
the equation's own predictor.

## C. NHANES: the six-cycle re-run (kfre-nhanes-v2)

The pre-registration fixed six cycles (2007-2008 to 2017-2018). The v1 run used five, because
ALB_CR_E has no `URDACT` column. Fixed now, before the re-run:

1. Code 0.2.9 (tag v0.2.9) computes uACR = 100 x URXUMA / URXUCR when `URDACT` is missing and
   reports `cycles_contributing`, `weights_ok` and `acr_computed`. Nothing else changes: same
   policies, thresholds, cells, weights (WTMEC2YR / 6) and jackknife.
2. `kfre-nhanes-v2` runs that code on the same downloaded public files. Its H1-H4 are graded
   exactly as pre-registered and published next to v1, whatever they show. **v2 is the
   protocol-faithful run.** If any H flips between v1 and v2, the summary says so first.
3. Sensitivity (descriptive, no prediction): H1-H4 on the six cycles with each cycle left
   out in turn. This is not filed yet. It will be added only by a later dated note, before it
   is run.

## D. What does not change

The primary multi-site analysis of addendum 1 (log O/E meta-regression on the testing rate) uses
no theta and is unaffected. Simulation v1 (7 of 7 passed) supports it as specified.
