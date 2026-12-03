# Protocol addendum 6 (2026-12-03): how corrected magnitudes are reported, after simulation v3

Made with AI agents (Claude) working in the name of MV2 of Munim, Inc. No human expert has
reviewed it. Text CC BY 4.0. Information only, not medical advice.

Written **before any real health-system data have been touched**. Addenda 1-5 and every
pre-registration are unchanged. This note adds to addendum 5, section A. It is triggered by
[sim3-results-2026-12-03.md](sim3-results-2026-12-03.md), where 7 of 7 predictions held.

## A. The correction is cleared for use

Addendum 5 A.3 required sim3 to restore coverage to 0.85-0.99 at theta = 0.69 and 0.30, and
at twice the baseline risk. It did, for both estimators (Q1-Q5). From now on, real-data
magnitudes of theta are reported after the addendum 5 A.2 correction (per-fit parametric
calibration, 200 replicates, using the site's own testing rates, risk, death risk, follow-up
and size). The uncorrected interval stays the primary test of sign, as before.

## B. A range over the hidden-risk spread g

sim3 Q6 showed that the correction depends on g, the spread of kidney risk the equation does
not capture, and that g cannot be identified from testing data. So every corrected magnitude
is reported at three calibration values:

- g = 0.8 (the sim2/sim3 setting): the headline corrected estimate;
- g = 0.5 and g = 1.2: sensitivity values.

The reported interval is the union of the three corrected 95% intervals. If the three point
estimates differ by more than the width of the g = 0.8 interval, the summary says the
magnitude is **g-dependent** and gives the range rather than one number. These values are
fixed now and will not be tuned after seeing data.

## C. Death tied to hidden risk

sim3 Q7 showed that the correction does not repair a death process tied to the same hidden
risk: corrected within-system coverage was 0.61. Every real-data magnitude therefore carries
this sentence: "If death before kidney failure is also tied to risk the equation misses, this
magnitude is still too small." The site's observed 5-year death risk among the tested is
reported next to it. The sign test is unaffected, because this bias is also toward zero.

## D. Transport (addendum 4)

T1 and T2 are graded on the uncorrected theta and on the g = 0.8 corrected theta, as addendum
5 A.4 says. The g = 0.5 and g = 1.2 versions are reported descriptively, without a grade.
