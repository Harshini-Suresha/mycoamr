# What v1.36's POSITIVE does and does not establish

Written 2026-12-28, immediately after the verdict, because a result that goes
the way you hoped is the one that most needs auditing.

## The measured numbers

    n = 28
    gt_agreement   0.9532 - 0.9900   SD 0.00758
    map_agreement  0.9751 - 0.9966   SD 0.00373
    correlation    r = +0.016
    slope          0.0079, 95% CI [-0.2054, 0.0860], null = 1

The slope is near zero because the correlation is near zero, not merely
because of range restriction: slope = r x SD(map)/SD(gt) = 0.016 x 0.492.
Both factors are real, and the correlation is doing most of the work.

## Two negative controls, run through the registered criteria

1. **A method that copies the hard caller.** map == gt by construction, so
   the slope is exactly 1 and criterion 1 fails. The null is therefore NOT
   vacuous: the obvious do-nothing baseline is rejected by it.

2. **A method that ignores the data entirely** and emits one constant answer.
   Its agreement has no variance, so the slope is exactly 0, criterion 1
   passes, and at the observed mean agreement of 0.9941 it beats the hard
   caller on 28 of 28 isolates, so criterion 2 passes too. **This predictor
   carries no information and passes the registered test.**

## What follows

v1.36 establishes that the posterior's accuracy does not track isolate
difficulty, and that it is not simply the hard caller relabelled. That is a
real finding and it is the one registered.

It does NOT establish that the posterior is accurate in any absolute sense,
because an information-free constant clears both criteria. The null problem is
therefore improved but not solved: the test discriminates against one
degenerate baseline and not against another.

The honest fix is a calibration endpoint, not a better slope: a test the
constant predictor fails by construction, for instance requiring that the
posterior's claimed probabilities track observed frequencies (a proper scoring
rule such as Brier or log loss against the hard caller's, where a constant is
maximally penalised on the isolates it gets wrong). That must be registered
before it is run, and no part of v1.36 may be restated in light of it.

Nothing here changes v1.36's verdict or its thresholds. It records the
boundary of the claim so the manuscript does not overstate it.
