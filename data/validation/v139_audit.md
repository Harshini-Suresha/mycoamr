# v1.39 is POSITIVE, and climatology turned out to be a weak comparator

Written 2026-12-28, immediately after the run, for the same reason as
v136_null_audit.md: the result went the way I hoped, so it gets audited.

## The registered result, which stands

    mean BSS 0.9748, 95% CI [0.9682, 0.9797], positive in 28 of 28
    criterion 1: CI lower bound above 0   met
    criterion 2: BSS > 0 in >= 24 of 28   met   (28 of 28)

Scored exactly as registered in ANALYSIS_PLAN.md v1.39, which was committed
before the scorer was pointed at a single isolate.

## Why 0.9748 should not be quoted as a headline

A skill score of 0.97 says the posterior's Brier is 2.5% of climatology's.
That is not evidence of a remarkable model. It is evidence that climatology
is easy to beat when the predictor may look at read counts and climatology
may not.

A deliberately crude control makes this concrete. A rule with no model at
all -- classify on allele fraction at 0.2 and 0.8, then emit a flat 0.9 on
the chosen class and 0.05 on the others -- scores:

    crude AF rule: mean BSS +0.9185, beating climatology in 28 of 28

So the registered criteria are passed comfortably by a rule nobody would
call a contribution. v1.39 fixed v1.36's specific hole -- an
information-free constant now fails by construction, and that part worked --
but it replaced it with a comparator that any data-aware rule clears.

## The comparison that does carry weight

Against that crude rule rather than against climatology:

    posterior minus AF rule: mean +0.0563, posterior ahead in 27 of 28

That is a real margin against a genuinely harder baseline, and it is the
number worth defending. It says the probabilistic treatment of read counts
buys something beyond thresholding them.

## What this is not

This audit was computed **after** seeing v1.39's result, so the AF-rule
comparison is exploratory, not confirmed. It cannot be written up as though
it had been registered: I already know the answer, and a threshold chosen now
would be chosen knowing it. Nothing here is added to v1.39's verdict, which
remains what its registration says.

The confirmatory version must run on isolates whose posteriors have not been
looked at. The v1.38 C. tropicalis cohort is the obvious candidate: different
species, different study, currently still being called, and untouched by this
analysis. That endpoint should be registered with the AF rule fixed as the
comparator before those calls are complete.
