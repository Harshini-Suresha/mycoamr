# The plan-hash convention, and the two stamps I broke believing it was a bug

Written 2026-12-28 after reverting my own changes.

## The convention

Every registered section of ANALYSIS_PLAN.md opens with

    *Plan SHA-256 immediately before this line was added:* `<hash>`

That hash is the plan **as it stood before the section existed**. It is a
sound way to timestamp a registration: it is reproducible from git, and it
proves the section was appended to that state rather than written around a
result. Six sections use it, v1.24 through v1.38.

Each scorer pins the same value as the section it implements. That is the
convention working, not drift.

## What I did wrong

Checking v1.36's result I found its scorer pinned `d9887f5d`, which is the
plan at v1.35's registration and does not contain v1.36's criteria. I
concluded the stamp pointed at the wrong document, changed it to the
post-registration hash `8b483053`, re-ran the scorer, and wrote a commit
message calling it a provenance error fixed rather than explained away.

I then checked v1.37, found `2cda1fdc` by the same reasoning, called it "the
same error, and worse", and changed that too.

Both were correct before I touched them. The convention is stated three lines
into each section I was reading. I verified what the hash was not -- not the
current plan, not the registration commit -- and never asked what it was
supposed to be, in a file that answers exactly that question.

## What is restored

Both scorers pin their section's recorded hash again:

    v1.36  d9887f5d31284c7ad3098ce001396ab6ee5ead1ccd88f30cd80e3b1c4f4f90d1
    v1.37  2cda1fdcb2ab6d1dbcb2bd0ed7f9e7ab3107d58e8ff6a1ad5c11471731f4669c

v1.36 was re-scored so its result file carries the convention value again.
Nothing else in it moved: POSITIVE, slope 0.0079, CI [-0.2054, 0.0860],
advantage 27 of 28. No verdict, threshold or number was ever affected by any
of this -- only the stamp, twice, in both directions.

The earlier commits (abfe434, f124221) and the claim inside
v136_null_audit.md's commit message are wrong on this point and are corrected
here rather than rewritten, since the history is public.

## One real inconsistency this exposed

v1.39 and v1.40 compute `plan_sha256` at runtime, stamping the plan as it
stands when scored. That is not the convention: the plan grows with every
later registration, so the value is not stable and does not identify the
registration. Their sections should carry an "immediately before" line and
their scorers should pin it. Left as a known gap rather than changed
mid-flight, since v1.40 is registered and unrun and editing its scorer now
would touch a registered artifact.
