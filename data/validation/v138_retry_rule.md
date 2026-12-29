# v1.38, attempt 2: the 23 isolates ENA truncated

Registered 2026-12-28, **before the retry kernel is built or run**, and before
any call from these 23 isolates has been seen.

## What happened

Eight of v1.38's ten batches reported COMPLETE. Between them they should have
produced 96 isolates; they produced 73. Batches 2, 7 and 8 are whole at 12 of
12. Batch 1 lost one. Batches 3, 4, 5 and 6 lost 3, 4, 9 and 6.

Batch 5's log gives the cause without ambiguity: **38 instances of `curl` exit
18**, a transfer closed by the far end before the file was complete. This is
the same EBI/ENA flakiness that cost v1.36 twelve attempts over 75 minutes on
SRR11235432 before that isolate was fetched from NCBI SRA instead.

A Kaggle kernel reporting COMPLETE means the notebook finished, not that it
produced what it was asked for. The shortfall was found by counting isolates
per accession, not by reading the status.

## Why a retry is permitted here, stated rather than assumed

v1.38's registration says: *"Any run whose calling fails is reported as a
failure with its reason and is not replaced."*

That clause governs **calling**. These 23 runs were never called. No read
reached the aligner; the failure is in transport, upstream of the pipeline
entirely. Nothing is being replaced: the accessions are the ones written to
`data/fan2023/v138_cohort.tsv` before any read was fetched, and not one is
substituted, dropped or swapped.

The reasoning mirrors the amendment already registered for v1.36, and is
restated here rather than borrowed, because that amendment names one
accession and extending it silently to 23 others would be exactly the loose
reading it was written to refuse:

* the accessions are unchanged, as the pre-registered cohort file fixes them;
* ENA and SRA serve the same submitted reads, so this is a mirror and not a
  different dataset;
* alignment, calling, filtering, the reference and the registered model are
  untouched;
* **the change cannot bias the result, because the failure was a transport
  error.** There is no number here to steer towards. A truncated download
  yields no isolate, not a favourable one;
* no call from any of these 23 has been seen by anyone, so there is nothing to
  steer towards even in principle.

## What is NOT permitted, and is not being done

Downsampling, relaxing a depth or quality filter, substituting a different
isolate, extending the cohort, or re-running any isolate whose calls have
already been seen. The 73 already in hand are untouched by this and will not
be recalled.

## The 23 accessions

SRR12823723 SRR23915309 SRR23915310 SRR23915325 SRR23915367 SRR23915376
SRR23915383 SRR23915387 SRR23915392 SRR23915401 SRR23915425 SRR23915426
SRR23915427 SRR23915435 SRR23915439 SRR23915440 SRR23915444 SRR23915445
SRR23915447 SRR23915454 SRR23915458 SRR23915464 SRR23915467

## This is attempt 2 of 2

Whatever this attempt does not recover is reported as a failure with its
reason and is **not** replaced, exactly as the registration requires. Batches
9 and 10 are still running and are not part of this retry; any shortfall they
leave is governed by this same rule and gets no third attempt.

## Amendment, 2026-12-28 20:52Z: batch 10 reported, adding one accession

Batch 10 finished after this rule was registered and returned 10 of its 11
isolates. The straggler is **SRR23915671**.

It is added to SRA retry kernel 2, which had not been pushed when this was
written, so it joins the existing attempt rather than needing one of its own.
This is the case the rule above already anticipated: *"Batches 9 and 10 are
still running and are not part of this retry; any shortfall they leave is
governed by this same rule and gets no third attempt."*

Nothing else changes. SRR23915671 is an accession the pre-registered cohort
file already fixes, it was never called, and it is still attempt 2 of 2 for
that isolate. Batch 9 is still running; if it leaves a shortfall it is
governed by the same clause.

## Amendment, 2026-12-29 01:36Z: batch 9 was cancelled, adding six accessions

Registered **before the batch 9 retry kernel is built or run**, and before any
call from these six isolates has been seen.

Batch 9's status is `CANCEL_ACKNOWLEDGED`: it was cancelled, not completed. Its
log ends at **41,144 seconds, 11.42 hours**, against Kaggle's 12-hour
per-session ceiling, having reached `[11/12]`. It was killed by the clock.

**A correction to what was first concluded.** Batch 9 was initially recorded as
contributing nothing, because `data/v138/calling/batch_9` had never been
pulled; the status was read instead of the output. The kernel had in fact
produced **6 of its 12 isolates** before it died:

    SRR23915568 SRR23915580 SRR23915604 SRR23915615 SRR23915616 SRR23915620

These are now pulled and gzip-tested, and v1.38 stands at **89 of 119**, not
the 83 previously reported. This is the same mistake the rule above already
warns about -- *"A Kaggle kernel reporting COMPLETE means the notebook
finished, not that it produced what it was asked for"* -- in its mirror image:
a kernel that did not report COMPLETE still produced usable output.

The cause of the shortfall is the one already on record. The log carries
`curl: (7) Failed to connect to ftp.sra.ebi.ac.uk` three times in succession
and `curl: (18) transfer closed with 98905685 bytes remaining to read`, eight
instances of exit 18 in all, ending in

    RuntimeError: could not fetch a valid
    https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR239/024/SRR23915624/SRR23915624_2.fastq.gz

So the time was spent on ENA retries, and the ceiling was reached because of
them. The failure is transport, upstream of calling, exactly as for the 23.

### The six accessions

SRR23915582 SRR23915592 SRR23915594 SRR23915624 SRR23915627 SRR23915631

They are derived, not transcribed: the `resolved_run` column of
`data/fan2023/v138_cohort_resolved.tsv` less what is in hand, less the 24
already in the retry list. 89 + 24 + 6 = 119.

### Why this is attempt 2, not a third

The rule above anticipated this case in terms: *"Batches 9 and 10 are still
running and are not part of this retry; any shortfall they leave is governed
by this same rule and gets no third attempt."* These six have had one attempt,
the cancelled batch 9. This is their second and last. Whatever it does not
recover is reported as a failure with its reason and is not replaced.

They go in a **third retry kernel of their own** rather than being folded into
the two already built. Those carry 12 isolates each and are not yet pushed, so
folding six in would mean 15 apiece -- and batch 9 has just demonstrated that
12 isolates plus ENA retries can exceed the 12-hour ceiling. Splitting is a
scheduling decision with no bearing on any number.

The fetch uses the pinned NCBI SRA toolkit, as the other two retry kernels do,
for the reason already registered: ENA and SRA serve the same submitted reads,
so this is a mirror and not a different dataset.

### Unchanged

The 89 isolates in hand are untouched and will not be recalled. No
downsampling, no relaxed filter, no substituted or added isolate. The six
recovered from batch 9 are kept as they are; they were called by the
registered pipeline before the kernel was cancelled, and a cancellation does
not invalidate calls already written.
