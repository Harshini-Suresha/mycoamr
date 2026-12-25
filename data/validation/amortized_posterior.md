# Amortized neural posterior over copy number: NOT EVALUABLE, and why that is informative

**Registered as ANALYSIS_PLAN.md v1.29 before the model was built.** Ran on a
Kaggle **Tesla T4** (torch 2.11.0+cu130, CUDA available), 1,500,000 training rows,
200,000 each validation and test, seed tags `20261226:npe:*` disjoint from
v1.26's. Raw report in `amortized_posterior.json`.

## Verdict: NOT EVALUABLE

The registration fixed a guard: the run is not evaluable unless training loss
falls to below 0.60 of its starting value. It fell to **0.891**.

```
epoch  1  train 2.7396  val 2.4710
epoch  2  train 2.4569  val 2.4573
...
epoch 12  train 2.4414  val 2.4458
```

**The threshold was not moved and the run was not repeated with a looser one.**
That is the whole point of fixing it in advance, and this is exactly the
situation the fixing was for.

## Why the guard fired, diagnosed after the fact

The network trained correctly. Validation loss fell, tracked training loss, and
flattened at epoch 2 without diverging or overfitting. Nothing went wrong
mechanically.

What went wrong is the **criterion**. The guard was carried over from v1.26,
where the task was binary classification with copy number supplied -- a
learnable problem where a 40% loss reduction is a reasonable sign of fitting.
Here the task is a 42-way classification over (copy number, alt copies) from read
counts alone, and **many of those states are not distinguishable in principle**.
(2,1), (4,2), (6,3) and (8,4) all produce an expected alternate fraction of 0.5;
no amount of training separates them, because the data does not contain the
information. The Bayes-optimal loss for this task is therefore high, the network
reached it almost immediately, and a 40% drop was never available to any model.

So the guard was meant to catch "the model failed to train" and in fact caught
"the task has high irreducible entropy". Those are different conditions and this
criterion cannot tell them apart. **That is a flaw in the registration, not in
the result**, and it is recorded here rather than quietly patched.

## What this does and does not establish

**It does establish that the GPU path works.** A Tesla T4 was allocated, CUDA was
available, the vendored package imported, 1.5M rows were generated and twelve
epochs trained. Whatever else is true, "can this project run on a GPU at all" is
now answered yes, having previously been answered from reasoning alone.

**It does not answer the registered question.** Whether an amortized posterior is
better calibrated than the analytic one with copy number unknown is still
unknown. No ECE comparison was computed, because the guard fired before the
comparison was reached. Reporting a comparison now, by rerunning without the
guard, would be the manufactured positive the registration exists to prevent.

**It is weak evidence for the analytic model, in one narrow sense.** The reason
the task is hard is that the joint state is genuinely unidentifiable from read
counts -- which is the reason the library reports a posterior distribution over
states rather than a point estimate. The observation is consistent with that
design choice. It is not a test of it, and it is not scored as one.

## What a corrected version would need

A fresh registration, fresh seeds (not `20261226:npe:*` either), and a guard that
distinguishes the two conditions the present one conflates -- for instance by
first computing the entropy of the Bayes-optimal predictor on the same generator
and requiring the trained loss to come within a fixed distance of *that*, rather
than of its own starting point. That is a different registered arm and must not
be run as a continuation of this one.
