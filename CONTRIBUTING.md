# Contributing

This is early, unreleased work. Issues and corrections are welcome,
particularly from people who work with these organisms.

## The most useful thing you can report

**A wrong call.** If `mycoamr` says something about an isolate that you know
to be wrong, that is the most valuable report there is. Please include the
VCF record, the species, and what you expected. A wrong call that is
reported becomes a test; one that is not, stays wrong.

Gene naming is the likeliest source of such a bug. The same protein is
called Erg11, Cyp51, Cyp51A or a systematic feature name depending on the
annotator, the reference and the species, and resolving one of those to the
wrong gene attributes a resistance mechanism to the wrong place. If a name
your pipeline emits is not resolved, say which annotator and reference
produced it.

## Running the tests

```bash
python -m venv .venv && .venv/bin/pip install -e '.[dev]'
.venv/bin/python -m pytest tests/ -q
.venv/bin/python -m ruff check .
.venv/bin/python -m mypy src/mycoamr --ignore-missing-imports
```

All three should pass before and after your change. Tests that compare
against the real FungAMR release skip themselves unless it has been fetched
once; `python -c "from mycoamr.databases import fungamr; fungamr.fetch()"`
populates the cache.

## What this project tries to do

Two conventions matter more than style here.

**Say what is not known.** A caveat on a call, a refusal with a stated
reason, or a count of records that were skipped is preferred over a
confident answer that quietly rests on an assumption. `LOHReport` keeps
"not assessable" distinct from "no LOH found" for this reason, and
`Phase.wild_type_copy_remains` returns `None` rather than guessing.

**Ground a decision in the data, not in what a value looks like.** Several
bugs here came from reading a token's shape instead of its rows: a slash
that means "or" in one record and "and" in another, and a substring test for
"chr" that would have discarded `Cytochrome b`. If you are adding a rule
about identifiers, please count the rows it affects and put the figure in
the commit message.

Tests are expected to fail before a fix and pass after. A test that passes
against the bug it is meant to catch has happened here and is worth
guarding against — see `notes/source-findings.md` section 11.5.

## If you are adding or changing an analysis

Code contributions are ordinary pull requests. Analysis contributions are
not, because this project's results are pre-registered and a change made in
the wrong order destroys the claim rather than improving it.

Before you add, retune or re-scope an **endpoint**:

1. Read the "Before registering any further endpoint" checklist in
   `ANALYSIS_PLAN.md` and run its step 1 literally — grep
   `data/validation`, `notes` and `manuscript` for your exposure and your
   outcome. A prior analysis of the same two variables makes a
   pre-registration claim false no matter when the plan was written.
2. Check whether the cohort's own authors already published the
   association. Replication is worth doing and worth reporting, but it is
   a replication, not a finding of this project.
3. State in the plan entry what was already known about the association
   and from where, **before** stating the hypothesis.
4. Only then write the direction, the test and the power.

Two rules that are not negotiable, because the whole record depends on
them:

- **Do not promote a sensitivity to a primary endpoint after seeing which
  performed better.** If you want a different primary, register it for
  data that does not exist yet. v1.9 refuses exactly this and says why.
- **If you changed anything after the results existed, say so in that
  entry, with the date, rather than letting a version number imply you did
  not.** `ANALYSIS_DEVIATIONS.md` exists for this and is not a failure
  log; an honest deviation is worth more than a clean-looking plan.

An analysis whose registration cannot survive step 1 should be written up
as a replication or as explicitly descriptive and post hoc. There is no
penalty for that here: `examples/buffered_prevalence.py` is labelled post
hoc in its own docstring, report and JSON, and `ANALYSIS_PLAN.md` is
untouched by it.

Data that came from people is covered separately in
`docs/DATA_PROVENANCE_AND_ETHICS.md`. Read it before adding a cohort.

## Data sources and licensing

Resistance records come from FungAMR, which is **CC BY-NC-ND 4.0**. That
licence permits non-commercial use without modification; `mycoamr` fetches
the release at runtime rather than redistributing it, and does not alter
its records. Gene identifiers come from the Candida Genome Database. Please
cite both if you publish work using this package.
