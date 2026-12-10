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

## Data sources and licensing

Resistance records come from FungAMR, which is **CC BY-NC-ND 4.0**. That
licence permits non-commercial use without modification; `mycoamr` fetches
the release at runtime rather than redistributing it, and does not alter
its records. Gene identifiers come from the Candida Genome Database. Please
cite both if you publish work using this package.
