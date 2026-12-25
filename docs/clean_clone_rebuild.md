# Clean-clone rebuild — 2026-12-25

Run before drafting, to check that the project reproduces for someone who is
not us. A shallow single-branch clone of `main` at `6b946a9` into a scratch
directory, a fresh virtual environment, and the documented install.

## What passed

| step | result |
|---|---|
| clone | 1,921 files, 641 MB |
| `pip install ".[dev,stats]"` | clean, exit 0 |
| `examples/atlas_provenance.py --check` | **18 claims, 43 artifacts, no gaps** — every claimed artifact exists and is tracked |
| test suite | 1,302 passed, 5 skipped |

The provenance gate is the important one. It hashes committed bytes, so it
fails if any artifact a manuscript claim depends on is missing, untracked, or
only reproducible from a working tree. It passes from a clean clone.

## What the rebuild found

**The clean clone ran seven fewer tests than the working tree** — 1,302 against
1,309, with two extra skips. Both turned out to be real and both had been
invisible.

**1. `pyyaml` was declared nowhere.** `tests/test_workflow_yaml.py` parses the
Snakemake workflow and skips without it. It passed locally only because some
other package had pulled PyYAML into the environment by accident. Added to the
`dev` extra.

**2. `pysam` was declared, in an extra nothing installs.** It sits under a `bcf`
extra, and no CI job installed it: every job uses `.[dev,stats]`, `.`, or
`.[notebooks]`. So the pysam-gated test in `tests/test_variants.py` has skipped
in **every CI run this project has ever had**. The test job now installs
`.[dev,stats,bcf]`; pysam ships wheels for both matrix platforms, ubuntu and
macos, and the matrix has no Windows.

A test that silently never runs is worse than no test, because it reports green.
Two of them did, and only a clean clone could show it — in the working tree both
libraries happened to be importable, so the suite looked complete.

**After the fix, the clean clone runs 1,309 passed and 3 skipped, matching the
working tree exactly.**

## Remaining skips, all legitimate

- `'converged' belongs to a third-party object` (×2) — by design.
- `main_original_paper.tex does not mention the registered prediction` — the
  LaTeX copy of the manuscript is stale relative to the markdown. Known, and
  separate from this rebuild: the two versions disagree and the markdown is the
  live one.

## Status

Reproducibility: **verified from a clean clone**, with two silently-skipped
tests found and fixed. The rebuild paid for itself.
