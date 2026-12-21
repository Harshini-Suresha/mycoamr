# Submission freeze

**Status: NOT DONE — procedure below, blockers listed.** Do not cite a
tagged commit in the manuscript or cover letter until every box is ticked.

## Why this exists

The Zenodo record (doi:10.5281/zenodo.25265236) archives v0.1.0 (16 Dec
2026) and predates the submitted analysis. At the time of writing HEAD
has grown far beyond v0.1.0 (76 at the last count, and every commit adds
to it) — the manuscript has quoted 27, then 56, and the cover letter 48;
each count was stale the moment it was written, which is exactly why
neither document quotes one any more, and why the freeze below cites a
tag name and a SHA recorded at freeze time instead.

## Blockers (as of 2026-12-20)

- Working tree is dirty: manuscript figure PDFs modified, `C. tropicalis`
  atlas kernel outputs/logs untracked (Bridge A still running), plus the
  v1.18/window-sensitivity/power artefacts from this round uncommitted.
  Tagging HEAD now would label a commit that contains none of that.
- The two `data/validation/ctropicalis_cross_sectional.*` outputs are
  still missing (see `examples/atlas_provenance.py`); the analysis they
  belong to has not landed.

## Procedure (on a clean tree)

1. Commit everything intended for submission; `git status` clean except
   ignored paths.
2. `git tag -a v0.2.0-submitted -m "Submitted analysis, Bioinformatics"`
3. Record the full SHA (`git rev-parse v0.2.0-submitted^{commit}`) in the
   cover letter and in the manuscript's Availability section, replacing
   any "reported commit" phrasing and any commit count.
4. State in both places that the Zenodo record archives v0.1.0 only and
   that `v0.2.0-submitted` identifies the submitted analysis (tagging is
   not releasing: no new DOI, repo may stay private until acceptance).
5. Verify: `git clone` the tagged commit elsewhere, run
   `python examples/atlas_provenance.py --check` (minus the pending
   allow-list once those outputs land) and the CI `reproduce-from-clean-clone`
   job green on the tag.
