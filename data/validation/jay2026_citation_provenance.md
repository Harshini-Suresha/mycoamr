# Verifying the Jay et al. 2026 author list

The citation carried `author = {Jay, Adarsh and others}` with a standing flag
that only the first author's surname had ever been read. "Adarsh" came from
the author list of Bedard et al. 2025 (FungAMR, *Nature Microbiology*), where
a "Jay, Adarsh" appears -- a cross-source inference about a person, not
something read from this preprint. It has been replaced with what the record
for this DOI actually says.

**Source:** `https://api.biorxiv.org/details/biorxiv/10.64898/2026.10.28.762049`,
HTTP 200, fetched 2026-12-23. The two bioRxiv HTML pages
(`/content/...v1` and `/lookup/doi/...`) were rate-limited (HTTP 429) on
every attempt and were never read.

**Title** (matches what the entry already carried, which independently
confirms the DOI is the right one): "Population genomics of Candida albicans
reveals genetic footprints that allow the prediction of antifungal
resistance".

**Authors, 14, in the order the record gives them:** Jay, A.; Bedard, C.;
Pageau, A.; Gagnon-Arsenault, I.; Bautista, C.; Kus, J. V.; McTaggart, L.;
Dingle, T.; Shokoples, S.; De Luca, D. G.; Bharat, A.; Dufresne, P. J.;
Fijarczyk, A.; Landry, C. Corresponding author Christian Landry
(Universite Laval). Posted 2026-10-29, version 1, category microbiology,
licence CC BY-NC-ND. The record's `published` field is `NA`, so no journal
publication is recorded.

## What is still not verified, and two judgement calls

- **Initials only.** The API record carries no given names, so the entry uses
  initials. `Jay, A.` is consistent with the "Adarsh" previously inferred,
  but the preprint record does not state it, so the full given name is not
  asserted here.
- **The accent on Bédard.** The API returns "Bedard, C." without it. The
  entry writes `B{\'e}dard, C.` because the same person is cited in this
  bibliography as Bédard in `bedard2025fungamr`, and an inconsistent spelling
  of one author across two entries is the worse error. This is a deliberate
  choice, not a transcription.
- **API versus the published page.** The record is bioRxiv's metadata API,
  not the preprint's own page. The two normally agree, and the title matching
  the pre-existing entry is some evidence they do here, but the HTML page was
  never reachable. Worth one check against the page before submission.

The flag is removed because the author list is now sourced rather than
inferred. The remaining uncertainty is about given names and one accent, not
about who the authors are.
