# C. tropicalis reference (not tracked)

21 MB, excluded by `.gitignore` (`data/reference/ctropicalis/`). Reference
genomes are fetched, not versioned.

`examples/classify_ctropicalis_ends.py` reads `ctrop.fa`, so **a clean clone
cannot run the scaffold-end classification** until the reference is fetched.

## Fetching

`ctrop.fa` is the *C. tropicalis* MYA-3404 assembly from NCBI; the
chromosome-level comparator in `../ctropicalis_chromlevel/` is
`GCA_049862575.1`. Both are public and unmodified, so fetching them again
reproduces the inputs exactly. The accessions are recorded in the outputs
below.

## What is tracked instead

`data/validation/ctropicalis_scaffold_ends.tsv` and `.json` — the
classification, with the assembly accession recorded in its provenance.
