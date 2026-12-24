# CHIF-NET *ERG11* calling on Kaggle

Calls the 48 isolates registered under plan v1.24, in **nine batches packed
under a 13 Gbase ceiling** — 3 to 7 isolates each, 11.6–13.1 Gbase.

## Why nine and not four

The first version of this notebook used four batches of 11–13. That would
have failed. The Ford cohort kernel is the only measurement available, and it
took **682 minutes — 11.4 hours — for 13 isolates**: a median of 54 minutes
each against 1.85 Gbase, with a worst isolate at 83 minutes. This project
carries **fifteen `repair` kernels**, which is what over-running looks like
after the fact.

CHIF-NET's isolates are larger, a median 2.22 Gbase, so the same rate gives
about 65 minutes each and 13 per kernel projects to **14 hours typically**.

Batches are therefore packed by base count, not by isolate count, because one
outlier otherwise decides the outcome: `SRR13587668` alone is 5.90 Gbase, or
about 2.9 hours. Under the ceiling every kernel sits near 6 hours typically
and **9.8 hours at the Ford kernel's worst per-isolate rate**, which leaves
real margin.

| batch | isolates | Gbase | typical | worst |
|---|---|---|---|---|
| 1 | 7 | 13.1 | 6.4h | 9.8h |
| 2 | 6 | 13.0 | 6.3h | 9.7h |
| 3 | 6 | 12.8 | 6.2h | 9.5h |
| 4 | 3 | 12.6 | 6.1h | 9.4h |
| 5 | 6 | 12.4 | 6.1h | 9.3h |
| 6 | 5 | 12.4 | 6.0h | 9.3h |
| 7 | 4 | 12.0 | 5.8h | 9.0h |
| 8 | 5 | 11.7 | 5.7h | 8.8h |
| 9 | 6 | 11.6 | 5.7h | 8.7h |

A kernel that does run out is not wasted: finished isolates are skipped by
their site count, so re-running the same `BATCH` retries only what is
missing.

## Why not local

ENA throttles per connection at 2–3 MB/s — measured, by opening an extra
connection to an unrelated accession while two workers were running and
watching it take its own 3 MB/s rather than share theirs. Five workers reached
about 6 MB/s, which put the cohort at roughly four hours with the laptop awake
throughout. A Kaggle kernel runs with the machine off.

## What differs from `data/gong2023/calling/call_one.sh`

**Positional sampling instead of a prefix.** `examples/make_real_vcf.sh:94`
caps with `gunzip -c | head -n`, taking the first *N* pairs. For a
BAM-derived, coordinate-sorted FASTQ that is a *genomic* prefix: early contigs
are covered and late ones are not, with the breakpoint moving with the run's
read count. That cost the Ford cohort fourteen isolates their coverage gate
(`kaggle/ford_cohort_calling.ipynb` documents it). The CHIF-NET pilot did not
show the artefact — `SRR13587728` came out at 129–167× across all eight
contigs, 99.7–100% covered — but a prefix is only safe when the file happens
to be in read order, which cannot be assumed across 48 runs. The notebook
samples by position with one Park-Miller stream shared by both mates, and
fails the isolate if any contig has zero depth.

**HTTPS, not FTP.** Kaggle blocks outbound FTP; the local script uses `ftp://`.

## The guards, and what each one cost to learn

| guard | why it exists |
|---|---|
| `gzip -t` on every mate | a truncated transfer closes as a *valid* gzip and reads as complete |
| capped mates must match | a streamed cap truncated one mate of a pair systematically (R1=1,723,481 against R2=7,000,000) |
| ≥1,000,000 mapped reads | `bwa` on empty input produces an empty BAM and exits 0 |
| ≥1500 of 1587 ERG11 sites | two isolates were marked OK with a header-only VCF, which the analysis would read as absent coverage |
| no contig at zero depth | catches the prefix artefact above |
| resume judged by site count | a header-only `.vcf.gz` is ~4 KB and passes any size test |

## Verified before it was committed

- all 48 registered accessions appear exactly once across the four batches
- the ERG11 interval matches `examples/gong_allele_dosage.py` character for
  character (`NC_032093.1:148115-149701`)
- `READ_PAIR_CAP` is 7,000,000, the same depth as the pilot, so the cohort is
  not split between two sampling depths
- the Park-Miller sampler keeps mates synchronised: on 20,000 synthetic pairs
  both mates kept 7,005 and the selected read ids were identical by MD5
- the mapped-read regex parses a real flagstat (13,459,802 from the pilot)
- every code cell parses as Python

## Retrieving

Download `/kaggle/working/erg11` from each kernel into
`data/gong2023/calling/out/`. When all 48 are present:

```
python examples/gong_allele_dosage.py --out-dir data/gong2023/calling/out
```

The analysis is registered to run **once, on all 48**. A partial run is not a
smaller result: the decision rule is not evaluable on a subset.
