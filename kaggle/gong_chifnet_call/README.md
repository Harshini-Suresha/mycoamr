# CHIF-NET *ERG11* calling on Kaggle

Calls the 48 isolates registered under plan v1.24. Four batches, balanced by
base count: 11, 12, 13 and 12 isolates at 27.5–28.9 Gbase each, so no kernel
approaches the 12-hour limit.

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
