"""Validate mycoamr against a real, independently produced VCF."""
import sys
from collections import Counter

from mycoamr.annotate import Caveat, ResistanceIndex, annotate
from mycoamr.databases import fungamr
from mycoamr.model import Zygosity
from mycoamr.panels import canonical_gene, get_panel
from mycoamr.variants import read_vcf
from mycoamr.zygosity import LOHMap, merge_adjacent
from mycoamr.zygosity import scan as loh_scan

vcf_path, db_path = sys.argv[1], sys.argv[2]
GENOME_BP = 14_282_666

print("=" * 74)
print("REAL DATA VALIDATION")
print("=" * 74)

variants, read_report = read_vcf(vcf_path)
print(f"\n[1] VCF READING")
print(f"  variants read          : {len(variants):,}")
print(f"  PASS                   : {sum(1 for v in variants if v.passed_filters):,}")
print(f"  AF measured            : {sum(1 for v in variants if v.af_source.is_measured):,}"
      f"  ({100*sum(1 for v in variants if v.af_source.is_measured)/max(len(variants),1):.1f}%)")
print(f"  AF sources             : {dict(Counter(v.af_source.value for v in variants))}")
print(f"  with consequences      : {sum(1 for v in variants if v.consequences):,}")
print(f"  protein-altering       : {sum(1 for v in variants if any(c.substitution is not None for c in v.consequences)):,}")

print(f"\n[2] ZYGOSITY ON REAL DATA")
z = Counter(v.zygosity.value for v in variants)
for k, n in z.most_common():
    print(f"  {k:16} {n:>8,}")
het = z.get("het", 0)
print(f"\n  heterozygous SNP density: 1 per {GENOME_BP/max(het,1):,.0f} bp")
print(f"  (literature for C. albicans SC5314: roughly 1 per 267 bp)")

print(f"\n[3] GENE NAMES IN THE REAL REFERENCE")
genes = Counter()
for v in variants:
    for c in v.consequences:
        if c.gene:
            genes[c.gene] += 1
panel = get_panel("Candida albicans")
panel_names = {g.name for g in panel.genes}
print(f"  distinct gene names      : {len(genes):,}")
hits = []
for raw, n in genes.items():
    resolved = canonical_gene(raw, "Candida albicans")
    if resolved in panel_names:
        hits.append((raw, resolved, n))
for raw, resolved, n in sorted(hits, key=lambda t: -t[2]):
    arrow = f"  -> {resolved}" if raw != resolved else ""
    print(f"    {raw:12} {n:>5} variants{arrow}")
if not hits:
    print("    (no panel genes carried variants)")

print(f"\n[4] LOH SCAN ON REAL DATA")
loh = loh_scan(variants, "Candida albicans", contig_lengths=read_report.contig_lengths or None, ploidy=2)
print(f"  {loh.summary}")
if loh.usable:
    tracts = merge_adjacent(loh.candidates, loh.window_size)
    print(f"  total LOH bp           : {sum(e-s for _,s,e in tracts):,} "
          f"({100*sum(e-s for _,s,e in tracts)/GENOME_BP:.1f}% of genome)")
    for c, s, e in tracts[:15]:
        print(f"    {c}  {s:>9,}-{e:<9,}  {e-s:>8,} bp")
    if len(tracts) > 15:
        print(f"    ... and {len(tracts)-15} more")

print(f"\n[5] ANNOTATION AGAINST FungAMR")
records, load_report = fungamr.load(db_path)
index = ResistanceIndex(records, "Candida albicans")
calls, ann_report = annotate(
    variants, index, resolver=None, loh=LOHMap.from_report(loh)
)
print(f"  FungAMR records        : {len(records):,}")
print(f"  calls                  : {len(calls):,}")
print(f"  matched                : {sum(1 for c in calls if c.call.matched):,}")
print(f"  novel (in panel, no evidence): {sum(1 for c in calls if c.is_novel):,}")
print(f"  heterozygous            : {ann_report.heterozygous:,}")
print(f"  in an LOH tract         : {ann_report.in_loh_tract:,}")
print(f"  homozygous by LOH       : {ann_report.homozygous_by_loh:,}")

print(f"\n[6] WHAT IT CALLED")
for c in sorted(calls, key=lambda c: -(abs(c.best_evidence.confidence.strength) if c.best_evidence else 0))[:25]:
    ev = c.best_evidence
    tag = "MATCH" if c.call.matched else ("NOVEL" if c.is_novel else "----")
    sub = c.call.mutation
    af = f"AF={c.call.allele_fraction:.2f}" if c.call.allele_fraction is not None else "AF=?"
    print(f"  [{tag}] {c.call.gene:8} {str(sub):10} {c.call.zygosity.value:14} {af}")
    if ev:
        print(f"           confidence {ev.confidence.strength} ({ev.confidence.direction}) {ev.confidence.meaning[:60]}")
    if c.caveats:
        print(f"           ! {', '.join(sorted(x.value for x in c.caveats))}")
print("=" * 74)
