"""Rendering results.

A report here is required to say what it does **not** know. That is not
modesty; it is the package's whole argument. A tool that prints a list of
resistance mutations and stops has told you its conclusions while hiding the
assumptions they rest on: which allele-fraction field it read, how many
genotypes it could not resolve, whether the evidence behind a heterozygous
call was ever gathered in a heterozygous background.

So every rendering carries three things alongside the calls:

1. **Provenance** — the database release, the zygosity thresholds and their
   citation, the allele-fraction fields actually used.
2. **Coverage** — how many variants were interpretable, and how many were not.
3. **Caveats** — per call, in full, never summarised away.
"""

from __future__ import annotations

import json
from collections.abc import Iterator
from dataclasses import dataclass

from mycoamr.annotate.match import AnnotatedCall, AnnotationReport, Caveat
from mycoamr.model import Zygosity
from mycoamr.variants.vcf import ReadReport
from mycoamr.zygosity.loh import LOHMap, LOHReport, merge_adjacent
from mycoamr.zygosity.phase import PhaseReport
from mycoamr.zygosity.proximity import (
    LocusProximity,
    locus_proximity,
    rank_proximities,
)
from mycoamr.zygosity.thresholds import DEFAULT, ZygosityThresholds

#: Column order for tabular output. Zygosity and allele fraction come before
#: the database verdict so they cannot be read past.
TSV_COLUMNS = (
    "gene",
    "gene_as_called",
    "mutation",
    "zygosity",
    "allele_fraction",
    "af_source",
    "af_measured",
    "chrom",
    "pos",
    "ref",
    "alt",
    "genotype",
    "filter",
    "in_loh_tract",
    "novel",
    "n_records",
    "best_confidence",
    "evidence_direction",
    "drugs",
    "caveats",
)


@dataclass(frozen=True)
class ReportContext:
    """Everything needed to make a result reproducible."""

    isolate_id: str
    species: str
    vcf_path: str
    database: str = "fungamr"
    database_release: str = ""
    thresholds: ZygosityThresholds = DEFAULT
    declared_ploidy: int = 2
    coverage_path: str | None = None


def _call_row(call: AnnotatedCall) -> dict[str, str]:
    best = call.best_evidence
    directions = sorted({r.confidence.direction for r in call.call.matched})
    return {
        "gene": call.canonical_gene or call.call.gene,
        "gene_as_called": call.call.gene,
        "mutation": str(call.call.mutation),
        "zygosity": call.zygosity.value,
        "allele_fraction": (
            "" if call.call.allele_fraction is None
            else f"{call.call.allele_fraction:.4f}"
        ),
        "af_source": call.variant.af_source.value,
        "af_measured": str(call.variant.af_source.is_measured).lower(),
        "chrom": call.variant.chrom,
        "pos": str(call.variant.pos),
        "ref": call.variant.ref,
        "alt": call.variant.alt,
        "genotype": call.variant.genotype or "",
        "filter": call.variant.filter_ or "",
        "in_loh_tract": str(call.call.in_known_loh_region).lower(),
        "novel": str(call.is_novel).lower(),
        "n_records": str(len(call.call.matched)),
        "best_confidence": "" if best is None else str(best.confidence.score),
        "evidence_direction": ";".join(directions),
        "drugs": ";".join(sorted(call.drugs)),
        "caveats": ";".join(sorted(c.value for c in call.caveats)),
    }


def tsv_rows(calls: list[AnnotatedCall]) -> Iterator[str]:
    """Yield TSV lines, header first."""
    yield "\t".join(TSV_COLUMNS)
    for call in calls:
        row = _call_row(call)
        yield "\t".join(row[c] for c in TSV_COLUMNS)


def to_tsv(calls: list[AnnotatedCall]) -> str:
    return "\n".join(tsv_rows(calls)) + "\n"


def _exposures(
    calls: list[AnnotatedCall],
    read_report: ReadReport | None,
    loh_map: LOHMap | None,
) -> list[tuple[AnnotatedCall, LocusProximity]]:
    """Pair each call with its position relative to the isolate's LOH tracts.

    Empty when LOH was not assessed, when no tracts were found, or when there
    are no calls: exposure is meaningless without something to be exposed to.
    Ranked most- to least-exposed, using the same ordering as
    :func:`~mycoamr.zygosity.proximity.rank_proximities`.
    """
    if loh_map is None or not loh_map.assessed or not loh_map or not calls:
        return []
    genome_bp = (
        sum(read_report.contig_lengths.values())
        if read_report is not None and read_report.contig_lengths
        else None
    )
    pairs = [
        (
            call,
            locus_proximity(
                call.variant.chrom,
                call.variant.pos,
                loh_map,
                genome_bp=genome_bp,
            ),
        )
        for call in calls
    ]
    order = {
        id(p): i for i, p in enumerate(rank_proximities([p for _, p in pairs]))
    }
    return sorted(pairs, key=lambda pair: order[id(pair[1])])


def to_dict(
    calls: list[AnnotatedCall],
    context: ReportContext,
    read_report: ReadReport | None = None,
    annotation_report: AnnotationReport | None = None,
    loh_report: LOHReport | None = None,
    phase_report: PhaseReport | None = None,
    loh_map: LOHMap | None = None,
) -> dict:
    """Structured result, for programmatic use."""
    out: dict = {
        "isolate": context.isolate_id,
        "species": context.species,
        "declared_ploidy": context.declared_ploidy,
        "provenance": {
            "vcf": context.vcf_path,
            "database": context.database,
            "database_release": context.database_release,
            "zygosity_thresholds": {
                "hom_ref_max": context.thresholds.hom_ref_max,
                "het_min": context.thresholds.het_min,
                "het_max": context.thresholds.het_max,
                "hom_alt_min": context.thresholds.hom_alt_min,
                "source": context.thresholds.source,
            },
        },
        "calls": [_call_row(c) for c in calls],
    }
    if context.coverage_path is not None:
        out["provenance"]["coverage"] = context.coverage_path
    if read_report is not None:
        out["vcf_summary"] = {
            "sites": read_report.sites,
            "variants": read_report.variants,
            "multiallelic_sites": read_report.multiallelic_sites,
            "filtered_out": read_report.filtered_out,
            "allele_fraction_sources": read_report.af_sources,
            "without_measured_af": read_report.no_af,
            "measured_af_coverage": round(read_report.af_coverage, 4),
        }
    if annotation_report is not None:
        out["annotation_summary"] = {
            "variants_in": annotation_report.variants_in,
            "calls_out": annotation_report.calls_out,
            "matched": annotation_report.matched,
            "novel_in_known_gene": annotation_report.novel_in_known_gene,
            "novel_in_panel_gene_absent_from_db": (
                annotation_report.novel_in_panel_gene_absent_from_db
            ),
            "skipped_gene_not_of_interest": (
                annotation_report.gene_not_in_database
            ),
            "no_protein_consequence": annotation_report.no_consequence,
            "systematic_ids_unmatchable": annotation_report.systematic_ids,
            "heterozygous": annotation_report.heterozygous,
            "zygosity_unknown": annotation_report.zygosity_unknown,
            "caveats": annotation_report.caveat_counts,
        }
    if loh_report is not None:
        out["loh"] = {
            "usable": loh_report.usable,
            "refusal": loh_report.refusal,
            "window_size": loh_report.window_size,
            
            "genome_median_het": loh_report.genome_median_het,
            "windows_total": loh_report.windows_total,
            "windows_empty": loh_report.windows_empty,
            "coverage_checked": loh_report.coverage_checked,
            "uncertain_candidates": loh_report.uncertain_candidates,
            "caveat": loh_report.caveat,
            "tracts": [
                {"chrom": c, "start": s_, "end": e}
                for c, s_, e in merge_adjacent(
                    loh_report.candidates, loh_report.window_size
                )
            ],
        }
    if phase_report is not None:
        out["compound_heterozygosity"] = {
            "phased_input": phase_report.phased_input,
            "genes": [
                {
                    "gene": c.gene,
                    "n_variants": c.n_variants,
                    "phase": c.phase.value,
                    "wild_type_copy_remains": c.wild_type_copy_remains,
                    "functionally_homozygous": c.functionally_homozygous,
                }
                for c in phase_report.compound_genes
            ],
        }
    exposures = _exposures(calls, read_report, loh_map)
    if exposures:
        out["loh_exposure"] = [
            {
                "gene": call.canonical_gene or call.call.gene,
                "chrom": call.variant.chrom,
                "pos": call.variant.pos,
                "zygosity": call.zygosity.value,
                "inside_tract": prox.inside_tract,
                "distance_bp": prox.distance_bp,
                "local_loh_bp": prox.local_loh_bp,
                "local_rate": (
                    None
                    if prox.local_rate is None
                    else round(prox.local_rate, 6)
                ),
                "enrichment": (
                    None
                    if prox.enrichment is None
                    else round(prox.enrichment, 4)
                ),
                "state": prox.state,
            }
            for call, prox in exposures
        ]
    return out


def to_json(
    calls: list[AnnotatedCall],
    context: ReportContext,
    read_report: ReadReport | None = None,
    annotation_report: AnnotationReport | None = None,
    loh_report: LOHReport | None = None,
    phase_report: PhaseReport | None = None,
    indent: int = 2,
    loh_map: LOHMap | None = None,
) -> str:
    return json.dumps(
        to_dict(
            calls, context, read_report, annotation_report, loh_report,
            phase_report, loh_map,
        ),
        indent=indent,
    )


def _limitations(
    read_report: ReadReport | None,
    annotation_report: AnnotationReport | None,
    calls: list[AnnotatedCall],
    loh_report: LOHReport | None = None,
    phase_report: PhaseReport | None = None,
    loh_map: LOHMap | None = None,
) -> list[str]:
    """Statements about what this result cannot support.

    Generated from the data, not boilerplate: each line appears only when the
    thing it describes actually happened.
    """
    out: list[str] = []

    if read_report is not None and read_report.variants:
        if read_report.no_af:
            pct = 100 * read_report.no_af / read_report.variants
            out.append(
                f"{read_report.no_af} of {read_report.variants} variants "
                f"({pct:.0f}%) had no measured allele fraction. Their zygosity "
                f"reflects the caller's genotype, not the reads."
            )
        if read_report.multiallelic_sites:
            out.append(
                f"{read_report.multiallelic_sites} multiallelic site(s) were "
                f"split into one variant per ALT allele; the alleles were not "
                f"phased."
            )

    if annotation_report is not None:
        if annotation_report.systematic_ids:
            out.append(
                f"WARNING: {annotation_report.systematic_ids} variant(s) were "
                f"annotated with systematic feature identifiers (e.g. "
                f"C5_00660C_A, orf19.922) rather than gene names. Assembly 22 "
                f"is CGD's phased diploid reference, and an annotator run "
                f"against it emits those names. This package matches on gene "
                f"names, so those variants CANNOT MATCH and the result above "
                f"understates what is in the sample. Re-annotate with gene "
                f"names, or supply a CGD identifier mapping."
            )
        if annotation_report.no_consequence:
            out.append(
                f"{annotation_report.no_consequence} variant(s) carried no "
                f"protein consequence annotation and could not be matched. "
                f"Annotate the VCF with SnpEff or VEP first."
            )
        if loh_report is not None and not loh_report.usable:
            out.append(f"LOH was not assessed: {loh_report.refusal}.")
        if annotation_report.zygosity_unknown:
            out.append(
                f"{annotation_report.zygosity_unknown} call(s) have unknown "
                f"zygosity. In a diploid this usually means a collapsed "
                f"genotype or absent allelic depths."
            )

    het_matched = [
        c
        for c in calls
        if Caveat.HETEROZYGOUS_EVIDENCE_GAP in c.caveats
    ]
    if het_matched:
        out.append(
            f"{len(het_matched)} heterozygous call(s) matched database records "
            f"that carry no zygosity. The phenotype of the heterozygous state "
            f"is not established by those matches."
        )

    novel_absent = [
        c for c in calls if c.is_novel and not c.call.matched
    ]
    if novel_absent:
        out.append(
            f"{len(novel_absent)} variant(s) have no database entry. Absence "
            f"of evidence is not evidence of absence: ERG251, shown in 2025 to "
            f"drive azole tolerance, has no rows in FungAMR at all."
        )

    if phase_report is not None:
        if phase_report.trans:
            out.append(
                f"{len(phase_report.trans)} gene(s) carry heterozygous "
                f"variants on opposite haplotypes, so no wild-type copy "
                f"remains despite every call reading heterozygous."
            )
        if phase_report.unresolved:
            out.append(
                f"{len(phase_report.unresolved)} gene(s) carry more than one "
                f"heterozygous variant with phase unresolved, so whether a "
                f"wild-type copy remains is unknown. Phasing would settle it."
            )

    if loh_map is not None and loh_map.assessed and len(loh_map) and calls:
        out.append(
            "The LOH exposure section places each call relative to the tracts "
            "this isolate already carries. A tract boundary can be stable; "
            "this VCF does not establish that any boundary will move over a "
            "locus."
        )

    loh_homozygous = [c for c in calls if Caveat.HOMOZYGOUS_BY_LOH in c.caveats]
    if loh_homozygous:
        out.append(
            f"{len(loh_homozygous)} homozygous call(s) sit in a "
            f"loss-of-heterozygosity tract, so they most likely became "
            f"homozygous by losing a haplotype rather than by two independent "
            f"mutations."
        )

    out.append(
        "This tool reports genotype and catalogued evidence. It does not "
        "predict MIC, and does not distinguish resistance from tolerance "
        "beyond what the source records state."
    )
    return out


def to_text(
    calls: list[AnnotatedCall],
    context: ReportContext,
    read_report: ReadReport | None = None,
    annotation_report: AnnotationReport | None = None,
    loh_report: LOHReport | None = None,
    phase_report: PhaseReport | None = None,
    width: int = 78,
    loh_map: LOHMap | None = None,
) -> str:
    """Human-readable report."""
    rule = "=" * width
    thin = "-" * width
    lines: list[str] = [
        rule,
        f"mycoamr report - {context.isolate_id}",
        rule,
        (
            f"species          : {context.species} "
            f"(declared ploidy {context.declared_ploidy})"
        ),
        f"vcf              : {context.vcf_path}",
        f"database         : {context.database}"
        + (f" {context.database_release}" if context.database_release else ""),
        (
            f"zygosity windows : hom_ref <={context.thresholds.hom_ref_max}, "
            f"het {context.thresholds.het_min}-{context.thresholds.het_max}, "
            f"hom_alt >={context.thresholds.hom_alt_min}"
        ),
        f"                   {context.thresholds.source}",
    ]

    if read_report is not None:
        lines += [
            "",
            thin,
            "VCF",
            thin,
            f"  sites read           : {read_report.sites}",
            f"  variants             : {read_report.variants}",
            f"  measured AF coverage : {read_report.af_coverage:.0%}",
        ]
        for source, n in sorted(
            read_report.af_sources.items(), key=lambda kv: -kv[1]
        ):
            lines.append(f"      {source:16} {n}")

    if annotation_report is not None:
        a = annotation_report
        lines += [
            "",
            thin,
            "ANNOTATION",
            thin,
            f"  matched in database             : {a.matched}",
            f"  novel, gene in database         : {a.novel_in_known_gene}",
            (
                f"  novel, gene absent from database: "
                f"{a.novel_in_panel_gene_absent_from_db}"
            ),
            f"  skipped, gene not of interest   : {a.gene_not_in_database}",
            f"  no protein consequence          : {a.no_consequence}",
            f"  systematic ids (unmatchable)    : {a.systematic_ids}",
        ]

    if phase_report is not None and phase_report.compound_genes:
        lines += ["", thin, "COMPOUND HETEROZYGOSITY", thin]
        lines.append(f"  {phase_report.summary}")
        if not phase_report.phased_input:
            lines.append(
                "  the input carries no phase at all, so nothing could be "
                "resolved; a phased VCF would settle these"
            )
        elif phase_report.unresolved:
            lines.append(
                "  the input is partly phased: the genes above left "
                "unresolved have at least one variant pair whose phase the "
                "data does not establish"
            )
        for c in phase_report.compound_genes:
            wt = c.wild_type_copy_remains
            state = {True: "one wild-type copy remains",
                     False: "NO wild-type copy remains",
                     None: "unknown whether a wild-type copy remains"}[wt]
            lines.append(
                f"      {c.gene:8} {c.n_variants:>2} het coding variants  "
                f"{c.phase.value:10} {state}"
            )

    if loh_report is not None:
        lines += ["", thin, "LOSS OF HETEROZYGOSITY", thin]
        if not loh_report.usable:
            lines.append(f"  not assessed: {loh_report.refusal}")
        else:
            lines.append(
                f"  genome median: {loh_report.genome_median_het:.0f} "
                f"heterozygous sites per {loh_report.window_size} bp"
            )
            lines.append(
                f"  windows: {loh_report.windows_total} "
                f"({loh_report.windows_empty} hold no variants)"
            )
            if loh_report.caveat:
                lines.append(f"  caveat: {loh_report.caveat}")
            if not loh_report.coverage_checked and loh_report.uncertain_candidates:
                lines.append(
                    f"  {loh_report.uncertain_candidates} candidate window(s) "
                    f"hold no variants at all: from a VCF alone, LOH and "
                    f"absent read coverage cannot be told apart"
                )
            tracts = merge_adjacent(loh_report.candidates, loh_report.window_size)
            lines.append(f"  tracts: {len(tracts)}")
            for chrom, start, end in tracts[:20]:
                lines.append(f"      {chrom}:{start}-{end}  ({end - start:,} bp)")
            if len(tracts) > 20:
                lines.append(f"      ... and {len(tracts) - 20} more")

    exposures = _exposures(calls, read_report, loh_map)
    if exposures:
        lines += ["", thin, "LOH EXPOSURE", thin]
        lines.append(
            "  descriptive, not a probability: a tract boundary can be stable,"
        )
        lines.append(
            "  and this VCF does not establish that any boundary will move"
        )
        for call, prox in exposures[:10]:
            gene = call.canonical_gene or call.call.gene or "?"
            lines.append(
                f"      {gene:8} {call.zygosity.value:12} {prox.summary()}"
            )
        if len(exposures) > 10:
            lines.append(f"      ... and {len(exposures) - 10} more")

    by_zygosity: dict[str, int] = {}
    for call in calls:
        by_zygosity[call.zygosity.value] = by_zygosity.get(call.zygosity.value, 0) + 1
    if by_zygosity:
        lines += ["", thin, "ZYGOSITY", thin]
        for z in (
            Zygosity.HETEROZYGOUS,
            Zygosity.HOMOZYGOUS_ALT,
            Zygosity.HOMOZYGOUS_REF,
            Zygosity.UNKNOWN,
        ):
            if z.value in by_zygosity:
                lines.append(f"  {z.value:12} {by_zygosity[z.value]}")

    lines += ["", thin, f"CALLS ({len(calls)})", thin]
    if not calls:
        lines.append("  none")
    for call in calls:
        tag = "NOVEL" if call.is_novel else "MATCH"
        af = (
            "n/a"
            if call.call.allele_fraction is None
            else f"{call.call.allele_fraction:.2f}"
        )
        gene = call.canonical_gene or call.call.gene
        header = (
            f"  [{tag}] {gene} {call.call.mutation}  "
            f"{call.zygosity.value}  AF={af} ({call.variant.af_source.value})"
        )
        lines.append(header)
        if gene.upper() != call.call.gene.strip().upper():
            lines.append(f"         called as {call.call.gene}")
        best = call.best_evidence
        if best is not None:
            lines.append(
                f"         evidence {best.confidence.score}: "
                f"{best.confidence.meaning}"
            )
            if call.drugs:
                lines.append(f"         drugs: {', '.join(sorted(call.drugs))}")
        elif call.call.matched:
            lines.append(
                f"         {len(call.call.matched)} record(s), none reporting "
                f"resistance"
            )
        for caveat in sorted(call.caveats, key=lambda c: c.value):
            lines.append(f"         ! {caveat.value}")
        lines.append("")

    limitations = _limitations(
        read_report, annotation_report, calls, loh_report, phase_report,
        loh_map,
    )
    lines += [thin, "WHAT THIS RESULT DOES NOT SHOW", thin]
    for item in limitations:
        lines.append(f"  - {item}")
    lines.append(rule)

    return "\n".join(lines) + "\n"
