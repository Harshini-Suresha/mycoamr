"""Command line interface.

``argparse`` rather than a dependency: the library should install with as
little baggage as possible, and the CLI is thin enough not to need help.

Commands:

===================== ==================================================
``annotate``          VCF in, interpretation out
``panel``             show the curated genes for a species
``db``                summarise a resistance database
``thresholds``        list the zygosity presets and their citations
===================== ==================================================
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from mycoamr import __version__
from mycoamr.annotate import ResistanceIndex, annotate
from mycoamr.databases import fungamr
from mycoamr.panels import get_panel
from mycoamr.report.render import ReportContext, to_json, to_text, to_tsv
from mycoamr.variants import read_vcf
from mycoamr.zygosity.thresholds import DEFAULT, PRESETS, get_preset

LICENCE_NOTE = (
    "FungAMR is distributed under CC BY-NC-ND 4.0. It is downloaded "
    "unmodified to your own cache and transformed in memory; no derived copy "
    "is redistributed. Cite: " + fungamr.CITATION
)


def _load_database(
    path: str | None, quiet: bool
) -> tuple[list, str]:
    """Load FungAMR from a local file or the user's cache, fetching if needed."""
    if path is None:
        cached = fungamr.cache_path()
        if not cached.exists() and not quiet:
            print(
                f"Downloading {fungamr.RELEASE} to {cached} (once).",
                file=sys.stderr,
            )
    records, report = fungamr.load(path)
    if not quiet:
        print(
            f"Database: {report.loaded:,} of {report.total_rows:,} rows loaded, "
            f"{len(records):,} records"
            + (f", {report.skipped} skipped" if report.skipped else ""),
            file=sys.stderr,
        )
    return records, fungamr.RELEASE


def get_panel_safe(species):
    from mycoamr.panels import get_panel

    return get_panel(species)


def cmd_annotate(args: argparse.Namespace) -> int:
    vcf_path = Path(args.vcf)
    if not vcf_path.exists():
        print(f"error: no such file: {vcf_path}", file=sys.stderr)
        return 2

    thresholds = get_preset(args.thresholds) if args.thresholds else DEFAULT

    variants, read_report = read_vcf(
        vcf_path,
        sample=args.sample,
        thresholds=thresholds,
        pass_only=args.pass_only,
        allow_info_af=args.allow_info_af,
    )
    if not args.quiet:
        print(
            f"VCF: {read_report.variants} variant(s) from "
            f"{read_report.sites} site(s), sample {read_report.sample!r}, "
            f"measured allele fraction for {read_report.af_coverage:.0%}",
            file=sys.stderr,
        )
        if read_report.af_coverage == 0 and read_report.variants:
            print(
                "warning: no measured allele fractions found. Zygosity will "
                "come from the GT field, which in a diploid may have been "
                "collapsed by the caller.",
                file=sys.stderr,
            )

    records, release = _load_database(args.database, args.quiet)
    index = ResistanceIndex(records, args.species)
    if len(index) == 0:
        print(
            f"warning: the database has no records for {args.species!r}. "
            f"Check the spelling against the species listed by `mycoamr db`.",
            file=sys.stderr,
        )

    resolver = None
    if args.cgd:
        from mycoamr.databases import cgd

        path = None if args.cgd == "fetch" else args.cgd
        if path is None and not cgd.cache_path().exists() and not args.quiet:
            print(
                f"Downloading CGD {cgd.RELEASE} feature table (once).",
                file=sys.stderr,
            )
        resolver = cgd.GeneResolver(path)
        if not args.quiet:
            r = resolver.report()
            print(
                f"CGD {r.release}: {r.features:,} features, "
                f"{r.gene_names:,} gene names "
                f"({r.aliases_naming_several_features} ambiguous aliases "
                f"refused rather than guessed)",
                file=sys.stderr,
            )

    covered = None
    if args.coverage:
        from mycoamr.variants import load_coverage, total_covered
        from mycoamr.zygosity import DEFAULT_WINDOW

        with open(args.coverage) as fh:
            covered, fmt = load_coverage(
                fh.read().splitlines(),
                fmt=args.coverage_format,
                window_size=args.loh_window or DEFAULT_WINDOW,
                contig_lengths=read_report.contig_lengths or None,
            )
        if not args.quiet:
            print(
                f"coverage: read as {fmt}; {total_covered(covered):,} bp "
                f"covered across {len(covered)} contig(s)",
                file=sys.stderr,
            )

    loh_report = None
    loh_map = None
    if args.loh:
        from mycoamr.panels import get_panel
        from mycoamr.zygosity import DEFAULT_WINDOW, LOHMap
        from mycoamr.zygosity import scan as loh_scan

        panel = get_panel(args.species)
        loh_report = loh_scan(
            variants,
            args.species,
            contig_lengths=read_report.contig_lengths or None,
            ploidy=panel.ploidy if panel is not None else 2,
            window_size=args.loh_window or DEFAULT_WINDOW,
            covered_regions=covered,
        )
        loh_map = LOHMap.from_report(loh_report)
        if not args.quiet:
            print(f"LOH: {loh_report.summary}", file=sys.stderr)

    phase_report = None
    if args.phase:
        from mycoamr.panels import canonical_gene as _canon
        from mycoamr.zygosity import analyse as phase_analyse

        panel_for_phase = get_panel_safe(args.species)
        names = (
            {g.name for g in panel_for_phase.genes}
            if panel_for_phase is not None
            else None
        )
        phase_report = phase_analyse(
            variants,
            names,
            lambda n: _canon(n, args.species),
        )
        if not args.quiet:
            print(f"phase: {phase_report.summary}", file=sys.stderr)
            if phase_report.trans:
                print(
                    f"note: {len(phase_report.trans)} gene(s) have no "
                    f"wild-type copy remaining (variants in trans), despite "
                    f"every call reading heterozygous.",
                    file=sys.stderr,
                )

    calls, annotation_report = annotate(
        variants,
        index,
        restrict_to_genes_of_interest=not args.all_genes,
        resolver=resolver,
        loh=loh_map,
    )

    if annotation_report.homozygous_by_loh and not args.quiet:
        print(
            f"note: {annotation_report.homozygous_by_loh} homozygous call(s) "
            f"fall in an LOH tract, so they likely became homozygous by "
            f"losing a haplotype rather than by two independent mutations.",
            file=sys.stderr,
        )

    if annotation_report.systematic_ids_resolved and not args.quiet:
        print(
            f"Resolved {annotation_report.systematic_ids_resolved} systematic "
            f"identifier(s) to gene names via CGD.",
            file=sys.stderr,
        )

    if (
        annotation_report.systematic_ids
        and not annotation_report.systematic_ids_resolved
        and not args.quiet
    ):
        print(
            f"warning: {annotation_report.systematic_ids} variant(s) carry "
            f"systematic feature ids (e.g. C5_00660C_A) instead of gene names. "
            f"Those cannot match and the result understates the sample. "
            f"Re-annotate with gene names.",
            file=sys.stderr,
        )

    context = ReportContext(
        isolate_id=args.isolate or vcf_path.stem,
        species=args.species,
        vcf_path=str(vcf_path),
        database="fungamr",
        database_release=release,
        thresholds=thresholds,
        coverage_path=args.coverage,
    )

    if args.format == "tsv":
        output = to_tsv(calls)
    elif args.format == "json":
        output = to_json(
            calls, context, read_report, annotation_report, loh_report,
            phase_report, loh_map=loh_map,
        )
    else:
        output = to_text(
            calls, context, read_report, annotation_report, loh_report,
            phase_report, loh_map=loh_map,
        )

    if args.output:
        Path(args.output).write_text(output, encoding="utf-8")
        if not args.quiet:
            print(f"Wrote {args.output}", file=sys.stderr)
    else:
        sys.stdout.write(output)

    return 0


def cmd_panel(args: argparse.Namespace) -> int:
    panel = get_panel(args.species)
    if panel is None:
        from mycoamr.panels import PANELS

        print(
            f"No curated panel for {args.species!r}.\n"
            f"Available: {', '.join(sorted(PANELS))}",
            file=sys.stderr,
        )
        return 1

    print(f"{panel.species} - {len(panel.genes)} genes")
    if panel.note:
        print(f"  {panel.note}")
    print()
    width = max(len(g.name) for g in panel.genes)
    for gene in panel.genes:
        flag = "" if gene.in_fungamr else "  [absent from FungAMR]"
        print(f"  {gene.name:<{width}}  {', '.join(sorted(gene.drug_classes))}{flag}")
        print(f"  {'':<{width}}  {gene.role}")
        print(f"  {'':<{width}}  {gene.source}")
        print()

    absent = panel.absent_from_fungamr()
    if absent:
        print(
            f"{len(absent)} panel gene(s) are not in FungAMR. Variants in them "
            f"are reported as novel rather than skipped, which is why the "
            f"panel exists."
        )
    return 0


def cmd_db(args: argparse.Namespace) -> int:
    records, release = _load_database(args.database, quiet=True)
    from collections import Counter

    print(f"FungAMR {release}")
    print(f"  licence : {fungamr.LICENSE}")
    print(f"  cite    : {fungamr.CITATION}")
    print(f"  cached  : {fungamr.cache_path()}")
    print(f"  records : {len(records):,}")
    print()

    directions = Counter(r.confidence.direction for r in records)
    print("  evidence direction:")
    for name, n in directions.most_common():
        print(f"    {name:12} {n:>7,}")
    print(
        "    note: most of this database is negative evidence - a record "
        "showing a mutation does NOT confer resistance."
    )
    print()

    if args.species:
        index = ResistanceIndex(records, args.species)
        print(f"  {args.species}: {len(index):,} records, {len(index.genes)} genes")
        for gene in sorted(index.genes):
            print(f"    {gene}")
    else:
        print("  top species:")
        for species, n in Counter(r.species for r in records).most_common(12):
            print(f"    {species:40} {n:>7,}")
    print()
    print(f"  {LICENCE_NOTE}")
    return 0


def cmd_thresholds(args: argparse.Namespace) -> int:
    print("Zygosity threshold presets\n")
    for name, preset in sorted(PRESETS.items()):
        default = "  (default)" if preset is DEFAULT else ""
        print(f"  {name}{default}")
        print(
            f"    hom_ref <= {preset.hom_ref_max} | "
            f"het {preset.het_min}-{preset.het_max} | "
            f"hom_alt >= {preset.hom_alt_min}"
        )
        print(f"    {preset.source}")
        print()
    print(
        "These are parameters, not constants. Scott et al. 2025 use two "
        "different windows in one paper; pick deliberately."
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="mycoamr",
        description=(
            "Zygosity-aware antifungal resistance annotation for diploid "
            "fungal pathogens."
        ),
        epilog=LICENCE_NOTE,
    )
    parser.add_argument("--version", action="version", version=f"mycoamr {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("annotate", help="annotate a VCF")
    p.add_argument("vcf", help="input VCF (.vcf or .vcf.gz), annotated by SnpEff/VEP")
    p.add_argument(
        "--species", required=True, help='e.g. "Candida albicans"'
    )
    p.add_argument("--sample", help="sample column to read (default: the first)")
    p.add_argument("--isolate", help="isolate id for the report (default: filename)")
    p.add_argument("--database", help="local FungAMR TSV (default: fetch and cache)")
    p.add_argument(
        "--thresholds",
        choices=sorted(PRESETS),
        help="zygosity preset (default: scott2025-calling)",
    )
    p.add_argument(
        "--format", choices=("text", "tsv", "json"), default="text"
    )
    p.add_argument("-o", "--output", help="write to a file instead of stdout")
    p.add_argument(
        "--pass-only", action="store_true", help="drop variants failing filters"
    )
    p.add_argument(
        "--all-genes",
        action="store_true",
        help="report variants in every gene, not just panel and database genes",
    )
    p.add_argument(
        "--allow-info-af",
        action="store_true",
        help=(
            "permit INFO/AF as an allele fraction. Off by default because in "
            "most VCFs it is a population frequency, not this sample's "
            "fraction."
        ),
    )
    p.add_argument(
        "--cgd",
        nargs="?",
        const="fetch",
        help=(
            "resolve systematic identifiers (C5_00660C_A, orf19.922) via CGD. "
            "Pass a local feature table, or no value to fetch and cache it."
        ),
    )
    p.add_argument(
        "--loh",
        action="store_true",
        help=(
            "scan for loss-of-heterozygosity tracts. Needs a genome-wide VCF; "
            "refuses on a resistance-gene VCF rather than guessing."
        ),
    )
    p.add_argument(
        "--loh-window", type=int, default=None, help="LOH window size in bases"
    )
    p.add_argument(
        "--coverage",
        metavar="FILE",
        help=(
            "regions known to have read coverage, as a BED file or the "
            "output of 'samtools depth -a'. Without it, an LOH candidate "
            "holding no variants cannot be told apart from a region no read "
            "mapped to"
        ),
    )
    p.add_argument(
        "--coverage-format",
        choices=("auto", "bed", "depth"),
        default="auto",
        help="format of --coverage (default: detect)",
    )
    p.add_argument(
        "--phase",
        action="store_true",
        help=(
            "report compound heterozygosity: whether a wild-type copy of "
            "each gene remains. Uses phase from the VCF when present and "
            "says so when absent"
        ),
    )
    p.add_argument("-q", "--quiet", action="store_true")
    p.set_defaults(func=cmd_annotate)

    p = sub.add_parser("panel", help="show the curated genes for a species")
    p.add_argument("--species", default="Candida albicans")
    p.set_defaults(func=cmd_panel)

    p = sub.add_parser("db", help="summarise the resistance database")
    p.add_argument("--database", help="local FungAMR TSV (default: cached)")
    p.add_argument("--species", help="restrict the summary to one species")
    p.set_defaults(func=cmd_db)

    p = sub.add_parser("thresholds", help="list zygosity presets")
    p.set_defaults(func=cmd_thresholds)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (KeyError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except BrokenPipeError:
        return 0


if __name__ == "__main__":
    sys.exit(main())
