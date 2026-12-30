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
import json
import sys
from pathlib import Path
from typing import Any

from mycoamr import __version__
from mycoamr.annotate import ResistanceIndex, annotate
from mycoamr.databases import fungamr
from mycoamr.model import ResistanceRecord
from mycoamr.panels import get_panel
from mycoamr.panels.panel import Panel
from mycoamr.report.render import ReportContext, to_json, to_text, to_tsv
from mycoamr.variants import read_vcf
from mycoamr.zygosity.buffering import (
    DEFAULT_LOH_RESIDUAL_HET,
    DEFAULT_P_TRANS_UNRESOLVED,
    DEFAULT_TRANS_SWITCH_Q,
)
from mycoamr.zygosity.hmm import DEFAULT_MEAN_TRACT, DEFAULT_RESIDUAL_RATE
from mycoamr.zygosity.hmm import (
    DEFAULT_POSTERIOR as DEFAULT_LOH_POSTERIOR_THRESHOLD,
)
from mycoamr.zygosity.posterior import (
    DEFAULT_CONCENTRATION,
    DEFAULT_ERROR_RATE,
    DEFAULT_PRIORS,
    validate_posterior_parameters,
)
from mycoamr.zygosity.thresholds import DEFAULT, PRESETS, get_preset

LICENCE_NOTE = (
    "FungAMR is distributed under CC BY-NC-ND 4.0. It is downloaded "
    "unmodified to your own cache and transformed in memory; no derived copy "
    "is redistributed. Cite: " + fungamr.CITATION
)



def _asymptote_from_calibration(path: Path) -> float:
    """The measured trans asymptote from a ``mycoamr calibrate --json`` file.

    The asymptote is the flat model's ``p_trans`` -- the proportion of
    read-resolved pairs in *trans* -- which is the estimator the analysis plan
    registers and the one the paper's pooled figures are computed from. Not
    ``p_trans_adjacent``, which is the adjacent-site value and is roughly half
    of it.

    A file that does not carry the field is an error rather than a silent
    fallback: the point of passing a calibration is not to assume.
    """
    try:
        payload = json.loads(path.read_text())
    except (OSError, ValueError) as exc:
        raise ValueError(f"cannot read calibration {path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise ValueError(f"calibration {path} is not a JSON object")
    try:
        value = payload["fit"]["models"]["flat"]["p_trans"]
    except (KeyError, TypeError) as exc:
        raise ValueError(
            f"calibration {path} carries no fit.models.flat.p_trans; it may "
            "not be a `mycoamr calibrate --json` file"
        ) from exc
    asymptote = float(value)
    if not 0.0 <= asymptote <= 1.0:
        raise ValueError(
            f"calibration {path} gives a trans asymptote of {asymptote}, "
            "which is not a probability"
        )
    return asymptote


def _resolved_p_trans(args: Any) -> float:
    """The trans asymptote to use: measured if given, else the convention."""
    if args.buffering_calibration is not None:
        return _asymptote_from_calibration(args.buffering_calibration)
    return float(args.buffering_p_trans_unresolved)


def _load_database(
    path: str | None, quiet: bool
) -> tuple[list[ResistanceRecord], str]:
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


def get_panel_safe(species: str) -> Panel | None:
    from mycoamr.panels import get_panel

    return get_panel(species)


def cmd_annotate(args: argparse.Namespace) -> int:
    vcf_path = Path(args.vcf)
    if not vcf_path.exists():
        print(f"error: no such file: {vcf_path}", file=sys.stderr)
        return 2

    thresholds = get_preset(args.thresholds) if args.thresholds else DEFAULT

    want_zygosity_posterior = (
        args.zygosity_posterior or args.bayes_zyg_loh or args.buffering
    )
    want_loh_posterior = (
        args.loh_posterior or args.bayes_zyg_loh or args.buffering
    )
    normalised_priors = DEFAULT_PRIORS
    if want_zygosity_posterior:
        normalised_priors = validate_posterior_parameters(
            tuple(args.posterior_priors),
            args.posterior_error_rate,
            args.posterior_concentration,
        )
    if want_loh_posterior:
        if args.loh_hmm_mean_tract <= 0:
            raise ValueError("loh_hmm_mean_tract must be a positive integer")
        if not 0.0 <= args.loh_hmm_residual_rate < 1.0:
            raise ValueError(
                "loh_hmm_residual_rate must be in [0, 1), got "
                f"{args.loh_hmm_residual_rate}"
            )
        if not 0.0 < args.loh_hmm_posterior_threshold < 1.0:
            raise ValueError(
                "loh_hmm_posterior_threshold must be in (0, 1), got "
                f"{args.loh_hmm_posterior_threshold}"
            )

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

    loh_hmm_report = None
    if want_loh_posterior:
        from mycoamr.zygosity import scan_hmm as loh_hmm_scan
        from mycoamr.zygosity.hmm import DEFAULT_WINDOW as HMM_DEFAULT_WINDOW

        posterior_window = args.loh_window or HMM_DEFAULT_WINDOW
        panel_for_hmm = get_panel_safe(args.species)
        loh_hmm_report = loh_hmm_scan(
            variants,
            args.species,
            contig_lengths=read_report.contig_lengths or None,
            ploidy=panel_for_hmm.ploidy if panel_for_hmm is not None else 2,
            window_size=posterior_window,
            covered_regions=covered,
            mean_tract=args.loh_hmm_mean_tract,
            residual_rate=args.loh_hmm_residual_rate,
            posterior_threshold=args.loh_hmm_posterior_threshold,
        )
        if not args.quiet:
            print(f"LOH posterior: {loh_hmm_report.summary}", file=sys.stderr)
    else:
        posterior_window = args.loh_window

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
        zygosity_posterior=want_zygosity_posterior,
        loh_posterior=want_loh_posterior,
        posterior_priors=normalised_priors,
        posterior_error_rate=args.posterior_error_rate,
        posterior_concentration=args.posterior_concentration,
        loh_hmm_report=loh_hmm_report,
        buffering=args.buffering,
        buffering_loh_residual_het=args.buffering_loh_residual_het,
        buffering_p_trans_unresolved=_resolved_p_trans(args),
        buffering_trans_q=(
            None if args.no_buffering_trans_model else args.buffering_trans_q
        ),
        buffering_trans_block_bp=args.buffering_trans_block_bp,
    )

    if (want_zygosity_posterior or want_loh_posterior) and not args.quiet:
        posterior_notes = []
        if want_zygosity_posterior:
            posterior_notes.append(
                f"zygosity posterior assessed for "
                f"{annotation_report.zygosity_posterior_assessed} call(s)"
            )
        if want_loh_posterior:
            posterior_notes.append(
                f"LOH posterior assessed for "
                f"{annotation_report.loh_posterior_assessed} call(s)"
            )
        print("; ".join(posterior_notes) + ".", file=sys.stderr)

    if args.buffering and not args.quiet:
        print(
            f"P(no wild-type copy) assessed for "
            f"{annotation_report.buffering_assessed} call(s).",
            file=sys.stderr,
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
        zygosity_posterior=want_zygosity_posterior,
        loh_posterior=want_loh_posterior,
        posterior_priors=normalised_priors,
        posterior_error_rate=args.posterior_error_rate,
        posterior_concentration=args.posterior_concentration,
        loh_posterior_window=posterior_window if want_loh_posterior else None,
        loh_hmm_mean_tract=args.loh_hmm_mean_tract,
        loh_hmm_residual_rate=args.loh_hmm_residual_rate,
        loh_hmm_posterior_threshold=args.loh_hmm_posterior_threshold,
        buffering=args.buffering,
        buffering_loh_residual_het=args.buffering_loh_residual_het,
        buffering_p_trans_unresolved=_resolved_p_trans(args),
        buffering_trans_q=(
            None if args.no_buffering_trans_model else args.buffering_trans_q
        ),
        buffering_trans_block_bp=args.buffering_trans_block_bp,
    )

    if args.format == "tsv":
        output = to_tsv(calls)
    elif args.format == "json":
        output = to_json(
            calls, context, read_report, annotation_report, loh_report,
            phase_report, loh_map=loh_map, loh_hmm_report=loh_hmm_report,
        )
    else:
        output = to_text(
            calls, context, read_report, annotation_report, loh_report,
            phase_report, loh_map=loh_map, loh_hmm_report=loh_hmm_report,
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


def cmd_calibrate(args: argparse.Namespace) -> int:
    """Measure this isolate's own trans prior, or re-read a stored one."""
    import json as _json

    from mycoamr.zygosity.calibrate import (
        REFERENCE_P_TRANS_ADJACENT,
        REFERENCE_P_TRANS_ADJACENT_DIVERGENT,
        calibrate_trans_prior,
        calibration_from_measurement,
    )

    if args.from_measurement:
        with open(args.from_measurement, encoding="utf-8") as fh:
            stored = _json.load(fh)
        # published artifacts nest the measurement under "trans_prior"
        measurement = stored.get("trans_prior") or stored
        result = calibration_from_measurement(measurement, subset=args.subset)
    else:
        if not (args.bam and args.vcf and args.ref):
            raise ValueError(
                "--bam, --vcf and --ref are all required unless "
                "--from-measurement is given"
            )
        result = calibrate_trans_prior(
            args.bam,
            args.vcf,
            args.ref,
            subset=args.subset,
            max_distance=args.max_distance,
            max_steps=args.max_steps,
            min_reads=args.min_reads,
            min_majority=args.min_majority,
            min_base_qual=args.min_base_qual,
            min_map_qual=args.min_map_qual,
            jobs=args.jobs,
            no_baq=args.no_baq,
        )

    if args.out:
        payload = {
            "p_trans_adjacent": result.p_trans_adjacent,
            "resolved_fraction": result.resolved_fraction,
            "best_model": result.best_model,
            "q_per_step": result.q_per_step,
            "subset": result.subset,
            "n_resolved_pairs": result.n_resolved_pairs,
            "n_ambiguous_pairs": result.n_ambiguous_pairs,
            "n_insufficient_pairs": result.n_insufficient_pairs,
            "n_het_sites": result.n_het_sites,
            "warnings": list(result.warnings),
            "measurement": result.measurement,
            "fit": result.fit,
        }
        with open(args.out, "w", encoding="utf-8") as fh:
            _json.dump(payload, fh, indent=1)

    if args.json:
        print(
            _json.dumps(
                {
                    "p_trans_adjacent": result.p_trans_adjacent,
                    "resolved_fraction": result.resolved_fraction,
                    "best_model": result.best_model,
                    "q_per_step": result.q_per_step,
                    "warnings": list(result.warnings),
                },
                indent=1,
            )
        )
        return 1 if result.warnings else 0

    print("Calibrated trans prior\n")
    print(f"  p_trans_given_het   {result.p_trans_adjacent:.4f}")
    print(f"  resolved fraction   {result.resolved_fraction:.1%}")
    print(
        f"  pairs               {result.n_resolved_pairs} resolved, "
        f"{result.n_ambiguous_pairs} ambiguous, "
        f"{result.n_insufficient_pairs} insufficient"
    )
    print(f"  heterozygous sites  {result.n_het_sites}")
    print(f"  best switch model   {result.best_model}", end="")
    print(f" (q={result.q_per_step:.4f})" if result.q_per_step else "")
    print()
    print("  For orientation, the packaged measurements put eight")
    print(
        f"  laboratory-adjacent isolates near "
        f"{REFERENCE_P_TRANS_ADJACENT} and one divergent clinical"
    )
    print(f"  isolate at {REFERENCE_P_TRANS_ADJACENT_DIVERGENT}.")
    print()
    if result.warnings:
        for warning in result.warnings:
            print(f"  WARNING: {warning}")
        print()
    print("  Use it as:")
    print("    from mycoamr import BufferingPartner, p_no_wild_type_copy")
    print(
        f"    partner = BufferingPartner(het_probability=0.98, "
        f"p_trans_given_het={result.p_trans_adjacent:.4f})"
    )
    return 1 if result.warnings else 0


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
    p.add_argument(
        "--zygosity-posterior",
        action="store_true",
        help=(
            "attach the beta-binomial zygosity posterior "
            "P(AA),P(Aa),P(aa) to every call, computed from retained "
            "read counts (AD/AO+RO/DP4) when present. Parameters are "
            "recorded in JSON provenance."
        ),
    )
    p.add_argument(
        "--loh-posterior",
        action="store_true",
        help=(
            "attach the coverage-aware LOH HMM posterior P(LOH) to "
            "every call. Runs the HMM even without --loh; --coverage "
            "and --loh-window apply. Refuses (missing posteriors) "
            "when the VCF cannot support it."
        ),
    )
    p.add_argument(
        "--bayes-zyg-loh",
        action="store_true",
        help=(
            "enable both --zygosity-posterior and --loh-posterior "
            "(the examples/bayes_zyg_loh.py combination, in the "
            "core report)"
        ),
    )
    p.add_argument(
        "--buffering",
        action="store_true",
        help=(
            "attach P(no wild-type copy) to every call: the joint of "
            "the zygosity posterior, the LOH HMM posterior as a "
            "genotype prior, and phase with same-gene partners "
            "(implies --zygosity-posterior and --loh-posterior)"
        ),
    )
    p.add_argument(
        "--buffering-loh-residual-het",
        type=float,
        default=DEFAULT_LOH_RESIDUAL_HET,
        help=(
            "P(heterozygous | LOH) residual in the joint prior "
            f"(default: {DEFAULT_LOH_RESIDUAL_HET})"
        ),
    )
    trans_prior = p.add_mutually_exclusive_group()
    trans_prior.add_argument(
        "--buffering-p-trans-unresolved",
        type=float,
        default=DEFAULT_P_TRANS_UNRESOLVED,
        help=(
            "asymptote of the trans probability for an unphased same-gene "
            f"partner (default: {DEFAULT_P_TRANS_UNRESOLVED}, the "
            "random-assignment convention, which every genome measured so far "
            "contradicts -- prefer --buffering-calibration)"
        ),
    )
    trans_prior.add_argument(
        "--buffering-calibration",
        type=Path,
        default=None,
        metavar="JSON",
        help=(
            "read the trans asymptote from a `mycoamr calibrate --json` file "
            "for this genome instead of assuming one; mutually exclusive with "
            "--buffering-p-trans-unresolved"
        ),
    )
    p.add_argument(
        "--buffering-trans-q",
        type=float,
        default=DEFAULT_TRANS_SWITCH_Q,
        help=(
            "measured block-switch probability per het-site step for "
            "unphased partners (default: "
            f"{DEFAULT_TRANS_SWITCH_Q}; see --no-buffering-trans-model "
            "for the flat asymptote)"
        ),
    )
    p.add_argument(
        "--buffering-trans-block-bp",
        type=float,
        default=None,
        help=(
            "optional per-bp block-switch mean length for unphased "
            "partners (default: none, per-step term only)"
        ),
    )
    p.add_argument(
        "--no-buffering-trans-model",
        action="store_true",
        help=(
            "use the flat trans asymptote for unphased partners instead "
            "of the measured het-step model"
        ),
    )
    p.add_argument(
        "--posterior-priors",
        nargs=3,
        type=float,
        default=list(DEFAULT_PRIORS),
        metavar=("AA", "Aa", "aa"),
        help=f"zygosity posterior priors (default: {DEFAULT_PRIORS})",
    )
    p.add_argument(
        "--posterior-error-rate",
        type=float,
        default=DEFAULT_ERROR_RATE,
        help=f"alt fraction expected at a hom site (default: {DEFAULT_ERROR_RATE})",
    )
    p.add_argument(
        "--posterior-concentration",
        type=float,
        default=DEFAULT_CONCENTRATION,
        help=(
            "beta-binomial concentration; smaller allows more allelic "
            f"bias (default: {DEFAULT_CONCENTRATION})"
        ),
    )
    p.add_argument(
        "--loh-hmm-mean-tract",
        type=int,
        default=DEFAULT_MEAN_TRACT,
        help=f"LOH HMM prior mean tract length in bases (default: {DEFAULT_MEAN_TRACT})",
    )
    p.add_argument(
        "--loh-hmm-residual-rate",
        type=float,
        default=DEFAULT_RESIDUAL_RATE,
        help=(
            "LOH HMM heterozygosity rate relative to buffered "
            f"(default: {DEFAULT_RESIDUAL_RATE})"
        ),
    )
    p.add_argument(
        "--loh-hmm-posterior-threshold",
        type=float,
        default=DEFAULT_LOH_POSTERIOR_THRESHOLD,
        help=(
            "LOH HMM posterior needed to call a tract "
            f"(default: {DEFAULT_LOH_POSTERIOR_THRESHOLD})"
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

    p = sub.add_parser(
        "calibrate",
        help="measure this isolate's own trans prior from its reads",
        description=(
            "Measure P(trans | both heterozygous) on one isolate's own reads "
            "and report a prior to pass to BufferingPartner. The packaged "
            "default was measured on particular genomes and does not transfer "
            "unchanged: laboratory-adjacent isolates sit near 0.042 while a "
            "divergent clinical isolate measures 0.272, so a genome of unknown "
            "divergence should be calibrated rather than assumed. Requires "
            "samtools on PATH. Exits 1 if the measurement carries warnings."
        ),
    )
    p.add_argument("--bam", help="alignment to phase heterozygous pairs from")
    p.add_argument("--vcf", help="called variants for the same sample")
    p.add_argument("--ref", help="reference FASTA the BAM was mapped to")
    p.add_argument(
        "--from-measurement",
        metavar="JSON",
        help=(
            "re-summarise a stored measurement instead of reading a BAM; "
            "accepts the published trans-prior artifacts"
        ),
    )
    p.add_argument(
        "--subset",
        choices=("genomewide", "same_gene_coding"),
        default="genomewide",
        help=(
            "which measured pairs to fit; genomewide is the default and the "
            "subset the published values use (default: %(default)s)"
        ),
    )
    p.add_argument("--max-distance", type=int, default=600,
                   help="bp window for a pair (long reads: 20000)")
    p.add_argument("--max-steps", type=int, default=8)
    p.add_argument("--min-reads", type=int, default=5)
    p.add_argument("--min-majority", type=float, default=0.8)
    p.add_argument("--min-base-qual", type=int, default=20,
                   help="relax for ONT (default: %(default)s)")
    p.add_argument("--min-map-qual", type=int, default=20)
    p.add_argument("--jobs", type=int, default=1,
                   help="chromosomes in parallel; keep low on deep long-read BAMs")
    p.add_argument("--no-baq", action="store_true",
                   help="pass -B to samtools mpileup; required for long reads")
    p.add_argument("--out", help="write the full result as JSON")
    p.add_argument("--json", action="store_true", help="print the summary as JSON")
    p.set_defaults(func=cmd_calibrate)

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
