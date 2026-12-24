"""Matching called variants against resistance databases.

This is where the package's argument lives, so it is worth stating what the
matching does and does not claim.

**Gene names are resolved on both sides.** A VCF annotated against a
*C. albicans* reference may name the gene ``ERG11``; FungAMR may record the
same gene as ``Cyp51``. Matching the raw strings misses it. Both sides go
through :mod:`mycoamr.panels.genes`, which is species-scoped so that
*A. fumigatus* ``Cyp51A`` and ``Cyp51B`` are never conflated.

**Zygosity is attached, never consumed.** A heterozygous match and a
homozygous match produce the same database hit but are not the same finding.
FungAMR has no zygosity column — its evidence was largely gathered in
engineered haploid or homozygous backgrounds — so a heterozygous variant
matching a resistance record inherits an unstated assumption. That is recorded
as a caveat on the call rather than resolved, because resolving it would mean
inventing information the source does not contain.

**A variant with no match is a result.** ERG251 was shown in 2025 to drive
azole tolerance and has zero rows in FungAMR. A pipeline that reports only
database hits would have shown nothing for the isolates in that study. Novel
variants in genes the database knows about are therefore reported explicitly.
"""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass, field, replace
from enum import Enum
from typing import Protocol

from mycoamr.model import (
    Call,
    Phenotype,
    ResistanceRecord,
    Substitution,
    Zygosity,
)
from mycoamr.panels.genes import (
    ambiguous_attribution,
    canonical_gene,
    is_aneuploidy_record,
    looks_like_systematic_id,
)
from mycoamr.panels.panel import get_panel
from mycoamr.variants.vcf import Variant
from mycoamr.zygosity.buffering import (
    DEFAULT_LOH_RESIDUAL_HET,
    DEFAULT_P_TRANS_UNRESOLVED,
    DEFAULT_TRANS_SWITCH_Q,
    buffering_estimates,
)
from mycoamr.zygosity.hmm import HMMReport
from mycoamr.zygosity.loh import LOHMap
from mycoamr.zygosity.posterior import (
    DEFAULT_CONCENTRATION,
    DEFAULT_ERROR_RATE,
    DEFAULT_PRIORS,
    posterior_for_variant,
    validate_posterior_parameters,
)


class GeneResolverLike(Protocol):
    """What :func:`annotate` needs from a gene resolver.

    A Protocol rather than the concrete class, so a caller can supply any
    mapping from a called gene name to a canonical one without importing
    the CGD machinery or its 4 MB feature table.
    """

    def gene_name_for(self, name: str) -> str | None:
        ...


class Caveat(str, Enum):
    """A reason a match is less certain than it appears.

    Caveats are attached to calls rather than used to filter them. A user who
    wants only unambiguous calls can filter; a user who never sees the caveat
    cannot.
    """

    HETEROZYGOUS_EVIDENCE_GAP = "heterozygous_evidence_gap"
    HAPLOID_GENOTYPE_CALL = "haploid_genotype_call"
    COMBINATION_INCOMPLETE = "combination_incomplete"
    INTERMEDIATE_AF_IN_HAPLOID = "intermediate_af_in_haploid"
    HOMOZYGOUS_BY_LOH = "homozygous_by_loh"
    NO_WILD_TYPE_COPY = "no_wild_type_copy"
    COMPOUND_HET_PHASE_UNKNOWN = "compound_het_phase_unknown"
    IN_LOH_TRACT = "in_loh_tract"
    ZYGOSITY_UNKNOWN = "zygosity_unknown"
    AF_NOT_MEASURED = "af_not_measured"
    POSSIBLE_MINOR_POPULATION = "possible_minor_population"
    CONFLICTING_EVIDENCE = "conflicting_evidence"
    FAILED_FILTERS = "failed_filters"
    AMBIGUOUS_GENE_ATTRIBUTION = "ambiguous_gene_attribution"

    @property
    def explanation(self) -> str:
        return _CAVEAT_TEXT[self]


_CAVEAT_TEXT = {
    Caveat.HETEROZYGOUS_EVIDENCE_GAP: (
        "Variant is heterozygous, but the matched evidence carries no zygosity "
        "and was largely gathered in haploid or homozygous backgrounds. The "
        "phenotype of the heterozygous state is not established by this match."
    ),
    Caveat.NO_WILD_TYPE_COPY: (
        "Another heterozygous variant in this gene lies on the opposite "
        "haplotype, so no wild-type copy of the gene remains. For a "
        "loss-of-function mechanism that is equivalent to a homozygous "
        "genotype, even though every individual call here reads heterozygous."
    ),
    Caveat.COMPOUND_HET_PHASE_UNKNOWN: (
        "This gene carries more than one heterozygous variant and the input "
        "is unphased, so it cannot be said whether a wild-type copy remains. "
        "In cis one intact copy remains; in trans none does. Read-backed or "
        "long-read phasing would settle it."
    ),
    Caveat.HOMOZYGOUS_BY_LOH: (
        "This homozygous variant sits inside a loss-of-heterozygosity tract, "
        "so it most likely became homozygous by losing the other haplotype "
        "rather than by mutating twice. In C. albicans that is a documented "
        "route to azole resistance, and it is the event that removes the "
        "buffering the heterozygous state had."
    ),
    Caveat.IN_LOH_TRACT: (
        "This variant sits inside a loss-of-heterozygosity tract."
    ),
    Caveat.INTERMEDIATE_AF_IN_HAPLOID: (
        "This species is haploid, so an intermediate allele fraction is not a "
        "heterozygous genotype. It indicates a mixed infection, a "
        "subpopulation, or a diploid or aneuploid sector - clinically a "
        "different question from a heterozygous variant in a diploid."
    ),
    Caveat.COMBINATION_INCOMPLETE: (
        "Database records for this mutation require other mutations that this "
        "sample does not carry, so their evidence does not apply. The "
        "canonical case is Aspergillus fumigatus Cyp51A, where neither the "
        "TR34 promoter repeat nor L98H confers resistance alone."
    ),
    Caveat.HAPLOID_GENOTYPE_CALL: (
        "The caller reported a single allele for a diploid organism. The "
        "zygosity here was recovered from read depths, but a haploid "
        "genotype field suggests the whole VCF was produced in haploid "
        "mode, so other variants in it may have been collapsed."
    ),
    Caveat.ZYGOSITY_UNKNOWN: (
        "Zygosity could not be determined. In a diploid this usually means the "
        "caller reported a collapsed genotype or no allelic depths."
    ),
    Caveat.AF_NOT_MEASURED: (
        "Allele fraction was inferred from the genotype rather than measured "
        "from reads, so it reflects the caller's conclusion, not the data."
    ),
    Caveat.POSSIBLE_MINOR_POPULATION: (
        "Allele fraction is too low for a balanced heterozygote but too high "
        "to dismiss; may be a subclonal or minor population."
    ),
    Caveat.CONFLICTING_EVIDENCE: (
        "Matched records disagree on direction: some report resistance, others "
        "report no effect. The disagreement is reported, not resolved."
    ),
    Caveat.FAILED_FILTERS: "Variant did not pass VCF filters.",
    Caveat.AMBIGUOUS_GENE_ATTRIBUTION: (
        "The source could not say which gene carried this mutation. It named "
        "several candidates, and this record is indexed under each of them, "
        "so the match is to one of the genes the source named rather than to "
        "an attribution it made. Echinocandin resistance reported against "
        "'FKS' in a species with Fks1 and Fks2 paralogues is the usual case."
    ),
}


@dataclass(frozen=True)
class AnnotatedCall:
    """A :class:`Call` with its caveats and provenance.

    Wraps rather than replaces ``Call`` so the core model stays free of
    matching concerns.
    """

    call: Call
    variant: Variant
    caveats: frozenset[Caveat] = frozenset()
    canonical_gene: str = ""
    drugs: frozenset[str] = frozenset()
    requires_more: tuple[ResistanceRecord, ...] = ()

    @property
    def zygosity(self) -> Zygosity:
        return self.call.zygosity

    @property
    def zygosity_posterior(self) -> tuple[float, float, float] | None:
        """``(P(AA), P(Aa), P(aa))`` for this call, or ``None``."""
        return self.call.zygosity_posterior

    @property
    def loh_posterior(self) -> float | None:
        """HMM ``P(LOH)`` at this call's position, or ``None``."""
        return self.call.loh_posterior

    @property
    def p_no_wild_type_copy(self) -> float | None:
        """Joint ``P(no wild-type copy remains)``, or ``None``.

        See :mod:`mycoamr.zygosity.buffering`. ``None`` when buffering
        was not requested or no measured counts support a posterior.
        """
        return self.call.p_no_wild_type_copy

    @property
    def is_novel(self) -> bool:
        return self.call.is_novel

    @property
    def phenotypes(self) -> set[Phenotype]:
        return self.call.phenotypes

    @property
    def known_only_in_combination(self) -> bool:
        """True when the mutation is catalogued, but only with partners absent here.

        Distinct from novel: the database does describe this mutation, just
        not on its own. Reporting it as novel would hide that; reporting it as
        a plain match would lend it evidence it has not earned.
        """
        return not self.call.matched and bool(self.requires_more)

    @property
    def missing_partners(self) -> frozenset[str]:
        """Co-required mutations this sample lacks."""
        out: set[str] = set()
        for rec in self.requires_more:
            out.update(rec.co_mutations)
        return frozenset(out)

    @property
    def best_evidence(self) -> ResistanceRecord | None:
        """The matched record with the strongest resistance evidence.

        Strength 1 is strongest. Returns ``None`` when nothing matched, and
        ignores sensitivity records: "the strongest evidence" of resistance is
        not meaningful for a record showing no effect.
        """
        resistance = [
            r for r in self.call.matched if r.confidence.direction == "resistance"
        ]
        if not resistance:
            return None
        return min(resistance, key=lambda r: r.confidence.strength)

    def explain(self) -> str:
        """One-paragraph account of the call, suitable for a report."""
        gene = self.canonical_gene or self.call.gene
        parts = [f"{gene} {self.call.mutation} ({self.zygosity.value})"]
        if self.call.allele_fraction is not None:
            parts.append(
                f"allele fraction {self.call.allele_fraction:.2f} "
                f"from {self.variant.af_source.value}"
            )
        if self.call.zygosity_posterior is not None:
            aa, het, alt = self.call.zygosity_posterior
            parts.append(
                f"zygosity posterior AA/Aa/aa {aa:.3f}/{het:.3f}/{alt:.3f}"
            )
        if self.call.loh_posterior is not None:
            parts.append(f"LOH posterior {self.call.loh_posterior:.3f}")
        if self.call.p_no_wild_type_copy is not None:
            parts.append(
                f"P(no wild-type copy) {self.call.p_no_wild_type_copy:.3f}"
            )
        if self.is_novel:
            parts.append("not described in the database")
        else:
            best = self.best_evidence
            if best is not None:
                parts.append(
                    f"{len(self.call.matched)} record(s); strongest resistance "
                    f"evidence {best.confidence.score} ({best.confidence.meaning})"
                )
            else:
                parts.append(
                    f"{len(self.call.matched)} record(s), all reporting no "
                    f"resistance effect"
                )
        for caveat in sorted(self.caveats, key=lambda c: c.value):
            parts.append(caveat.explanation)
        return ". ".join(parts) + "."


@dataclass
class AnnotationReport:
    """What annotation produced, and what it could not."""

    species: str
    variants_in: int = 0
    calls_out: int = 0
    matched: int = 0
    novel_in_known_gene: int = 0
    novel_in_panel_gene_absent_from_db: int = 0
    systematic_ids: int = 0
    systematic_ids_resolved: int = 0
    known_only_in_combination: int = 0
    in_loh_tract: int = 0
    homozygous_by_loh: int = 0
    no_consequence: int = 0
    gene_not_in_database: int = 0
    heterozygous: int = 0
    zygosity_unknown: int = 0
    zygosity_posterior_assessed: int = 0
    loh_posterior_assessed: int = 0
    buffering_assessed: int = 0
    caveat_counts: dict[str, int] = field(default_factory=dict)

    @property
    def interpretable(self) -> int:
        """Calls that matched or are novel in a gene the database knows."""
        return self.matched + self.novel_in_known_gene


class ResistanceIndex:
    """A species-filtered, gene-resolved index over resistance records.

    Built once and reused across samples: loading and indexing FungAMR costs
    far more than annotating a single VCF.
    """

    def __init__(self, records: list[ResistanceRecord], species: str) -> None:
        self.species = species
        self._by_gene_mutation: dict[tuple[str, str], list[ResistanceRecord]] = (
            defaultdict(list)
        )
        self._genes: set[str] = set()
        self._records = 0

        #: Keys that gained a record from a token naming more than one
        #: candidate gene, and keys that a source attributed directly. Both
        #: are needed: Fks1 S629P holds 112 records of which only 4 come from
        #: an ambiguous token, so the match does not rest on the ambiguity.
        #: Fks2 S629P holds 4, all of them ambiguous, and without the
        #: expansion it would hold none.
        self._ambiguous: set[tuple[str, str]] = set()
        self._direct: set[tuple[str, str]] = set()
        #: Records dropped because the token was not a gene name.
        self.aneuploidy_records = 0

        wanted = species.strip().lower()
        for rec in records:
            if rec.species.strip().lower() != wanted:
                continue
            # A chromosome list with a Trisomy mutation is an aneuploidy
            # observation, not a gene record, and must not enter a gene index.
            if is_aneuploidy_record(rec.gene):
                self.aneuploidy_records += 1
                continue
            # A disjunctive token is indexed under every candidate, because
            # dropping it loses the record and picking one invents a fact.
            # The ambiguity travels with it as a caveat.
            candidates = ambiguous_attribution(rec.gene)
            if candidates:
                for cand in candidates:
                    gene = canonical_gene(cand, rec.species)
                    self._genes.add(gene)
                    key = (gene, str(rec.mutation))
                    self._by_gene_mutation[key].append(rec)
                    self._ambiguous.add(key)
                self._records += 1
                continue
            gene = canonical_gene(rec.gene, rec.species)
            self._genes.add(gene)
            key = (gene, str(rec.mutation))
            self._by_gene_mutation[key].append(rec)
            self._direct.add(key)
            self._records += 1

    def attribution_is_ambiguous(self, gene: str, mutation: object) -> bool:
        """Whether a match rests on an attribution the source did not make.

        True only when every record for this gene and mutation came from a
        token naming several candidate genes. One direct attribution from any
        source is enough to make the match stand on its own, so a
        well-attested mutation is not flagged merely because one further
        paper was vague about which paralogue it had sequenced.
        """
        key = (canonical_gene(gene, self.species), str(mutation))
        return key in self._ambiguous and key not in self._direct

    def __len__(self) -> int:
        return self._records

    @property
    def genes(self) -> frozenset[str]:
        """Canonical gene names this database describes for the species."""
        return frozenset(self._genes)

    def knows_gene(self, gene: str) -> bool:
        return canonical_gene(gene, self.species) in self._genes

    def lookup(
        self, gene: str, mutation: Substitution | str
    ) -> tuple[ResistanceRecord, ...]:
        """Records for a gene and mutation, with the gene name resolved."""
        resolved = canonical_gene(gene, self.species)
        return tuple(self._by_gene_mutation.get((resolved, str(mutation)), ()))


def _caveats_for(
    variant: Variant,
    matched: tuple[ResistanceRecord, ...],
    zygosity: Zygosity,
    ploidy: int = 2,
    in_loh: bool = False,
    ambiguous_gene: bool = False,
) -> frozenset[Caveat]:
    out: set[Caveat] = set()

    if not variant.passed_filters:
        out.add(Caveat.FAILED_FILTERS)
    if not variant.af_source.is_measured:
        out.add(Caveat.AF_NOT_MEASURED)
    if variant.is_possible_minor_population:
        out.add(Caveat.POSSIBLE_MINOR_POPULATION)
    if zygosity is Zygosity.UNKNOWN:
        out.add(Caveat.ZYGOSITY_UNKNOWN)
    if zygosity is Zygosity.HETEROZYGOUS:
        if ploidy == 1:
            # Not a genotype in a haploid. Flag it instead of the diploid
            # evidence-gap caveat, which would be the wrong statement.
            out.add(Caveat.INTERMEDIATE_AF_IN_HAPLOID)
        elif matched:
            out.add(Caveat.HETEROZYGOUS_EVIDENCE_GAP)
    if variant.genotype and len(re.split(r"[/|]", variant.genotype)) == 1:
        out.add(Caveat.HAPLOID_GENOTYPE_CALL)

    if in_loh:
        if zygosity is Zygosity.HOMOZYGOUS_ALT:
            out.add(Caveat.HOMOZYGOUS_BY_LOH)
        else:
            out.add(Caveat.IN_LOH_TRACT)

    directions = {r.confidence.direction for r in matched}
    if len(directions) > 1:
        out.add(Caveat.CONFLICTING_EVIDENCE)

    if ambiguous_gene:
        out.add(Caveat.AMBIGUOUS_GENE_ATTRIBUTION)

    return frozenset(out)


def annotate(
    variants: list[Variant],
    index: ResistanceIndex,
    genes_of_interest: frozenset[str] | None = None,
    restrict_to_genes_of_interest: bool = True,
    resolver: GeneResolverLike | None = None,
    loh: LOHMap | None = None,
    *,
    zygosity_posterior: bool = False,
    loh_posterior: bool = False,
    posterior_priors: tuple[float, float, float] = DEFAULT_PRIORS,
    posterior_error_rate: float = DEFAULT_ERROR_RATE,
    posterior_concentration: float = DEFAULT_CONCENTRATION,
    loh_hmm_report: HMMReport | None = None,
    buffering: bool = False,
    buffering_loh_residual_het: float = DEFAULT_LOH_RESIDUAL_HET,
    buffering_p_trans_unresolved: float = DEFAULT_P_TRANS_UNRESOLVED,
    buffering_trans_q: float | None = DEFAULT_TRANS_SWITCH_Q,
    buffering_trans_block_bp: float | None = None,
) -> tuple[list[AnnotatedCall], AnnotationReport]:
    """Match variants against a resistance index.

    Args:
        variants: from :func:`mycoamr.variants.vcf.read_vcf`.
        index: a :class:`ResistanceIndex` for the sample's species.
        loh: tracts from :func:`mycoamr.zygosity.loh.scan`. A homozygous
            call inside a tract is flagged as homozygous-by-LOH, which is a
            different mechanism from two independent hits.
        resolver: an optional :class:`mycoamr.databases.cgd.GeneResolver`.
            Without one, systematic identifiers (``C5_00660C_A``,
            ``orf19.922``) cannot match and are only counted and warned
            about. With one, they are translated to gene names first.
        genes_of_interest: canonical gene names worth reporting even when the
            database has nothing for them. Defaults to the curated panel for
            the species, union the genes the database knows. Pass an empty set
            to rely on the database alone.
        restrict_to_genes_of_interest: when true, variants in genes outside
            that set are counted but not reported. A whole-genome VCF holds
            thousands of variants with no bearing on resistance, and reporting
            them all as "novel" would bury the ones that matter.
        zygosity_posterior: when true, attach the beta-binomial
            ``P(AA), P(Aa), P(aa)`` from each variant's actual read
            counts (see :func:`mycoamr.zygosity.posterior_for_variant`)
            to every call. Calls without usable counts — and calls in
            a haploid species, where a diploid posterior is not
            meaningful — carry ``None``. Parameters are validated up
            front and are meant to be recorded in report provenance
            by the caller.
        posterior_priors / posterior_error_rate / posterior_concentration:
            parameters of that posterior; see
            :mod:`mycoamr.zygosity.posterior`.
        loh_posterior: when true, attach the LOH HMM's per-window
            ``P(LOH)`` at each call's position.
        loh_hmm_report: the :class:`mycoamr.zygosity.HMMReport` to
            read those probabilities from, from
            :func:`mycoamr.zygosity.scan_hmm`. ``None`` (or a refused
            report) leaves every ``loh_posterior`` as ``None``:
            unassessed, not zero.
        buffering: when true, attach the joint
            ``p_no_wild_type_copy`` — P(no wild-type copy remains) —
            combining the zygosity posterior, the LOH posterior as a
            genotype prior, and phase with same-gene partners (see
            :mod:`mycoamr.zygosity.buffering`). Implies the genotype
            and LOH posteriors are attached as above. Partners are
            every annotated call in the same gene, matched or novel.
        buffering_loh_residual_het / buffering_p_trans_unresolved:
            the stated assumptions of that joint; see
            :data:`mycoamr.zygosity.DEFAULT_LOH_RESIDUAL_HET` and
            :data:`mycoamr.zygosity.DEFAULT_P_TRANS_UNRESOLVED` (now the
            asymptote). ``buffering_trans_q`` /
            ``buffering_trans_block_bp`` are the measured block-switch
            model for unresolved partners, counted from this VCF's own
            heterozygous sites; ``buffering_trans_q=None`` restores the
            flat asymptote.

    Returns:
        ``(calls, report)``.

    Note:
        The default deliberately unions the panel with the database rather than
        using the database alone. A database-only annotator drops variants in
        genes it has never heard of — which silently discards *ERG251*, the
        gene shown in 2025 to drive azole tolerance and absent from FungAMR.
    """
    panel = get_panel(index.species)
    if genes_of_interest is None:
        panel_names = panel.names() if panel is not None else frozenset()
        genes_of_interest = frozenset(panel_names | index.genes)

    # Case-insensitively, because panels and FungAMR disagree on casing and a
    # set difference over raw strings would call a described gene "panel-only".
    # The C. tropicalis panel says ERG3 while FungAMR says Erg3, so the plain
    # difference reported five described genes as absent from the database --
    # the same class of silent name mismatch as the FCA1/FCY1 phase bug.
    _db_genes_upper = {g.upper() for g in index.genes}
    panel_only = (
        frozenset(g for g in panel.names() if g.upper() not in _db_genes_upper)
        if panel is not None
        else frozenset()
    )
    ploidy = panel.ploidy if panel is not None else 2
    loh = loh if loh is not None else LOHMap.unassessed()

    normalised_priors = DEFAULT_PRIORS
    if not isinstance(zygosity_posterior, bool):
        raise ValueError("zygosity_posterior must be a bool")
    if not isinstance(loh_posterior, bool):
        raise ValueError("loh_posterior must be a bool")
    if not isinstance(buffering, bool):
        raise ValueError("buffering must be a bool")
    if buffering:
        if not 0.0 <= buffering_loh_residual_het < 1.0:
            raise ValueError(
                "buffering_loh_residual_het must be in [0, 1), got "
                f"{buffering_loh_residual_het}"
            )
        if not 0.0 <= buffering_p_trans_unresolved <= 1.0:
            raise ValueError(
                "buffering_p_trans_unresolved must be in [0, 1], got "
                f"{buffering_p_trans_unresolved}"
            )
        if buffering_trans_q is not None and not (
            0.0 <= buffering_trans_q <= 0.5
        ):
            raise ValueError(
                "buffering_trans_q must be in [0, 0.5] or None, got "
                f"{buffering_trans_q}"
            )
        if buffering_trans_block_bp is not None and not (
            buffering_trans_block_bp > 0
        ):
            raise ValueError(
                "buffering_trans_block_bp must be positive or None, got "
                f"{buffering_trans_block_bp}"
            )
    if zygosity_posterior or buffering:
        normalised_priors = validate_posterior_parameters(
            posterior_priors,
            posterior_error_rate,
            posterior_concentration,
        )

    report = AnnotationReport(species=index.species, variants_in=len(variants))
    calls: list[AnnotatedCall] = []

    # First pass: every mutation called per gene. Needed before matching,
    # because whether a record's evidence applies depends on what else the
    # sample carries in that gene.
    mutations_by_gene: dict[str, set[str]] = defaultdict(set)
    for variant in variants:
        for consequence in variant.substitutions():
            gene = consequence.gene
            if looks_like_systematic_id(gene) and resolver is not None:
                translated = resolver.gene_name_for(gene)
                if translated:
                    gene = translated
            mutations_by_gene[canonical_gene(gene, index.species)].add(
                str(consequence.substitution)
            )

    for variant in variants:
        consequences = variant.substitutions()
        if not consequences:
            report.no_consequence += 1
            continue

        # One variant may be annotated against several transcripts. Deduplicate
        # on (resolved gene, substitution) so a single change in a gene with
        # several transcripts is one call, not several.
        seen: set[tuple[str, str]] = set()

        for consequence in consequences:
            substitution = consequence.substitution
            assert substitution is not None  # guaranteed by substitutions()

            gene_as_called = consequence.gene
            if looks_like_systematic_id(gene_as_called) and resolver is not None:
                translated = resolver.gene_name_for(gene_as_called)
                if translated:
                    gene_as_called = translated
                    report.systematic_ids_resolved += 1

            resolved = canonical_gene(gene_as_called, index.species)
            key = (resolved, str(substitution))
            if key in seen:
                continue
            seen.add(key)

            all_hits = index.lookup(gene_as_called, substitution)
            present = mutations_by_gene.get(resolved, set())
            matched = tuple(r for r in all_hits if r.satisfied_by(present))
            requires_more = tuple(
                r for r in all_hits if not r.satisfied_by(present)
            )
            of_interest = resolved.upper() in {g.upper() for g in genes_of_interest}

            # An annotator run against the CGD reference emits systematic
            # feature names, not gene names. Counted so the report can say so
            # loudly: otherwise every match fails and the run looks clean.
            if looks_like_systematic_id(consequence.gene):
                report.systematic_ids += 1

            if matched:
                report.matched += 1
            elif requires_more:
                report.known_only_in_combination += 1
            else:
                if not of_interest:
                    report.gene_not_in_database += 1
                    if restrict_to_genes_of_interest:
                        continue
                elif resolved.upper() in {g.upper() for g in panel_only}:
                    # The case the panel exists for: a gene the literature
                    # implicates but the database does not describe at all.
                    report.novel_in_panel_gene_absent_from_db += 1
                else:
                    report.novel_in_known_gene += 1

            zygosity = variant.zygosity
            in_loh = loh.contains(variant.chrom, variant.pos)
            caveats = _caveats_for(
                variant,
                matched,
                zygosity,
                ploidy,
                in_loh,
                ambiguous_gene=bool(matched)
                and index.attribution_is_ambiguous(resolved, substitution),
            )
            if requires_more:
                caveats = caveats | {Caveat.COMBINATION_INCOMPLETE}

            call_zygosity_posterior: tuple[float, float, float] | None = None
            if (zygosity_posterior or buffering) and ploidy >= 2:
                posterior = posterior_for_variant(
                    variant,
                    priors=normalised_priors,
                    error_rate=posterior_error_rate,
                    concentration=posterior_concentration,
                )
                if posterior is not None:
                    call_zygosity_posterior = posterior.as_tuple()
                    report.zygosity_posterior_assessed += 1

            call_loh_posterior: float | None = None
            if (loh_posterior or buffering) and loh_hmm_report is not None:
                call_loh_posterior = loh_hmm_report.loh_probability(
                    variant.chrom, variant.pos
                )
                if call_loh_posterior is not None:
                    report.loh_posterior_assessed += 1

            call = Call(
                gene=gene_as_called,
                mutation=substitution,
                zygosity=zygosity,
                allele_fraction=variant.allele_fraction,
                matched=matched,
                in_known_loh_region=in_loh,
                zygosity_posterior=call_zygosity_posterior,
                loh_posterior=call_loh_posterior,
            )
            calls.append(
                AnnotatedCall(
                    call=call,
                    variant=variant,
                    caveats=caveats,
                    canonical_gene=resolved,
                    drugs=frozenset(r.drug for r in matched if r.drug),
                    requires_more=requires_more,
                )
            )

            if in_loh:
                report.in_loh_tract += 1
                if zygosity is Zygosity.HOMOZYGOUS_ALT:
                    report.homozygous_by_loh += 1

            if zygosity is Zygosity.HETEROZYGOUS:
                report.heterozygous += 1
            elif zygosity is Zygosity.UNKNOWN:
                report.zygosity_unknown += 1
            for caveat in caveats:
                report.caveat_counts[caveat.value] = (
                    report.caveat_counts.get(caveat.value, 0) + 1
                )

    if buffering:
        # Second pass: phase partners are other calls in the same gene,
        # which only exist once every call has been built. The joint
        # itself lives in mycoamr.zygosity.buffering; here it is attached
        # to the calls so every rendering carries it.
        het_positions: dict[str, list[int]] = defaultdict(list)
        for variant in variants:
            if variant.zygosity is Zygosity.HETEROZYGOUS:
                het_positions[variant.chrom].append(variant.pos)
        for positions in het_positions.values():
            positions.sort()
        estimates = buffering_estimates(
            calls,
            loh_hmm_report,
            partner_calls=calls,
            priors=normalised_priors,
            error_rate=posterior_error_rate,
            concentration=posterior_concentration,
            loh_residual_het=buffering_loh_residual_het,
            p_trans_unresolved=buffering_p_trans_unresolved,
            trans_q=buffering_trans_q,
            trans_block_bp=buffering_trans_block_bp,
            het_positions=dict(het_positions),
            ploidy=ploidy,
        )
        for i, (annotated, estimate) in enumerate(
            zip(calls, estimates, strict=True)
        ):
            if estimate.probability is None:
                continue
            calls[i] = replace(
                annotated,
                call=replace(
                    annotated.call,
                    p_no_wild_type_copy=estimate.probability,
                ),
            )
            report.buffering_assessed += 1

    report.calls_out = len(calls)
    return calls, report
