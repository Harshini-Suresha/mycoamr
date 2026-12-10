"""Candida Genome Database identifier mapping.

Resolves the identifiers an annotator actually emits — ``C5_00660C_A``,
``orf19.922`` — to gene names, using CGD's own chromosomal feature table
rather than a hand-written table.

Source: ``candidagenome.org/download/chromosomal_feature_files/``, verified
against genome version ``A22-s09-m01-r01``. Cite Skrzypek et al. 2017,
*Nucleic Acids Research* 45:D592 (doi:10.1093/nar/gkw924).

The file has no header; its 18 columns were read off the data. The first three
are what matter here:

======== ================= ==========================================
column   name              example
======== ================= ==========================================
1        feature_name      ``C5_00660C_A``
2        gene_name         ``ERG11``
3        aliases           ``orf19.8538|ERG16|CYP51|C5_00660C_B|...``
4        feature_type      ``ORF|Verified``
5        chromosome        ``Ca22chr5A_C_albicans_SC5314``
======== ================= ==========================================

**Aliases are not safe to invert naively.** In ``A22-s09-m01-r01`` there are
3,426 standard gene names against 80,486 alias entries, and:

- **261 aliases collide with the standard name of a different gene**
- **409 aliases point at more than one feature**

``ERG251`` is one of the collisions, and it is the gene that motivates this
whole package. It is the standard name of ``C4_01530C_A`` *and* an alias of
``ERG25`` (``CR_02370W_A``). A naive alias map resolves ``ERG251`` to
``ERG25`` and silently attributes the 2025 tolerance finding to the wrong
gene.

So resolution is ordered, and refuses rather than guesses:

1. an exact **standard gene name** always wins
2. then a **systematic feature name**, which is unique
3. then an **unambiguous alias**
4. an **ambiguous alias does not resolve** — the ambiguity is returned
"""

from __future__ import annotations

import urllib.request
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from platformdirs import user_cache_dir

from mycoamr.panels.genes import parse_systematic_name

#: Pinned genome version. CGD also publishes ``..._A22_current_...``, but a
#: moving target makes results irreproducible, so the version is explicit.
RELEASE = "A22-s09-m01-r01"

BASE_URL = (
    "http://www.candidagenome.org/download/chromosomal_feature_files/"
    "C_albicans_SC5314"
)

FEATURE_FILE = f"C_albicans_SC5314_version_{RELEASE}_chromosomal_feature.tab"

SOURCE_URL = f"{BASE_URL}/{FEATURE_FILE}"

CITATION = (
    "Skrzypek et al. 2017, Nucleic Acids Research 45:D592, "
    "doi:10.1093/nar/gkw924 (Candida Genome Database)"
)

#: CGD publishes no formal licence; it is described as freely available. The
#: same conservative pattern as FungAMR is used regardless — fetch at runtime
#: into the user's own cache, never vendor a copy into the distribution — so
#: the absence of stated terms cannot become a redistribution problem.
LICENSE = "not stated by CGD; treated as fetch-only, never redistributed"

MatchKind = Literal["standard_name", "systematic", "alias"]


@dataclass(frozen=True)
class Resolution:
    """How an identifier resolved."""

    query: str
    gene_name: str | None
    feature_name: str
    matched_as: MatchKind
    haplotype: str | None = None
    feature_type: str = ""

    @property
    def best_name(self) -> str:
        """The gene name if CGD has one, else the systematic feature name.

        Many verified features have no common gene name. Returning the
        systematic name is better than returning nothing, and better than
        inventing one.
        """
        return self.gene_name or self.feature_name


@dataclass(frozen=True)
class Ambiguous:
    """An identifier that names more than one gene.

    Returned instead of a guess. A caller that wants to proceed can inspect
    ``candidates``; a caller that does not gets a result it cannot mistake
    for a resolution.
    """

    query: str
    candidates: tuple[tuple[str, str | None], ...]

    def __len__(self) -> int:
        return len(self.candidates)


@dataclass(frozen=True)
class MappingReport:
    """What was loaded, and what was found to be ambiguous."""

    release: str
    features: int
    gene_names: int
    aliases: int
    aliases_colliding_with_a_standard_name: int
    aliases_naming_several_features: int


def cache_path(release: str = RELEASE) -> Path:
    """Where the unmodified upstream file is kept, in the user's own cache."""
    return Path(user_cache_dir("mycoamr")) / f"cgd_{release}_features.tab"


def fetch(release: str = RELEASE, force: bool = False) -> Path:
    """Download the feature table if it is not already cached."""
    dest = cache_path(release)
    if dest.exists() and not force:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = (
        SOURCE_URL
        if release == RELEASE
        else f"{BASE_URL}/C_albicans_SC5314_version_{release}"
        f"_chromosomal_feature.tab"
    )
    with urllib.request.urlopen(url) as resp, dest.open("wb") as fh:
        fh.write(resp.read())
    return dest


class GeneResolver:
    """Resolves CGD identifiers to gene names.

    Built from the feature table. Lookups are case-insensitive, and the
    Assembly 22 haplotype suffix is handled: ``C5_00660C_A``,
    ``C5_00660C_B`` and ``C5_00660C`` all reach the same locus, with the
    haplotype reported separately.
    """

    def __init__(self, path: Path | str | None = None, release: str = RELEASE):
        path = Path(path) if path is not None else fetch(release)
        self.release = release

        self._by_standard: dict[str, tuple[str, str]] = {}
        self._by_feature: dict[str, tuple[str, str, str]] = {}
        self._by_alias: dict[str, set[tuple[str, str | None]]] = defaultdict(set)
        self._by_locus: dict[str, tuple[str, str, str]] = {}
        self._features = 0

        with Path(path).open("r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!") or not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 4:
                    continue
                feature, gene, aliases, ftype = (
                    cols[0].strip(),
                    cols[1].strip(),
                    cols[2].strip(),
                    cols[3].strip(),
                )
                if not feature:
                    continue
                self._features += 1

                if gene:
                    self._by_standard[gene.lower()] = (feature, gene)

                self._by_feature[feature.lower()] = (feature, gene, ftype)
                parsed = parse_systematic_name(feature)
                if parsed is not None:
                    # Make the bare locus reachable too, so C5_00660C finds
                    # the gene without a haplotype suffix. A named feature
                    # overwrites a nameless one, because CGD names the A
                    # haplotype and leaves B blank (see _locus_names).
                    existing = self._by_locus.get(parsed.locus.lower())
                    if existing is None or (gene and not existing[1]):
                        self._by_locus[parsed.locus.lower()] = (
                            feature, gene, ftype
                        )

                for alias in aliases.split("|"):
                    alias = alias.strip()
                    if alias:
                        self._by_alias[alias.lower()].add((feature, gene or None))

        self._ftypes = {
            k: v[2] for k, v in self._by_feature.items()
        }

    def __len__(self) -> int:
        return self._features

    def report(self) -> MappingReport:
        colliding = sum(
            1 for a in self._by_alias if a in self._by_standard
        )
        several = sum(1 for a, v in self._by_alias.items() if len(v) > 1)
        return MappingReport(
            release=self.release,
            features=self._features,
            gene_names=len(self._by_standard),
            aliases=len(self._by_alias),
            aliases_colliding_with_a_standard_name=colliding,
            aliases_naming_several_features=several,
        )

    def resolve(self, name: str) -> Resolution | Ambiguous | None:
        """Resolve an identifier.

        Returns:
            A :class:`Resolution`, an :class:`Ambiguous` when the name denotes
            several genes and none of them claims it as a standard name, or
            ``None`` when CGD does not know the name at all.
        """
        name = (name or "").strip()
        if not name:
            return None
        key = name.lower()

        # 1. A standard gene name always wins. This is what keeps ERG251
        #    resolving to ERG251 rather than to ERG25, which lists it as an
        #    alias.
        if key in self._by_standard:
            feature, gene = self._by_standard[key]
            parsed = parse_systematic_name(feature)
            return Resolution(
                query=name,
                gene_name=gene,
                feature_name=feature,
                matched_as="standard_name",
                haplotype=parsed.haplotype if parsed else None,
                feature_type=self._ftypes.get(feature.lower(), ""),
            )

        # 2. A systematic feature name, which is unique.
        parsed_query = parse_systematic_name(name)
        if key in self._by_feature or parsed_query is not None:
            hit = self._by_feature.get(key)
            # CGD names the A haplotype and leaves B blank: 6,694 of 6,699 _B
            # features have no gene name. A variant called on haplotype B
            # would otherwise never reach its gene, which for a
            # zygosity-aware tool is the whole point. So fall back to the
            # named sibling at the same locus.
            if (hit is None or not hit[1]) and parsed_query is not None:
                sibling = self._by_locus.get(parsed_query.locus.lower())
                if sibling is not None and sibling[1]:
                    hit = sibling
            if hit is not None:
                feature, gene, ftype = hit
                return Resolution(
                    query=name,
                    gene_name=gene or None,
                    feature_name=feature,
                    matched_as="systematic",
                    haplotype=parsed_query.haplotype if parsed_query else None,
                    feature_type=ftype,
                )

        # 3. An alias, but only when it is unambiguous.
        hits = self._by_alias.get(key)
        if hits:
            if len(hits) > 1:
                return Ambiguous(query=name, candidates=tuple(sorted(hits)))
            # A distinct name from the `gene` bound earlier in this function:
            # an alias can point at a feature CGD never named, and 6,694 of
            # the _B haplotype features have no gene name at all, so this one
            # is legitimately optional. Resolution.gene_name accepts None and
            # best_name falls back to the systematic feature name.
            feature, alias_gene = next(iter(hits))
            parsed = parse_systematic_name(feature)
            return Resolution(
                query=name,
                gene_name=alias_gene,
                feature_name=feature,
                matched_as="alias",
                haplotype=parsed.haplotype if parsed else None,
                feature_type=self._ftypes.get(feature.lower(), ""),
            )

        return None

    def gene_name_for(self, name: str) -> str | None:
        """Convenience: the gene name, or ``None`` if unresolved or ambiguous.

        Deliberately collapses ambiguity to ``None``. Code that needs to know
        the difference should call :meth:`resolve`.
        """
        result = self.resolve(name)
        if isinstance(result, Resolution):
            return result.best_name
        return None
