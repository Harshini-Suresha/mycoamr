"""Run and archive the prior-art search for the zygosity/LOH/MIC question.

    python examples/prior_art_search.py

The output, notes/prior-art-search-results.json, records the exact queries,
database counts, retrieved records and OpenAlex citation chains. Screening
and interpretation live in notes/prior-art-search.md; this script only
collects evidence so the search can be rerun.
"""

from __future__ import annotations

import html
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
PUBMED = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
OPENALEX = "https://api.openalex.org"

QUERIES = [
    (
        "q01",
        "LOH and azole resistance in serial Candida isolates",
        ('("loss of heterozygosity" OR LOH) AND ("Candida albicans" OR Candida) '
        "AND (fluconazole OR azole OR antifungal) "
        "AND (serial OR sequential OR longitudinal)"),
    ),
    (
        "q02",
        "zygosity/heterozygosity versus MIC in Candida or fungi",
        ("(zygosity OR heterozygosity) "
        'AND ("antifungal resistance" OR "drug resistance" OR "fluconazole resistance") '
        'AND (Candida OR fungal) AND ("MIC" OR "minimum inhibitory concentration")'),
    ),
    (
        "q03",
        "LOH versus MIC across fungi",
        ('("loss of heterozygosity" OR LOH) '
        'AND ("minimum inhibitory concentration" OR MIC) AND (Candida OR fungal)'),
    ),
    (
        "q04",
        "LOH in serial/sequential fungal isolates",
        ('("loss of heterozygosity" OR LOH) '
        'AND ("serial isolates" OR "sequential isolates" OR "serial clinical isolates") '
        "AND (Candida OR fungal)"),
    ),
    (
        "q05",
        "compound heterozygosity or in-trans resistance alleles",
        ('("compound heterozygous" OR "compound heterozygosity" OR "in trans") '
        "AND (antifungal OR azole OR fluconazole OR echinocandin) "
        "AND (Candida OR fungal)"),
    ),
    (
        "q06",
        "phasing/haplotype and antifungal resistance over time",
        ('(phasing OR haplotype OR "read-backed phasing") '
        'AND ("antifungal resistance" OR fluconazole) AND (Candida OR fungal) '
        'AND (serial OR microevolution OR "within-host")'),
    ),
    (
        "q07",
        "heterozygous resistance mutation with wild-type allele",
        ('heterozygous AND ("resistance mutation" OR "resistance allele") '
        'AND ("wild-type" OR "wild type") AND (Candida OR fungal)'),
    ),
    (
        "q08",
        "buffering of heterozygous resistance",
        ("(buffering OR buffered) AND (heterozygous OR heterozygosity) "
        'AND ("drug resistance" OR antifungal OR azole)'),
    ),
    (
        "q09",
        "aneuploidy/CNV plus LOH in Candida",
        ('(aneuploidy OR "copy number" OR CNV) '
        'AND ("loss of heterozygosity" OR LOH) AND Candida '
        "AND (fluconazole OR azole OR antifungal)"),
    ),
    (
        "q10",
        "broad LOH and azole resistance in Candida",
        ('("Candida albicans" OR Candida) AND ("loss of heterozygosity" OR LOH) '
        "AND (fluconazole OR azole)"),
    ),
    (
        "q11",
        "within-host evolution with heterozygosity/LOH/aneuploidy",
        ('("within-host evolution" OR microevolution) AND Candida '
        "AND (fluconazole OR antifungal) "
        'AND (heterozygosity OR LOH OR aneuploidy OR "loss of heterozygosity")'),
    ),
    (
        "q12",
        "heteroresistance as a near-miss concept",
        ("(heteroresistance OR heteroresistant) AND Candida "
        "AND (fluconazole OR azole)"),
    ),
    (
        "q13",
        "ERG251 tolerance/resistance",
        "(ERG251) AND (Candida OR fungal) AND (tolerance OR resistance OR azole)",
    ),
    (
        "q14",
        "mycoamr-like ploidy/zygosity-aware fungal AMR tools",
        ('(mycoamr OR "ploidy-aware" OR "zygosity-aware" OR "allele fraction" '
        'OR "loss-of-heterozygosity-aware") AND (fungal OR Candida) '
        'AND ("antimicrobial resistance" OR AMR)'),
    ),
    (
        "q15",
        "ChroQueTas/FUNGAR/MARDy comparisons",
        ("(ChroQueTas OR FUNGAR OR MARDy) "
        "AND (benchmark OR comparison OR evaluation) "
        "AND (Candida OR fungal OR antimicrobial)"),
    ),
    (
        "q16",
        "broad exact-term LOH/MIC Candida",
        '"Candida" AND "loss of heterozygosity" AND "MIC"',
    ),
    (
        "q17",
        "serial Candida isolates and fluconazole microevolution",
        ('("serial isolates" OR "sequential isolates") AND "Candida albicans" '
        'AND ("fluconazole" OR "azole")'),
    ),
    (
        "q18",
        "Candida LOH with resistance/MIC terms",
        ('"Candida" AND "loss of heterozygosity" '
        'AND ("fluconazole" OR "azole") AND ("resistance" OR "MIC")'),
    ),
    (
        "q19",
        "compound heterozygosity in Candida/fungi (refined)",
        ('("compound heterozygosity" OR "compound heterozygous") '
        "AND (Candida OR fungal) AND (resistance OR antifungal OR azole)"),
    ),
    (
        "q20",
        "allele fraction/VAF and antifungal resistance",
        ('("allele fraction" OR "variant allele frequency" OR VAF) '
        "AND (Candida OR fungal) AND (resistance OR azole OR fluconazole)"),
    ),
    (
        "q21",
        "zygosity/heterozygosity in serial Candida isolates (refined)",
        ('(zygosity OR heterozygosity) AND ("serial isolates" OR "sequential isolates") '
        "AND Candida"),
    ),
    (
        "q22",
        "LOH versus MIC in serial/longitudinal isolates (refined)",
        ('("loss of heterozygosity" OR LOH) '
        'AND ("MIC" OR "minimum inhibitory concentration") '
        'AND ("serial isolates" OR "sequential isolates" OR "longitudinal")'),
    ),
    (
        "q23",
        "phased/read-backed LOH in Candida/fungi (refined)",
        ('("phased" OR "phasing") AND ("loss of heterozygosity" OR LOH) '
        'AND ("Candida" OR "fungal")'),
    ),
    (
        "q24",
        "heterozygous resistance in Candida/fungi (refined)",
        '"heterozygous resistance" AND (Candida OR fungal)',
    ),
]

CITATION_SEEDS = [
    ("Ford 2015", "10.7554/eLife.00662"),
    ("Scott 2026", "10.1099/mgen.0.001659"),
    ("Gador-Whyte 2026", "10.1099/mgen.0.001710"),
    ("Selmecki 2006", "10.1126/science.1128242"),
]

CLEAN = re.compile(r"<[^>]+>")


def clean(text: str | None) -> str:
    if not text:
        return ""
    return html.unescape(CLEAN.sub("", text)).strip()


def fetch_json(url: str, *, tries: int = 3, pause: float = 0.6) -> dict:
    last: Exception | None = None
    for attempt in range(tries):
        try:
            request = urllib.request.Request(
                url,
                headers={
                    "User-Agent": "mycoamr-prior-art-search/1.0 "
                    "(reproducible literature audit)"
                },
            )
            with urllib.request.urlopen(request, timeout=45) as response:
                payload = json.load(response)
            time.sleep(pause)
            return payload
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as error:
            last = error
            time.sleep(2**attempt)
    raise RuntimeError(f"request failed: {url}") from last


def europe_pmc(query: str, page_size: int = 25) -> tuple[int, list[dict]]:
    params = urllib.parse.urlencode(
        {
            "query": query,
            "format": "json",
            "pageSize": page_size,
            "resultType": "core",
        }
    )
    payload = fetch_json(f"{EUROPE_PMC}?{params}")
    results = payload.get("resultList", {}).get("result", [])
    records = []
    for item in results:
        records.append(
            {
                "pmid": item.get("pmid"),
                "pmcid": item.get("pmcid"),
                "doi": item.get("doi"),
                "title": clean(item.get("title")),
                "authors": clean(item.get("authorString")),
                "journal": item.get("journalTitle") or item.get("bookOrReportDetails"),
                "year": item.get("pubYear"),
                "abstract": clean(item.get("abstractText"))[:2500],
            }
        )
    return int(payload.get("hitCount", 0)), records


def pubmed_count(query: str) -> int | None:
    params = urllib.parse.urlencode(
        {"db": "pubmed", "term": query, "retmode": "json", "retmax": 0}
    )
    try:
        payload = fetch_json(f"{PUBMED}?{params}")
    except RuntimeError:
        return None
    return int(payload.get("esearchresult", {}).get("count", 0))


def openalex_work(doi: str) -> dict:
    return fetch_json(f"{OPENALEX}/works/https://doi.org/{doi}")


def openalex_citations(work: dict, limit: int = 200) -> list[dict]:
    url = work.get("cited_by_api_url")
    if not url:
        return []
    params = urllib.parse.urlencode(
        {
            "per-page": limit,
            "select": "id,doi,title,publication_year,type",
            "sort": "publication_year:desc",
        }
    )
    payload = fetch_json(f"{url}&{params}")
    return [
        {
            "doi": item.get("doi"),
            "title": clean(item.get("title")),
            "year": item.get("publication_year"),
            "type": item.get("type"),
        }
        for item in payload.get("results", [])
    ]


def main() -> int:
    out = Path("notes/prior-art-search-results.json")
    out.parent.mkdir(parents=True, exist_ok=True)

    queries = []
    for query_id, topic, query in QUERIES:
        print(f"{query_id} Europe PMC ...", flush=True)
        count, records = europe_pmc(query)
        print(f"{query_id} PubMed ...", flush=True)
        pcount = pubmed_count(query)
        queries.append(
            {
                "id": query_id,
                "topic": topic,
                "query": query,
                "europepmc_hits": count,
                "pubmed_hits": pcount,
                "records": records,
            }
        )
        print(f"  Europe PMC={count:,}  PubMed={pcount}", flush=True)

    chains = []
    for label, doi in CITATION_SEEDS:
        print(f"OpenAlex {label} ...", flush=True)
        try:
            work = openalex_work(doi)
            citations = openalex_citations(work)
            chains.append(
                {
                    "label": label,
                    "doi": doi,
                    "title": clean(work.get("title")),
                    "cited_by_count": work.get("cited_by_count"),
                    "citations": citations,
                }
            )
        except RuntimeError as error:
            chains.append(
                {
                    "label": label,
                    "doi": doi,
                    "error": str(error),
                }
            )

    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "databases": {
            "europe_pmc": EUROPE_PMC,
            "pubmed": PUBMED,
            "openalex": OPENALEX,
        },
        "query_count": len(queries),
        "queries": queries,
        "citation_chains": chains,
        "caveat": (
            "Documented search, not a PRISMA systematic review: single screener, "
            "English-language indexing, no full-text review of every hit. "
            "No direct prior test found is not proof that none exists."
        ),
    }
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
