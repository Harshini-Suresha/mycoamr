"""Generate the workflow test fixture (deterministic, seeded).

One 60 kb contig from a seeded random reference; two synthetic diploid
isolates whose haplotypes differ at heterozygous sites every ~2 kb (plus
one homozygous-alt site per isolate in a known window). Paired 150 bp
reads are drawn from the two haplotypes at ~30x, so bcftools must call the
het sites heterozygous and every 10 kb window must carry het counts --
the fixture exercises fetch(skip) -> subsample -> align -> call -> window
end to end in seconds.

Regenerate: python workflow/test/make_test_data.py
Expected windows: workflow/test/expected/<run>.windows.tsv (committed by
running the workflow; see workflow/README.md).
"""

from __future__ import annotations

import gzip
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
CONTIG = "chr1"
LENGTH = 60_000
READ_LEN = 150
INSERT = 400
SEED = 20261220


def random_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def write_fastq(path: Path, names: list[str], seqs: list[str], rng: random.Random) -> None:
    with gzip.open(path, "wt", compresslevel=6) as handle:
        for name, seq in zip(names, seqs, strict=True):
            qual = "".join(chr(rng.randint(30, 40) + 33) for _ in seq)
            handle.write(f"@{name}\n{seq}\n+\n{qual}\n")


def mutate(seq: str, positions: list[int]) -> str:
    """Replace each position with the next base (A->C->G->T->A).

    Deterministic, so mutating the same sites twice gives the same alt --
    which is exactly how a homozygous site is built below.
    """
    nxt = {"A": "C", "C": "G", "G": "T", "T": "A"}
    chars = list(seq)
    for pos in positions:
        chars[pos] = nxt[chars[pos]]
    return "".join(chars)


def complement(seq: str) -> str:
    table = str.maketrans("ACGT", "TGCA")
    return seq.translate(table)[::-1]


def simulate(run: str, hap_a: str, hap_b: str, rng: random.Random, pairs: int = 6000) -> None:
    names, r1, r2 = [], [], []
    for i in range(pairs):
        hap = hap_a if rng.random() < 0.5 else hap_b
        start = rng.randint(0, LENGTH - INSERT - 1)
        frag = hap[start : start + INSERT]
        m1 = frag[:READ_LEN]
        m2 = complement(frag[-READ_LEN:])
        # 0.5% sequencing error, seeded.
        def err(seq: str) -> str:
            return "".join(
                rng.choice("ACGT") if rng.random() < 0.005 else base for base in seq
            )

        names.append(f"{run}.{i}")
        r1.append(err(m1))
        r2.append(err(m2))
    write_fastq(DATA / f"{run}_1.fastq.gz", names, r1, rng)
    write_fastq(DATA / f"{run}_2.fastq.gz", names, r2, rng)


def main() -> None:
    DATA.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    reference = random_seq(rng, LENGTH)
    (DATA / "ref.fa").write_text(
        "".join([f">{CONTIG}\n"] + [reference[i : i + 60] + "\n" for i in range(0, LENGTH, 60)]),
        encoding="utf-8",
    )
    het_positions = list(range(1000, LENGTH, 2000))
    # Isolate TEST1: diploid, heterozygous at het_positions (haplotypes
    # differ there). TEST2: homozygous-alt at het_positions plus one more
    # hom site in the first window -- both haplotypes carry the same alt,
    # so every window must count hom sites and score LOH. The contrast
    # exercises both branches of the window reduction.
    hap_b1 = mutate(reference, het_positions)
    hom_pos = 500
    hap_a2 = hap_b2 = mutate(reference, [*het_positions, hom_pos])
    simulate("TEST1", reference, hap_b1, rng)
    simulate("TEST2", hap_a2, hap_b2, rng)
    print(f"wrote fixture to {DATA} (reference {LENGTH} bp, het sites {len(het_positions)})")


if __name__ == "__main__":
    main()
