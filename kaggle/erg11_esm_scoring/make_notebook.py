"""Generate the ERG11 ESM-2 scoring notebook from the extracted sequence.

Reproducible on purpose: the sequence is read from the dataset the extraction
step wrote, never retyped, so the notebook and the local labels cannot drift
apart. Run after examples/build_erg11_esm_dataset.py.
"""

from __future__ import annotations

import json
import pathlib
import textwrap

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
SEQ_FILE = ROOT / "data/validation/erg11_esm/erg11_sequence.txt"
AA = "ACDEFGHIKLMNPQRSTVWY"


def main() -> int:
    seq = SEQ_FILE.read_text().strip()
    if set(seq) - set(AA):
        raise SystemExit(f"non-standard residues in sequence: {sorted(set(seq) - set(AA))}")

    cells: list[dict] = []

    def code(src: str) -> None:
        cells.append({"cell_type": "code", "execution_count": None, "metadata": {},
                      "outputs": [], "source": [f"{ln}\n" for ln in src.strip().split("\n")]})

    def md(src: str) -> None:
        cells.append({"cell_type": "markdown", "metadata": {},
                      "source": [f"{ln}\n" for ln in src.strip().split("\n")]})

    md(f"""
# ERG11 zero-shot ESM-2 scoring — ANALYSIS_PLAN.md v1.28

A **label-free** log-likelihood-ratio matrix over every position and amino acid
of *C. albicans* Erg11/Cyp51 ({len(seq)} aa, translation stop removed).

This notebook never sees the resistance labels. It emits LLRs for all positions;
the labels join locally afterwards, so the scoring cannot be influenced by what
it is predicting. ESM-2 650M, inference only, no fine-tuning.

Score: `log P(mutant | masked context) - log P(wild-type | masked context)`.
""")

    wrapped = "\n".join(repr(seq[i:i + 60]) for i in range(0, len(seq), 60))
    code(f'''
SEQ = (
{textwrap.indent(wrapped, "    ")}
)
MODEL = "facebook/esm2_t33_650M_UR50D"
BATCH = 8
AA = "{AA}"
assert len(SEQ) == {len(seq)}, f"expected {len(seq)} aa, got {{len(SEQ)}}"
assert not (set(SEQ) - set(AA)), f"non-standard residues: {{sorted(set(SEQ) - set(AA))}}"
print(f"sequence: {{len(SEQ)}} aa, all standard residues")
''')

    code('''
import time

import torch
from transformers import AutoModelForMaskedLM, AutoTokenizer

dev = "cuda" if torch.cuda.is_available() else "cpu"
print("device:", dev)
if dev == "cuda":
    print("gpu:", torch.cuda.get_device_name(0),
          f"{torch.cuda.get_device_properties(0).total_memory/1e9:.1f} GB")
else:
    print("WARNING: no GPU visible; still correct, just slower")

tok = AutoTokenizer.from_pretrained(MODEL)
model = AutoModelForMaskedLM.from_pretrained(MODEL).to(dev).eval()
print("parameters:", f"{sum(p.numel() for p in model.parameters())/1e6:.0f}M")
''')

    code('''
import numpy as np

aa_ids = {a: tok.convert_tokens_to_ids(a) for a in AA}
assert all(i is not None and i != tok.unk_token_id for i in aa_ids.values()), aa_ids

base_ids = tok(SEQ, return_tensors="pt")["input_ids"][0]
print("token length:", len(base_ids), "(sequence plus cls and eos)")

# The tokenizer prepends <cls>, so 1-based sequence position i is token index i.
# Probe every position rather than a sample: a single stop character at the end
# is exactly the bug this caught on the first run.
for pos in range(1, len(SEQ) + 1):
    got = tok.convert_ids_to_tokens(int(base_ids[pos]))
    assert got == SEQ[pos - 1], f"frame error at {pos}: token {got} vs {SEQ[pos-1]}"
print(f"coordinate frame verified at all {len(SEQ)} positions")

logprobs = np.zeros((len(SEQ) + 1, len(AA)), dtype=np.float32)
t0 = time.time()
with torch.no_grad():
    for start in range(1, len(SEQ) + 1, BATCH):
        idxs = list(range(start, min(start + BATCH, len(SEQ) + 1)))
        batch = base_ids.repeat(len(idxs), 1).clone()
        for row, pos in enumerate(idxs):
            batch[row, pos] = tok.mask_token_id
        logits = model(input_ids=batch.to(dev)).logits
        lp = torch.log_softmax(logits.float(), dim=-1)
        for row, pos in enumerate(idxs):
            for j, a in enumerate(AA):
                logprobs[pos, j] = lp[row, pos, aa_ids[a]].item()
        if start % 80 == 1:
            print(f"  position {start}/{len(SEQ)}  {time.time()-t0:.0f}s", flush=True)
print(f"scored in {time.time()-t0:.0f}s")
''')

    code('''
import csv
import json
import pathlib

out = pathlib.Path("/kaggle/working")
with (out / "erg11_esm_llr.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\\t")
    w.writerow(["position", "wild_type", "mutant", "llr",
                "logp_mutant", "logp_wild_type"])
    for pos in range(1, len(SEQ) + 1):
        wt = SEQ[pos - 1]
        lp_wt = logprobs[pos, AA.index(wt)]
        for j, a in enumerate(AA):
            if a == wt:
                continue
            w.writerow([pos, wt, a, f"{logprobs[pos, j] - lp_wt:.6f}",
                        f"{logprobs[pos, j]:.6f}", f"{lp_wt:.6f}"])
(out / "erg11_esm_meta.json").write_text(json.dumps({
    "plan_section": "v1.28", "model": MODEL, "sequence_length": len(SEQ),
    "score": "masked-marginal log-likelihood ratio", "label_free": True,
    "note": "labels join locally; this job never saw them"}, indent=2) + "\\n")
rows = sum(1 for _ in (out / "erg11_esm_llr.tsv").open()) - 1
print(f"wrote {rows:,} LLR rows = {len(SEQ)} positions x 19 substitutions")
assert rows == len(SEQ) * 19, f"expected {len(SEQ)*19} rows, wrote {rows}"
''')

    nb = {"cells": cells,
          "metadata": {"kernelspec": {"display_name": "Python 3",
                                      "language": "python", "name": "python3"},
                       "language_info": {"name": "python", "version": "3.11"}},
          "nbformat": 4, "nbformat_minor": 5}
    (HERE / "erg11_esm_scoring.ipynb").write_text(json.dumps(nb, indent=1) + "\n")
    (HERE / "kernel-metadata.json").write_text(json.dumps({
        "id": "harshinisuresha/erg11-esm-scoring",
        "title": "erg11-esm-scoring",
        "code_file": "erg11_esm_scoring.ipynb",
        "language": "python", "kernel_type": "notebook",
        "is_private": True, "enable_gpu": True, "enable_internet": True,
        "dataset_sources": [], "competition_sources": [],
        "kernel_sources": []}, indent=2) + "\n")
    print(f"  notebook regenerated: {len(seq)} aa, {len(cells)} cells")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
