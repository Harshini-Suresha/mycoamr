"""Generate the v1.30 Arm 2 notebook: ESM-2 embeddings, position-grouped CV.

Self-contained on purpose. It embeds the sequence and the labels, does the
embedding pass, the grouped cross-validation and all three registered controls
on Kaggle, and prints the verdict -- so the result does not wait on a local
machine being switched on.
"""

from __future__ import annotations

import csv
import json
import pathlib
import textwrap

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
SEQ_FILE = ROOT / "data/validation/erg11_esm/erg11_sequence.txt"
LAB_FILE = ROOT / "data/validation/erg11_esm/erg11_labels.tsv"
AA = "ACDEFGHIKLMNPQRSTVWY"


def main() -> int:
    seq = SEQ_FILE.read_text().strip()
    with LAB_FILE.open() as fh:
        labels = [(int(r["position"]), r["wild_type"], r["mutant"],
                   1 if r["label"] == "resistance" else 0)
                  for r in csv.DictReader(fh, delimiter="\t")]
    packed = ";".join(f"{p}{wt}{mu}{y}" for p, wt, mu, y in labels)

    cells: list[dict] = []

    def code(src: str) -> None:
        cells.append({"cell_type": "code", "execution_count": None, "metadata": {},
                      "outputs": [], "source": [f"{ln}\n" for ln in src.strip().split("\n")]})

    def md(src: str) -> None:
        cells.append({"cell_type": "markdown", "metadata": {},
                      "source": [f"{ln}\n" for ln in src.strip().split("\n")]})

    md("""
# v1.30 Arm 2 — ESM-2 embeddings at mixed ERG11 positions, position-grouped CV

**POST HOC.** ANALYSIS_PLAN.md v1.30. This does not revise v1.28, which ran once
and returned UNINFORMATIVE. The registration states the expected outcome here is
**negative**, and says so in advance precisely so a negative cannot later be
dressed up as a surprise.

At mixed positions the same residue carries both labels, so position carries no
information by construction and discrimination must come from the substitution.
Folds are grouped by position: no position appears in both train and test.

Primary: grouped CV AUROC > 0.60 with a bootstrap 95% CI excluding 0.50.
""")

    wrapped = "\n".join(repr(seq[i:i + 60]) for i in range(0, len(seq), 60))
    lab_wrapped = "\n".join(repr(packed[i:i + 70]) for i in range(0, len(packed), 70))
    code(f'''
SEQ = (
{textwrap.indent(wrapped, "    ")}
)
PACKED = (
{textwrap.indent(lab_wrapped, "    ")}
)
MODEL = "facebook/esm2_t33_650M_UR50D"
AA = "{AA}"
MIN_RESISTANCE = 150
PRIMARY_MARGIN = 0.60
SHUFFLE_TOL = 0.03
SEED = 20261225

import re
LABELS = []
for tok in PACKED.split(";"):
    m = re.fullmatch(r"(\\d+)([A-Z])([A-Z])([01])", tok)
    LABELS.append((int(m.group(1)), m.group(2), m.group(3), int(m.group(4))))
assert len(LABELS) == {len(labels)}, f"expected {len(labels)} labels, got {{len(LABELS)}}"
assert len(SEQ) == {len(seq)}
for pos, wt, _mu, _ in LABELS:
    assert SEQ[pos - 1] == wt, f"frame error at {{pos}}"
print(f"sequence {{len(SEQ)}} aa; labels {{len(LABELS)}}; frame verified")
''')

    code('''
# The mixed stratum: positions carrying both labels.
from collections import defaultdict

bypos = defaultdict(list)
for pos, _, _, y in LABELS:
    bypos[pos].append(y)
MIXED = {p for p, v in bypos.items() if 0 < sum(v) < len(v)}
rows = [(p, wt, mu, y) for p, wt, mu, y in LABELS if p in MIXED]
n_res = sum(y for *_, y in rows)
print(f"mixed positions: {len(MIXED)}   substitutions: {len(rows)}")
print(f"  resistance {n_res} / sensitivity {len(rows)-n_res}")
if n_res < MIN_RESISTANCE:
    raise SystemExit(f"NOT EVALUABLE: {n_res} resistance labels < {MIN_RESISTANCE}")
''')

    code('''
import time

import torch
from transformers import AutoModel, AutoTokenizer

dev = "cuda" if torch.cuda.is_available() else "cpu"
print("device:", dev)
if dev == "cuda":
    print("gpu:", torch.cuda.get_device_name(0))

tok = AutoTokenizer.from_pretrained(MODEL)
model = AutoModel.from_pretrained(MODEL).to(dev).eval()

# One forward pass of the wild-type sequence gives a contextual embedding per
# residue. The feature for a substitution is that position's embedding
# concatenated with the model's input embeddings for the wild-type and mutant
# residue -- context plus what the change is.
t0 = time.time()
with torch.no_grad():
    ids = tok(SEQ, return_tensors="pt")["input_ids"].to(dev)
    hidden = model(input_ids=ids).last_hidden_state[0].float().cpu().numpy()
    emb_layer = model.get_input_embeddings()
    aa_vec = {a: emb_layer(torch.tensor([tok.convert_tokens_to_ids(a)]).to(dev))
              [0].float().cpu().numpy() for a in AA}
print(f"embedded in {time.time()-t0:.0f}s; per-residue dim {hidden.shape[1]}")
''')

    code('''
import numpy as np

X = np.array([np.concatenate([hidden[p], aa_vec[wt], aa_vec[mu]])
              for p, wt, mu, _ in rows], dtype=np.float32)
y = np.array([lab for *_, lab in rows], dtype=np.int32)
groups = np.array([p for p, *_ in rows])
print("feature matrix:", X.shape)
''')

    code('''
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

def grouped_cv(features, labels, grps, seed=SEED, folds=5):
    """Out-of-fold predictions with every position confined to one fold."""
    oof = np.zeros(len(labels), dtype=float)
    for tr, te in GroupKFold(n_splits=folds).split(features, labels, grps):
        if len(set(labels[tr])) < 2:
            raise SystemExit("NOT EVALUABLE: a fold is single-class")
        sc = StandardScaler().fit(features[tr])
        clf = LogisticRegression(max_iter=2000, random_state=seed)
        clf.fit(sc.transform(features[tr]), labels[tr])
        oof[te] = clf.predict_proba(sc.transform(features[te]))[:, 1]
    return oof

rng = np.random.default_rng(SEED)
oof = grouped_cv(X, y, groups)
auc_primary = roc_auc_score(y, oof)

boots = []
for _ in range(10000):
    idx = rng.integers(0, len(y), len(y))
    if 0 < y[idx].sum() < len(idx):
        boots.append(roc_auc_score(y[idx], oof[idx]))
lo, hi = np.percentile(boots, [2.5, 97.5])
print(f"PRIMARY grouped-CV AUROC {auc_primary:.4f}   95% CI [{lo:.4f}, {hi:.4f}]")
''')

    code('''
# Registered controls.
y_shuf = y.copy(); rng.shuffle(y_shuf)
auc_shuf = roc_auc_score(y_shuf, grouped_cv(X, y_shuf, groups))

ident = np.array([np.concatenate([aa_vec[wt], aa_vec[mu]]) for _, wt, mu, _ in rows],
                 dtype=np.float32)
auc_ident = roc_auc_score(y, grouped_cv(ident, y, groups))

# Harness positive control: non-mixed positions, where the answer is easy.
easy = [(p, wt, mu, lab) for p, wt, mu, lab in LABELS if p not in MIXED]
rng.shuffle(easy)
easy = easy[:len(rows)]
Xe = np.array([np.concatenate([hidden[p], aa_vec[wt], aa_vec[mu]])
               for p, wt, mu, _ in easy], dtype=np.float32)
ye = np.array([lab for *_, lab in easy], dtype=np.int32)
ge = np.array([p for p, *_ in easy])
auc_easy = roc_auc_score(ye, grouped_cv(Xe, ye, ge))

print(f"control shuffled labels      {auc_shuf:.4f}")
print(f"control residue identity     {auc_ident:.4f}")
print(f"control non-mixed positions  {auc_easy:.4f}")
''')

    code('''
import json, pathlib

shuffle_ok = abs(auc_shuf - 0.5) <= SHUFFLE_TOL
beaten = abs(auc_ident - 0.5) >= abs(auc_primary - 0.5)
signal = auc_primary > PRIMARY_MARGIN and (lo > 0.5 or hi < 0.5)

if not shuffle_ok:
    verdict = "NOT EVALUABLE: shuffled-label control failed; harness suspect"
elif beaten:
    verdict = ("UNINFORMATIVE: residue identity alone matches or beats the "
               "embedding model, so the primary says nothing about embeddings")
elif signal:
    verdict = ("POSITIVE (post hoc): sequence context discriminates between "
               "substitutions at the same ERG11 position")
else:
    verdict = ("NEGATIVE: no within-position discrimination at the registered "
               "margin -- the outcome the registration expected")

report = {
    "plan_section": "v1.30", "post_hoc": True,
    "expected_in_advance": "negative",
    "mixed_positions": len(MIXED), "substitutions": len(rows),
    "resistance": int(y.sum()), "sensitivity": int(len(y) - y.sum()),
    "primary": {"grouped_cv_auroc": round(float(auc_primary), 4),
                "ci95": [round(float(lo), 4), round(float(hi), 4)],
                "margin": PRIMARY_MARGIN},
    "controls": {"shuffled": round(float(auc_shuf), 4),
                 "shuffled_within_tolerance": bool(shuffle_ok),
                 "residue_identity": round(float(auc_ident), 4),
                 "non_mixed_positions": round(float(auc_easy), 4)},
    "verdict": verdict,
    "note": "does not revise v1.28, which ran once and returned UNINFORMATIVE",
}
pathlib.Path("/kaggle/working/erg11_mixed_position_result.json").write_text(
    json.dumps(report, indent=2) + "\\n")
print()
print("VERDICT:", verdict)
''')

    nb = {"cells": cells,
          "metadata": {"kernelspec": {"display_name": "Python 3",
                                      "language": "python", "name": "python3"},
                       "language_info": {"name": "python", "version": "3.11"}},
          "nbformat": 4, "nbformat_minor": 5}
    (HERE / "erg11_mixed_position.ipynb").write_text(json.dumps(nb, indent=1) + "\n")
    (HERE / "kernel-metadata.json").write_text(json.dumps({
        "id": "harshinisuresha/erg11-mixed-position",
        "title": "erg11-mixed-position",
        "code_file": "erg11_mixed_position.ipynb",
        "language": "python", "kernel_type": "notebook",
        "is_private": True, "enable_gpu": True, "enable_internet": True,
        "dataset_sources": [], "competition_sources": [],
        "kernel_sources": []}, indent=2) + "\n")
    print(f"  notebook written: {len(cells)} cells, {len(labels)} labels embedded")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
