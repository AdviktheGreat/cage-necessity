"""Does the premature polyA signal explain AlphaGenome's read-through? No.

Open question 3 in the README. AATAAA sits 34 bp after the mScarlet stop in all three lab
sequences and Borzoi is effectively blind to it, so it was a candidate cause of the
read-through and ladder disagreement that two AlphaGenome versions both report.

Test: AATAAA -> AAGAAA, a single substitution and the classic loss-of-function mutation for
a polyA signal, in the lab's `final` and in `B_cage_rna_floor`. Every CDS verified byte
identical, exactly one base changed, rescored in AG1 and AG2.

Regenerate the predictions with
  modal run code/alphagenome_app.py::score  --designs "...,final_pasmut,B_cage_rna_floor_pasmut"
  modal run code/alphagenome_app.py::score2 --designs "...,final_pasmut,B_cage_rna_floor_pasmut"
"""
import csv
import json
import os
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PRED = os.path.join(REPO, "data", "predictions")
AG1 = json.load(open(os.path.join(PRED, "alphagenome_summary.json")))
_a2 = json.load(open(os.path.join(PRED, "alphagenome2_summary.json")))
AG2 = _a2["rows"] if isinstance(_a2, dict) else _a2
PROF = os.path.join(PRED, "pas_rna_profiles.npz")

PAIRS = [("final", "final_pasmut"), ("B_cage_rna_floor", "B_cage_rna_floor_pasmut")]
GN = ["eGFP", "mScarlet", "RFP3"]
LABEL = {"eGFP": "eGFP", "mScarlet": "mScarlet", "RFP3": "TagBFP"}
PAS, MARG, DLEN = 10377, 1000, 19968


def get(rows, d, g, k):
    for r in rows:
        if r.get("design") == d and r.get("gene") == g:
            return r.get(k)
    return None


out = []
for parent, mut in PAIRS:
    for d in (parent, mut):
        for g in GN:
            out.append({"design": d, "is_mutant": int(d.endswith("_pasmut")),
                        "parent": parent, "gene": LABEL[g],
                        "ag1_rna": get(AG1, d, g, "rna_mean"),
                        "ag2_rna": get(AG2, d, g, "rna_cds_mean"),
                        "ag1_cage_sense": get(AG1, d, g, "cage_sense"),
                        "ag1_procap_sense": get(AG1, d, g, "procap_sense"),
                        "ag1_dnase_max": get(AG1, d, g, "dnase_max")})

with open(os.path.join(REPO, "data", "tables", "table19_pas_mutation.csv"),
          "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    for r in out:
        w.writerow(r)
print("wrote table19_pas_mutation.csv")


def order_ok(v):
    return all(x is not None for x in v) and v[0] > v[1] > v[2]


print()
print("=== the ladder: does removing the signal recover eGFP > mScarlet > TagBFP? ===")
for parent, mut in PAIRS:
    for d in (parent, mut):
        for nm, rows, key in [("AG1", AG1, "rna_mean"), ("AG2", AG2, "rna_cds_mean")]:
            v = [get(rows, d, g, key) for g in GN]
            if any(x is None for x in v):
                continue
            print(f"  {d:26s} {nm}  " + " ".join(f"{x:7.3f}" for x in v) +
                  f"   {'OK' if order_ok(v) else 'WRONG'}")
    print()

if os.path.exists(PROF):
    Z = np.load(PROF)
    print("=== AG1 RNA, polyA+ forward, mean over each window ===")
    for parent, mut in PAIRS:
        p, m = Z[parent], Z[mut]
        for lab, lo, hi in [("just past the signal (+500 bp)", PAS, PAS + 500),
                            ("rest of the mScarlet window", PAS, 11399),
                            ("mScarlet to TagBFP", 11399, 14677),
                            ("past the last gene", 15507 + 1056, DLEN)]:
            a = float(p[MARG + lo:MARG + hi].mean())
            b = float(m[MARG + lo:MARG + hi].mean())
            print(f"  {parent:18s} {lab:32s} {a:7.3f} -> {b:7.3f}  "
                  f"{(b - a) / a * 100 if a else float('nan'):+6.1f}%")
        print()
else:
    print(f"(profile file absent: {PROF})")
