"""Put designed promoters on exactly the same footing as the real ones."""
import json
import numpy as np

D = "/tmp/rg/"
AG_LEN, DESIGN_START, DLEN = 524288, 252160, 19968
MARG = 1000                      # alphagenome_tracks.npz starts at DESIGN_START - MARG
GENES = {"eGFP": 4462, "mScarlet": 9644, "TagBFP": 14805}
DESIGNS = ["control", "final", "B_cage_rna", "B_cage_rna_floor", "PC_rna_procap"]


def fwhm(a):
    if a.max() <= 0:
        return -1
    o = np.where(a >= a.max() / 2.0)[0]
    return int(o[-1] - o[0] + 1)


T = np.load(D + "alphagenome_tracks.npz")
Z = np.load(D + "real_genes.npz")
rr = {r["gene"]: r for r in json.load(open(D + "real_genes.json"))}
out, prof = [], {}

for name in DESIGNS:
    if f"{name}|procap" not in T.files:
        continue
    pc, cg = T[f"{name}|procap"], T[f"{name}|cage"]
    for g, atg in GENES.items():
        ci = atg - 128 + MARG
        ps, pa = pc[:, 0], np.abs(pc[:, 1])
        cs, ca = cg[:, 0], np.abs(cg[:, 1])
        s = float(ps[ci - 25:ci + 26].sum())
        a = float(pa[ci - 250:ci - 25].sum())
        win = ps[ci - 500:ci + 500]
        out.append({"kind": "designed", "label": name, "gene": g,
                    "procap_sense": s, "procap_ratio": a / s if s > 1e-9 else float("inf"),
                    "procap_fwhm": fwhm(win),
                    "procap_peak_offset": int(np.argmax(win) - 500),
                    "cage_sense": float(cs[ci - 25:ci + 26].sum()),
                    "cage_ratio": (float(ca[ci - 250:ci - 25].sum()) /
                                   float(cs[ci - 25:ci + 26].sum()))
                    if cs[ci - 25:ci + 26].sum() > 1e-9 else float("inf")})
        prof[f"designed|{name}|{g}|procap_sense"] = ps[ci - 1000:ci + 1001]
        prof[f"designed|{name}|{g}|procap_anti"] = pa[ci - 1000:ci + 1001]

M = int(Z["margin"][0])
for g, r in rr.items():
    out.append({"kind": "real", "label": g, "gene": g,
                "procap_sense": r["procap_sense"], "procap_ratio": r["procap_ratio"],
                "procap_fwhm": r["procap_fwhm"],
                "procap_peak_offset": r["procap_peak_offset"],
                "cage_sense": r["cage_sense"], "cage_ratio": r["cage_ratio"]})
    prof[f"real|{g}|{g}|procap_sense"] = Z[f"{g}|procap_sense|prom"][M - 1000:M + 1001]
    prof[f"real|{g}|{g}|procap_anti"] = Z[f"{g}|procap_anti|prom"][M - 1000:M + 1001]

json.dump(out, open(D + "compare.json", "w"), indent=1)
np.savez_compressed(D + "compare_profiles.npz", **prof)

ACTIVE = ["GAPDH", "ACTB", "RPL13A", "PGK1", "EEF1A1", "MYC"]
SILENT = ["ALB", "MYOD1", "NEFL"]
rw = [r for r in out if r["kind"] == "real"]
dw = [r for r in out if r["kind"] == "designed" and r["label"] != "control"]


def med(v):
    return float(np.median(v)) if len(v) else float("nan")


print("=== how sharp is initiation? PRO-cap FWHM, bp ===")
print(f"  real, active housekeeping : {[rr[g]['procap_fwhm'] for g in ACTIVE]}"
      f"  median {med([rr[g]['procap_fwhm'] for g in ACTIVE]):.0f}")
print(f"  designed promoters        : {sorted(r['procap_fwhm'] for r in dw)}"
      f"  median {med([r['procap_fwhm'] for r in dw]):.0f}")
print()
print("=== which readout actually separates ON from OFF? (real genes only) ===")
print(f"{'readout':12s} {'active median':>14s} {'silent median':>14s} {'separation':>12s}")
for k, nm in [("cage_sense", "CAGE"), ("procap_sense", "PRO-cap")]:
    av, sv = med([rr[g][k] for g in ACTIVE]), med([rr[g][k] for g in SILENT])
    print(f"{nm:12s} {av:14.1f} {sv:14.1f} {av / sv:11.0f}x")
av = med([rr[g]["dnase_max"] for g in ACTIVE])
sv = med([rr[g]["dnase_max"] for g in SILENT])
print(f"{'DNase':12s} {av:14.1f} {sv:14.2f} {av / sv:11.0f}x")
print()
print("=== antisense / sense at real ACTIVE promoters ===")
print(f"  in PRO-cap : {med([rr[g]['procap_ratio'] for g in ACTIVE]):.3f}  median")
print(f"  in CAGE    : {med([rr[g]['cage_ratio'] for g in ACTIVE]):.4f}  median")
print()
print("=== designed vs real, PRO-cap at the TSS ===")
print(f"  real active median   {med([rr[g]['procap_sense'] for g in ACTIVE]):9.1f}")
print(f"  designed best        {max(r['procap_sense'] for r in dw):9.1f}")
print(f"  designed median      {med([r['procap_sense'] for r in dw]):9.1f}")
print(f"  real silent median   {med([rr[g]['procap_sense'] for g in SILENT]):9.1f}")
