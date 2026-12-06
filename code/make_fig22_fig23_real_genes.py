"""What CAGE, RNA-seq and PRO-cap look like at real genes, and how the designs compare.

Yash asked to see these three readouts across real genes so there is a yardstick for the
designed promoters. AlphaGenome 1 is the only model used here that predicts all three for
K562 at 1 bp, and it is in no design loss, so it can referee.

Gene set is deliberate: CpG-island housekeeping genes, an oncogene, three erythroid genes
that are active because K562 is erythroleukemia, a TATA-box globin, and three genes of the
wrong tissue to establish the OFF floor.

Inputs are committed. Regenerate the predictions with
  modal run code/alphagenome_app.py::realgenes
Writes fig22, fig23, table17, table18.
"""
import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PRED = os.path.join(REPO, "data", "predictions")
Z = np.load(os.path.join(PRED, "real_genes.npz"))
P = np.load(os.path.join(PRED, "compare_profiles.npz"))
ROWS = json.load(open(os.path.join(PRED, "real_genes.json")))
CMP = json.load(open(os.path.join(PRED, "compare_designed_vs_real.json")))
RR = {r["gene"]: r for r in ROWS}
M = int(Z["margin"][0])
BODY_BIN, BODY_UP = int(Z["body_bin"][0]), int(Z["body_up"][0])

ORDER = ["GAPDH", "ACTB", "RPL13A", "PGK1", "EEF1A1", "MYC",
         "GATA1", "TAL1", "HBG1", "ALB", "MYOD1", "NEFL"]
ACTIVE = ["GAPDH", "ACTB", "RPL13A", "PGK1", "EEF1A1", "MYC"]
SILENT = ["ALB", "MYOD1", "NEFL"]
# FWHM is meaningless on a flat trace, so it is only reported where there is initiation
# to measure. The floor is well below every real active promoter (lowest is 494).
FWHM_MIN = 100.0
W = 1000


def band(ax, s, a, col, lab):
    x = np.arange(-W, W + 1)
    ax.fill_between(x, 0, s, color=col, lw=0, label=lab)
    ax.fill_between(x, 0, -a, color="#999999", lw=0, label="antisense")
    ax.axhline(0, color="k", lw=.5)
    ax.axvline(0, color="k", ls=":", lw=.7)


# ---- fig22: the survey ----
fig, axes = plt.subplots(len(ORDER), 3, figsize=(15.5, 25.5))
for i, g in enumerate(ORDER):
    r = RR[g]
    cs = Z[f"{g}|cage_sense|prom"][M - W:M + W + 1]
    ca = Z[f"{g}|cage_anti|prom"][M - W:M + W + 1]
    ps = Z[f"{g}|procap_sense|prom"][M - W:M + W + 1]
    pa = Z[f"{g}|procap_anti|prom"][M - W:M + W + 1]
    band(axes[i, 0], cs, ca, "#1f4e9c", "CAGE sense")
    band(axes[i, 1], ps, pa, "#cc5500", "PRO-cap sense")
    body = Z[f"{g}|rna_seq_sense|body"]
    bx = (np.arange(len(body)) * BODY_BIN - BODY_UP) / 1000.0
    axes[i, 2].fill_between(bx, 0, body, color="#228833", lw=0)
    axes[i, 2].axvline(0, color="k", ls=":", lw=.7)
    sil = g in SILENT
    axes[i, 0].set_ylabel(f"{g}\n{r['class']}", fontsize=8.5,
                          color="#aa0000" if sil else "black",
                          fontweight="bold" if sil else "normal")
    axes[i, 0].text(.02, .88, f"peak {cs.max():,.0f}   anti/sense {r['cage_ratio']:.4f}",
                    transform=axes[i, 0].transAxes, fontsize=7)
    axes[i, 1].text(.02, .88, f"peak {ps.max():,.0f}   anti/sense {r['procap_ratio']:.3f}"
                              + (f"   width {r['procap_fwhm']} bp"
                                 if r["procap_sense"] >= FWHM_MIN else ""),
                    transform=axes[i, 1].transAxes, fontsize=7)
    axes[i, 2].text(.02, .88, f"mean over first 1.9 kb {r['rna_body_mean']:.2f}",
                    transform=axes[i, 2].transAxes, fontsize=7)
    for j in range(3):
        axes[i, j].tick_params(labelsize=6.5)
        axes[i, j].grid(alpha=.15)
    if i == 0:
        axes[i, 0].set_title("CAGE  (+-1 kb of TSS)", fontsize=11, fontweight="bold")
        axes[i, 1].set_title("PRO-cap  (+-1 kb of TSS)", fontsize=11, fontweight="bold")
        axes[i, 2].set_title("RNA-seq  (-5 to +45 kb)", fontsize=11, fontweight="bold")
        axes[i, 0].legend(fontsize=6, loc="lower left")
    if i == len(ORDER) - 1:
        axes[i, 0].set_xlabel("bp from TSS", fontsize=9)
        axes[i, 1].set_xlabel("bp from TSS", fontsize=9)
        axes[i, 2].set_xlabel("kb from TSS", fontsize=9)
fig.suptitle("Real genes in K562, AlphaGenome 1. Every gene is oriented so transcription runs "
             "left to right.\nSense above the axis, antisense below. Genes in red are from the "
             "wrong tissue and set the OFF floor.", fontsize=13, y=.998)
fig.tight_layout(rect=[0, 0, 1, .982])
fig.savefig(os.path.join(REPO, "figures", "fig22_real_gene_survey.png"), dpi=120)
print("wrote fig22")

# ---- fig23: designed against real ----
des = [r for r in CMP if r["kind"] == "designed" and r["label"] != "control"]
fig = plt.figure(figsize=(16, 9.5))
gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=.42, wspace=.28)

SHOW = [("real", "GAPDH", "GAPDH"), ("real", "ACTB", "ACTB"), ("real", "RPL13A", "RPL13A"),
        ("designed", "final", "TagBFP"), ("designed", "B_cage_rna_floor", "mScarlet"),
        ("designed", "PC_rna_procap", "eGFP")]
axA = fig.add_subplot(gs[0, :])
x = np.arange(-300, 301)
for k, lab, gene in SHOW:
    s = P[f"{k}|{lab}|{gene}|procap_sense"][1000 - 300:1000 + 301]
    nm = (f"real {lab}" if k == "real" else f"{lab} / {gene}")
    axA.plot(x, s / max(s.max(), 1e-9), lw=1.5 if k == "real" else 1.2,
             ls="-" if k == "real" else "--", label=nm)
axA.axvline(0, color="k", ls=":", lw=.8)
axA.set_xlim(-150, 150)
axA.set_xlabel("bp from the intended TSS", fontsize=10)
axA.set_ylabel("PRO-cap, scaled to each peak", fontsize=10)
axA.set_title("Shape of initiation. Real promoters (solid) fire at essentially one base; "
              "designed promoters (dashed) smear.", fontsize=11, fontweight="bold")
axA.legend(fontsize=8, ncol=2)
axA.grid(alpha=.2)

axB = fig.add_subplot(gs[1, 0])
rv = [RR[g]["procap_fwhm"] for g in ACTIVE]
dv = [r["procap_fwhm"] for r in des if r["procap_sense"] >= FWHM_MIN]
axB.boxplot([rv, dv], tick_labels=[f"real active\n(n={len(rv)})",
                                   f"designed\n(n={len(dv)})"], widths=.5)
for i, v in enumerate([rv, dv]):
    axB.scatter(np.full(len(v), i + 1) + np.random.uniform(-.08, .08, len(v)), v,
                s=40, zorder=3, color="#cc2222" if i else "#1f4e9c")
axB.set_yscale("log")
axB.set_ylabel("initiation width at half max (bp)", fontsize=9)
axB.set_title(f"median {np.median(rv):.0f} bp vs {np.median(dv):.0f} bp",
              fontsize=10, fontweight="bold")
axB.grid(alpha=.2, axis="y")

axC = fig.add_subplot(gs[1, 1])
sep = []
for k, nm in [("cage_sense", "CAGE"), ("dnase_max", "DNase"), ("procap_sense", "PRO-cap")]:
    a = float(np.median([RR[g][k] for g in ACTIVE]))
    s = float(np.median([RR[g][k] for g in SILENT]))
    sep.append((nm, a / s))
axC.bar([s[0] for s in sep], [s[1] for s in sep],
        color=["#1f4e9c", "#4477aa", "#cc5500"])
for i, (nm, v) in enumerate(sep):
    axC.text(i, v * 1.15, f"{v:,.0f}x", ha="center", fontsize=10, fontweight="bold")
axC.set_yscale("log")
axC.set_ylim(10, 20000)
axC.set_ylabel("active / silent, median of real genes", fontsize=9)
axC.set_title("Which readout tells ON from OFF", fontsize=10, fontweight="bold")
axC.grid(alpha=.2, axis="y")

axD = fig.add_subplot(gs[1, 2])
rr_ = [RR[g]["procap_ratio"] for g in ACTIVE]
dd_ = [r["procap_ratio"] for r in des]
axD.scatter(np.random.uniform(.9, 1.1, len(rr_)), rr_, s=45, color="#1f4e9c", label="real active")
axD.scatter(np.random.uniform(1.9, 2.1, len(dd_)), dd_, s=45, color="#cc2222", label="designed")
axD.axhline(0.25, color="green", ls="--", lw=1, label="divergence PASS (<0.25)")
axD.set_yscale("log")
axD.set_xticks([1, 2])
axD.set_xticklabels(["real active", "designed"])
axD.set_ylabel("antisense / sense in PRO-cap", fontsize=9)
axD.set_title(f"{sum(1 for v in dd_ if v < .25)} of {len(dd_)} designed promoters pass",
              fontsize=10, fontweight="bold")
axD.legend(fontsize=7)
axD.grid(alpha=.2, axis="y")
fig.suptitle("Designed promoters against real ones, judged by a model that was in no design "
             "loss", fontsize=13)
fig.savefig(os.path.join(REPO, "figures", "fig23_designed_vs_real.png"),
            dpi=130, bbox_inches="tight")
print("wrote fig23")

# ---- tables ----
with open(os.path.join(REPO, "data", "tables", "table17_real_genes.csv"), "w", newline="") as f:
    cols = ["gene", "class", "ensembl", "chrom", "tss", "strand", "cage_sense", "cage_anti",
            "cage_ratio", "cage_area160", "procap_sense", "procap_anti", "procap_ratio",
            "procap_peak_offset", "procap_fwhm", "rna_body_mean", "dnase_max", "atac_max"]
    w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    for g in ORDER:
        r = dict(RR[g])
        if r["procap_sense"] < FWHM_MIN:
            r["procap_fwhm"] = ""
        w.writerow(r)

with open(os.path.join(REPO, "data", "tables", "table18_designed_vs_real.csv"),
          "w", newline="") as f:
    cols = ["kind", "label", "gene", "procap_sense", "procap_ratio", "procap_fwhm",
            "procap_peak_offset", "cage_sense", "cage_ratio"]
    w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    for r in CMP:
        r = dict(r)
        if r["procap_sense"] < FWHM_MIN:
            r["procap_fwhm"] = ""
        w.writerow(r)
print("wrote table17, table18")

print()
print(f"real active PRO-cap width   median {np.median(rv):.0f} bp   {sorted(rv)}")
print(f"designed PRO-cap width      median {np.median(dv):.0f} bp   {sorted(dv)}")
for nm, v in sep:
    print(f"ON/OFF separation {nm:8s} {v:9,.0f}x")
print(f"antisense/sense real active median {np.median(rr_):.3f}, "
      f"designed median {np.median(dd_):.3f}")
print(f"designed promoters passing divergence: {sum(1 for v in dd_ if v < .25)}/{len(dd_)}")
