from pathlib import Path as _P
"""Figures for the synthetic lethality atlas paper (resource paper).

Run: cd ~/workspace/research_notes/synthetic-lethality-paper-20261129 && python3 figures/make_figures.py
All plotted numbers are recomputed from the atlas CSVs in
~/workspace/research_notes/synthetic-lethality-atlas-20261129/ , except where
noted inline (MSI->WRN direct computation and genome-wide pan-essential
fractions, both taken from the atlas note, which step5_verify.py recomputed
independently from the raw CSVs: 13/13 headline pairs matched exactly).

DepMap Public 24Q4; dependent = Chronos < -0.5; denominator n = 1,178 lines.
"""
import csv
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ATLAS = str(_P(__file__).resolve().parent.parent / "data" / "derived")
BASE = str(_P(__file__).resolve().parent.parent)

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})


def load_passing(fname):
    return {(r["A"], r["B"]): r for r in csv.DictReader(open(os.path.join(ATLAS, fname)))}


s1 = load_passing("screen_S1_anyvariant_passing_revised.csv")
s2 = load_passing("screen_S2_truncating_passing_revised.csv")
s1_strict = load_passing("screen_S1_passing.csv")
s2_strict = load_passing("screen_S2_passing.csv")
assert len(s1) == 660 and len(s2) == 934, (len(s1), len(s2))
assert len(s1_strict) == 371 and len(s2_strict) == 870
union = set(s1) | set(s2)
assert len(union) == 1326, len(union)
n_wrn = sum(1 for _, b in union if b == "WRN")
n_rpl = sum(1 for _, b in union if b == "RPL22L1")
assert (n_wrn, n_rpl) == (931, 210), (n_wrn, n_rpl)
# Fisher-tested (prefiltered) pair counts, from the screen output files.
n_tested_s1 = sum(1 for _ in open(os.path.join(ATLAS, "screen_S1_anyvariant_prefiltered.csv"))) - 1
n_tested_s2 = sum(1 for _ in open(os.path.join(ATLAS, "screen_S2_truncating_prefiltered.csv"))) - 1
assert (n_tested_s1, n_tested_s2) == (3366, 24415), (n_tested_s1, n_tested_s2)

# ---------------------------------------------------------------- Figure 1
# (a) screen flow; (b) composition of the 1,326 revised passing pairs.
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.25, 1]})
ax = axes[0]
labels = ["Pairs\ntested", "Fisher-\ntested", "Strict pass\n(mean diff\n\u2264 \u22120.25)", "Revised pass\n(mean diff\n\u2264 \u22120.20)", "Atlas\nentries"]
vals = [1202118, n_tested_s1 + n_tested_s2, 371 + 870, 1326, 14]
ax.bar(range(len(vals)), vals, color=["#9ecae1", "#6baed6", "#4292c6", "#1b6ca8", "#08306b"])
ax.set_yscale("log")
ax.set_xticks(range(len(vals)))
ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel("Pairs (log scale)")
ax.set_title("(a) From 1.2M tested pairs to 14 entries", fontsize=10)
for i, v in enumerate(vals):
    ax.text(i, v * 1.25, f"{v:,}", ha="center", fontsize=8.5, fontweight="bold")
ax.set_ylim(5, 5e6)
ax = axes[1]
comp = [("B = WRN\n(shared MSI state)", n_wrn, "#c0392b"),
        ("B = RPL22L1\n(RPL22-loss proxies)", n_rpl, "#e67e22"),
        ("All other B genes", 1326 - n_wrn - n_rpl, "#1b6ca8")]
ax.barh([0], [comp[0][1]], color=comp[0][2], height=0.55)
ax.barh([0], [comp[1][1]], left=[comp[0][1]], color=comp[1][2], height=0.55)
ax.barh([0], [comp[2][1]], left=[comp[0][1] + comp[1][1]], color=comp[2][2], height=0.55)
import matplotlib.patches as mpatches
ax.text(comp[0][1] / 2, 0, f"{comp[0][1]} ({100 * comp[0][1] / 1326:.0f}%)", ha="center",
        va="center", fontsize=9, color="white", fontweight="bold")
short_lab = ["WRN — 931 (70%)", "RPL22L1 — 210 (16%)", "Other B — 185 (14%)"]
ax.legend(handles=[mpatches.Patch(color=c, label=s) for (_, _, c), s in zip(comp, short_lab)],
          loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, fontsize=8.5, frameon=False,
          handlelength=1.2, columnspacing=1.0)
ax.set_xlim(0, 1326)
ax.set_yticks([])
ax.set_xlabel("Distinct passing (A, B) pairs (n = 1,326)")
ax.set_title("(b) Two blocks are 86% of all passing pairs", fontsize=10)
fig.suptitle("Figure 1 — Triage collapses 1,326 passing pairs to 14 ranked entries",
             fontsize=11)
fig.text(0.01, 0.005,
         "DepMap Public 24Q4; dependent = Chronos < \u22120.5; n = 1,178 lines. Pass filter: dep_alt \u2265 5, "
         "OR \u2265 2, BH FDR < 0.05, mean Chronos difference \u2264 \u22120.20 (revised; strict \u2264 \u22120.25 gave 1,241). "
         "931 WRN pairs and 210 RPL22L1 pairs each collapse to a single entry (see text).",
         fontsize=7.5, ha="left", va="bottom", wrap=True)
plt.tight_layout(rect=[0, 0.09, 1, 0.94])
fig.savefig(f"{BASE}/figures/fig1_screen_flow.png", dpi=200)
fig.savefig(f"{BASE}/figures/fig1_screen_flow.pdf")
plt.close(fig)
print("fig1 done:", vals, "WRN", n_wrn, "RPL22L1", n_rpl)

# ---------------------------------------------------------------- Figure 2
# The 14 ranked entries: (a) odds ratio (log scale); (b) B-dependency, A-altered vs WT.
# Rows 1-13 from the passing CSVs (screen noted); B1 (MSI->WRN) is the direct
# computation from the atlas (step4/step5: n_alt 77, 23/77 vs 29/1,101, OR 15.74,
# p = 1.7e-15), which is not a screen row because MSI is a state, not a gene.
entries = [
    ("A1  ARID1A \u2192 ARID1B", s2[("ARID1A", "ARID1B")]),
    ("A2  SMARCA4 \u2192 SMARCA2", s2[("SMARCA4", "SMARCA2")]),
    ("A3  STAG2 \u2192 STAG1", s2[("STAG2", "STAG1")]),
    ("A4  RPL22 \u2192 RPL22L1", s2[("RPL22", "RPL22L1")]),
    ("B1  MSI/dMMR \u2192 WRN *", {"OR": "15.74", "dep_frac_alt": "0.299", "dep_frac_wt": "0.026",
                                    "n_alt": "77", "dep_alt": "23"}),
    ("C1  APC \u2192 CTNNB1", s2[("APC", "CTNNB1")]),
    ("C1b  APC \u2192 TCF7L2", s2[("APC", "TCF7L2")]),
    ("C2  RB1 \u2192 E2F3", s2[("RB1", "E2F3")]),
    ("C2b  RB1 \u2192 SKP2", s2[("RB1", "SKP2")]),
    ("C3  BRAF \u2192 DUSP4", s1[("BRAF", "DUSP4")]),
    ("C3b  BRAF \u2192 PEA15", s1[("BRAF", "PEA15")]),
    ("C4  KRAS \u2192 KRAS", s1[("KRAS", "KRAS")]),
    ("D1  CDKN2A \u2192 EGFR", s2[("CDKN2A", "EGFR")]),
    ("E1  MSH3 \u2192 MDM2", s2[("MSH3", "MDM2")]),
]
assert len(entries) == 14
ors = [float(r["OR"]) for _, r in entries]
fa = [100 * float(r["dep_frac_alt"]) for _, r in entries]
fw = [100 * float(r["dep_frac_wt"]) for _, r in entries]
labels = [e[0] for e in entries]
y = np.arange(len(entries))
fig, axes = plt.subplots(1, 2, figsize=(10, 5.6), sharey=True,
                         gridspec_kw={"width_ratios": [1, 1.15]})
ax = axes[0]
ax.scatter(ors, y, s=70, color="#1b6ca8", zorder=3)
ax.axvline(1, color="grey", lw=0.8, ls="--")
ax.set_xscale("log")
ax.set_xlim(1, 400)
ax.set_xlabel("Odds ratio (log scale; dashed = 1, no effect)")
ax.set_title("(a) Enrichment (odds ratio)", fontsize=10)
for i, v in enumerate(ors):
    ax.text(v * 1.15, i, f"{v:.1f}" if v < 100 else f"{v:.0f}", va="center", fontsize=8)
ax = axes[1]
ax.barh(y + 0.2, fa, height=0.4, color="#1b6ca8", label="A-altered lines")
ax.barh(y - 0.2, fw, height=0.4, color="#d9d9d9", label="A-WT lines")
ax.set_xlabel("Lines dependent on B, % (Chronos < \u22120.5)")
ax.set_title("(b) Penetrance: B-dependency in A-altered vs WT lines", fontsize=10)
ax.legend(fontsize=8, loc="lower right")
axes[0].set_yticks(y)
axes[0].set_yticklabels(labels, fontsize=8.5)
axes[0].invert_yaxis()
fig.suptitle("Figure 2 — The 14 ranked atlas entries: enrichment and penetrance",
             fontsize=11)
fig.text(0.01, 0.005,
         "* B1 (MSI/dMMR \u2192 WRN) is a direct computation on the MSI-HIGH state (77 lines), not a screen row; "
         "all other rows are Screen S2 (truncating, VEP HIGH) except C3/C3b/C4, which are Screen S1 (any-variant). "
         "ORs and fractions recomputed from the atlas passing files. Penetrance is partial even for the strongest "
         "paralog pairs (ARID1A \u2192 ARID1B: 20.5%).",
         fontsize=7.5, ha="left", va="bottom", wrap=True)
plt.tight_layout(rect=[0, 0.09, 1, 0.94])
fig.savefig(f"{BASE}/figures/fig2_ranked_entries.png", dpi=200)
fig.savefig(f"{BASE}/figures/fig2_ranked_entries.pdf")
plt.close(fig)
print("fig2 done; ORs:", [round(o, 1) for o in ors])

# ---------------------------------------------------------------- Figure 3
# Controls: (a) BRCA/PARP and CDKN2A/CDK nulls, from control_pairs.csv;
# (b) pan-essential genome-wide dependency (atlas text, from the Chronos matrix);
# (c) NF2->TEAD1 mesothelioma negative control (meso_nf2_control.json + atlas).
controls = { (r["A"], r["B"], r["kind"]): r
             for r in csv.DictReader(open(os.path.join(ATLAS, "control_pairs.csv"))) }
fig, axes = plt.subplots(1, 3, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.2, 1, 0.9]})
ax = axes[0]
ctrl_rows = [
    ("BRCA1 \u2192 PARP1\n(trunc.)", controls[("BRCA1", "PARP1", "high")]),
    ("BRCA2 \u2192 PARP1\n(trunc.)", controls[("BRCA2", "PARP1", "high")]),
    ("BRCA1 \u2192 PARP2\n(trunc.)", controls[("BRCA1", "PARP2", "high")]),
    ("BRCA1 \u2192 POLQ\n(trunc.)", controls[("BRCA1", "POLQ", "high")]),
    ("CDKN2A \u2192 CDK4\n(trunc.)", controls[("CDKN2A", "CDK4", "high")]),
    ("CDKN2A \u2192 CDK6\n(trunc.)", controls[("CDKN2A", "CDK6", "high")]),
]
yy = np.arange(len(ctrl_rows))
ax.barh(yy + 0.2, [100 * float(r["dep_frac_alt"]) for _, r in ctrl_rows], height=0.4,
        color="#c0392b", label="A-altered")
ax.barh(yy - 0.2, [100 * float(r["dep_frac_wt"]) for _, r in ctrl_rows], height=0.4,
        color="#d9d9d9", label="A-WT")
ax.set_yticks(yy)
ax.set_yticklabels([c[0] for c in ctrl_rows], fontsize=8)
ax.invert_yaxis()
ax.set_xlabel("Lines dependent on B, %")
ax.set_title("(a) Canonical pairs that do\nnot reproduce in KO data", fontsize=10)
ax.legend(fontsize=8)
ax = axes[1]
# Genome-wide dependency fractions stated in the atlas (Chronos < -0.5, n = 1,178).
pan = [("ATR", 99.2), ("WEE1", 100.0), ("CHEK1", 100.0), ("MAT2A", 98.7),
       ("PRMT5", 94.1), ("CDK4", 66.7)]
yy = np.arange(len(pan))
ax.barh(yy, [v for _, v in pan], color="#7f7f7f", height=0.6)
ax.set_yticks(yy)
ax.set_yticklabels([p[0] for p in pan], fontsize=9)
ax.invert_yaxis()
ax.set_xlim(0, 105)
ax.set_xlabel("All 1,178 lines dependent, %")
ax.set_title("(b) Pan-essential effectors:\nuntestable by design", fontsize=10)
for i, (_, v) in enumerate(pan):
    ax.text(v + 1, i, f"{v:.1f}%", va="center", fontsize=8)
ax = axes[2]
# Mesothelioma NF2-LoF -> TEAD1: 2/3 vs 8/18, Fisher p = 0.5865 (atlas, step5).
ax.bar([0, 1], [2 / 3 * 100, 8 / 18 * 100], color=["#1b6ca8", "#d9d9d9"], width=0.6)
ax.set_xticks([0, 1])
ax.set_xticklabels(["NF2 LoF\n(n = 3)", "NF2 WT\n(n = 18)"], fontsize=8.5)
ax.set_ylabel("TEAD1-dependent, %")
ax.set_ylim(0, 100)
ax.set_title("(c) NF2 \u2192 TEAD1,\nmesothelioma (n = 21)", fontsize=10)
ax.text(0, 72, "2/3", ha="center", fontsize=9, fontweight="bold")
ax.text(1, 50, "8/18", ha="center", fontsize=9, fontweight="bold")
ax.text(0.5, 92, "Fisher p = 0.5865", ha="center", fontsize=8.5)
fig.suptitle("Figure 3 — Controls: what a CRISPR-knockout screen cannot see",
             fontsize=11)
fig.text(0.01, 0.005,
         "DepMap Public 24Q4; dependent = Chronos < \u22120.5; n = 1,178 lines. (a) Pre-specified controls from "
         "control_pairs.csv (truncating definition). (b) Genome-wide dependency fractions from the atlas note. "
         "(c) Mesothelioma 21-line set, NF2 loss-of-function vs TEAD1 dependency; the 2 \u00d7 2 table is "
         "[[2, 1], [8, 10]], reproducing the twenty-cancer programme's p = 0.586 exactly.",
         fontsize=7.5, ha="left", va="bottom", wrap=True)
plt.tight_layout(rect=[0, 0.10, 1, 0.93])
fig.savefig(f"{BASE}/figures/fig3_controls.png", dpi=200)
fig.savefig(f"{BASE}/figures/fig3_controls.pdf")
plt.close(fig)
print("fig3 done")

# ---------------------------------------------------------------- Figure 4
# Per-cancer recurrence of the four paralog pairs (finalist_per_cancer_recurrence.csv).
rec = list(csv.DictReader(open(os.path.join(ATLAS, "finalist_per_cancer_recurrence.csv"))))
pairs = [("ARID1A", "ARID1B"), ("SMARCA4", "SMARCA2"), ("STAG2", "STAG1"), ("RPL22", "RPL22L1")]
cancers = []
for r in rec:
    if (r["A"], r["B"]) in pairs and r["cancer"] not in cancers:
        cancers.append(r["cancer"])
short = {"Bladder Urothelial Carcinoma": "Bladder", "Colorectal Adenocarcinoma": "Colorectal",
         "Endometrial Carcinoma": "Endometrial", "Esophagogastric Adenocarcinoma": "Esophagogastric",
         "Invasive Breast Carcinoma": "Breast", "Mature B-Cell Neoplasms": "Mature B-cell",
         "Non-Small Cell Lung Cancer": "NSCLC", "Ovarian Epithelial Tumor": "Ovarian",
         "Pancreatic Adenocarcinoma": "Pancreatic", "Diffuse Glioma": "Diffuse glioma",
         "Ewing Sarcoma": "Ewing"}
mat = np.full((len(pairs), len(cancers)), np.nan)
ann = [["" for _ in cancers] for _ in pairs]
for r in rec:
    if (r["A"], r["B"]) in pairs:
        i = pairs.index((r["A"], r["B"]))
        j = cancers.index(r["cancer"])
        mat[i, j] = float(r["frac_alt"])
        ann[i][j] = f"{r['dep_alt']}/{r['n_alt']}"
fig, ax = plt.subplots(figsize=(10, 3.6))
masked = np.ma.masked_invalid(mat)
im = ax.imshow(masked, cmap="Blues", vmin=0, vmax=1, aspect="auto")
ax.set_xticks(range(len(cancers)))
ax.set_xticklabels([short.get(c, c) for c in cancers], fontsize=8.5, rotation=30, ha="right")
ax.set_yticks(range(len(pairs)))
ax.set_yticklabels([f"{a} \u2192 {b}" for a, b in pairs], fontsize=9)
for i in range(len(pairs)):
    for j in range(len(cancers)):
        if not np.isnan(mat[i, j]):
            ax.text(j, i, ann[i][j], ha="center", va="center", fontsize=8,
                    color="white" if mat[i, j] > 0.5 else "black")
ax.set_title("Figure 4 — Per-cancer recurrence of the four paralog pairs\n"
             "(fraction of A-altered lines dependent on B; cell = dependent / altered)", fontsize=10)
fig.colorbar(im, ax=ax, label="Fraction of A-altered lines B-dependent")
plt.tight_layout()
fig.savefig(f"{BASE}/figures/fig4_paralog_recurrence.png", dpi=200)
fig.savefig(f"{BASE}/figures/fig4_paralog_recurrence.pdf")
plt.close(fig)
print("fig4 done; cancers:", cancers)
# ---------------------------------------------------------------- Figure 5
# Deletion and amplification tests (copy-number leg), from the deletion CSVs.
# (a) B-dependency in CN-altered vs WT lines for the headline deletion tests;
# (b) ERBB2-amplification odds ratios for the six passing pairs, with
# within-breast survivors (ERBB2, ERBB3, STXBP3) filled.
def del_row(fname, a_sub, b):
    for r in csv.DictReader(open(os.path.join(ATLAS, fname))):
        if a_sub in r["A"] and r["B"] == b:
            return r
    raise KeyError((fname, a_sub, b))

panel_a = [
    ("MTAP-del \u2192 PRMT5", del_row("deletion_T1_mtap.csv", "MTAP-del<=0.5", "PRMT5")),
    ("MTAP-del \u2192 MAT2A", del_row("deletion_T1_mtap.csv", "MTAP-del<=0.5", "MAT2A")),
    ("NF2-del \u2192 TEAD1\n(pan-cancer)", del_row("deletion_T2_nf2_pancancer.csv", "NF2-del", "TEAD1")),
    ("NF2-del \u2192 TEAD1\n(mesothelioma)", del_row("deletion_T2_nf2_mesothelioma.csv", "NF2-del", "TEAD1")),
    ("CDKN2A-del \u2192 EGFR\n(pan-cancer)", del_row("deletion_T3_cdkn2a.csv", "pan-cancer", "EGFR")),
    ("CDKN2A-del \u2192 EGFR\n(within HNSC)", del_row("deletion_T3_cdkn2a.csv", "within HNSC", "EGFR")),
    ("CDKN2A-del \u2192 CDK6\n(pan-cancer)", del_row("deletion_T3_cdkn2a.csv", "pan-cancer", "CDK6")),
    ("BRCA1/2-del \u2192 PARP1", del_row("deletion_T5_brca_combined.csv", "BRCA1/2-del", "PARP1")),
]
t6 = [r for r in csv.DictReader(open(os.path.join(ATLAS, "deletion_T6_erbb2_amp_bset.csv")))
      if r["pass"] == "True"]
assert len(t6) == 6, len(t6)
wb = {r["B"]: r["pass"] == "True" for r in
      csv.DictReader(open(os.path.join(ATLAS, "deletion_T6_erbb2_amp_within_breast.csv")))}
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios": [1.15, 1]})
ax = axes[0]
yy = np.arange(len(panel_a))
ax.barh(yy + 0.2, [100 * float(r["dep_frac_alt"]) for _, r in panel_a], height=0.4,
        color="#1b6ca8", label="CN-altered lines")
ax.barh(yy - 0.2, [100 * float(r["dep_frac_wt"]) for _, r in panel_a], height=0.4,
        color="#d9d9d9", label="WT lines")
ax.set_yticks(yy)
ax.set_yticklabels([p[0] for p in panel_a], fontsize=8)
ax.invert_yaxis()
ax.set_xlabel("Lines dependent on B, % (Chronos < \u22120.5)")
ax.set_title("(a) Deletion tests: none passes the atlas filters", fontsize=10)
ax.legend(fontsize=8, loc="lower right")
ax = axes[1]
ors6 = [float(r["OR"]) for r in t6]
labs6 = [f"ERBB2-amp \u2192 {r['B']}" for r in t6]
surv = [wb.get(r["B"], False) for r in t6]
yy = np.arange(len(t6))
ax.scatter(ors6, yy, s=80, color="#1b6ca8",
           marker="o", zorder=3)
for i, s in enumerate(surv):
    if not s:
        ax.scatter(ors6[i], yy[i], s=80, facecolors="none", edgecolors="#1b6ca8", zorder=4)
ax.axvline(1, color="grey", lw=0.8, ls="--")
ax.set_xscale("log")
ax.set_xlim(1, 100)
ax.set_yticks(yy)
ax.set_yticklabels(labs6, fontsize=8.5)
ax.invert_yaxis()
ax.set_xlabel("Odds ratio (log scale; dashed = 1)")
ax.set_title("(b) ERBB2-amp: six passing pairs", fontsize=10)
for i, v in enumerate(ors6):
    ax.text(v * 1.15, i, f"{v:.1f}", va="center", fontsize=8)
fig.suptitle("Figure 5 — Deletion and amplification tests (copy-number leg)", fontsize=11)
fig.text(0.01, 0.005,
         "DepMap Public 24Q4 copy number; deep deletion CN \u2264 0.5, amplification CN \u2265 2.0; "
         "n = 1,174 lines with copy-number data. (a) Headline deletion tests, CN-altered vs WT. "
         "(b) Filled = survives the within-breast test (ERBB2, ERBB3, STXBP3); open = lineage-suspect "
         "(STX4, GRHL2, KLF5). All plotted numbers from the deletion-test CSVs.",
         fontsize=7.5, ha="left", va="bottom", wrap=True)
plt.tight_layout(rect=[0, 0.09, 1, 0.94])
fig.savefig(f"{BASE}/figures/fig5_deletion_tests.png", dpi=200)
fig.savefig(f"{BASE}/figures/fig5_deletion_tests.pdf")
plt.close(fig)
print("fig5 done; ERBB2-amp ORs:", [round(o, 1) for o in ors6])

print("ALL FIGURES DONE")
