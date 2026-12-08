# Deletion / amplification tests for the synthetic-lethality atlas

**Date:** 29 Nov 2026 · **Folder:** `~/workspace/research_notes/synthetic-lethality-atlas-20261129/`
**Companion note:** `synthetic-lethality-atlas-20261129.md` (the atlas). This note runs the
tests the atlas left incomplete for lack of copy-number data. The copy-number file is now
on disk (see §1). Nothing in the atlas note itself is changed here; a dated addendum is
appended to the atlas note and to its one-table summary separately.

**Release / definition / denominator (same as the atlas):** DepMap Public **24Q4**,
CRISPR **Chronos** gene effect, **dependent = Chronos < −0.5**. Copy-number denominator
**n = 1,174** — the atlas's 1,178 lines minus the 4 lines with no copy-number data
(§1). Every test below is computed on the CN-overlap lines only, and the denominator
is stated per test. One definition per table; no gene-page marginals are mixed in.
All counts were computed from downloaded files, never from the portal screen. Every
headline number was recomputed a second time from the raw CSVs with independent code
(`step7_verify_deletion.py`): **60/60 checks passed, zero mismatches** (§8).

## Verdicts in one table

| # | Test | Verdict (one line) |
|---|---|---|
| T1 | MTAP deletion → PRMT5 / MAT2A | **No usable window.** PRMT5 nominal only (p = 0.044, q = 0.088, mean diff −0.186 — fails FDR and the mean cut); MAT2A null (OR 0.66, p = 0.55). 292/293 MTAP-deleted lines are also CDKN2A-deleted, so no MTAP-specific effect can be separated at all. |
| T2 | NF2 deletion → TEAD axis | **Still null.** Pan-cancer TEAD1 nominal only (p = 0.015, q = 0.087, mean diff −0.173); mesothelioma p = 0.36. Even NF2 loss by *either* mechanism (deletion OR truncating, n = 50) fails the pass filter pan-cancer and stays null in mesothelioma (p = 0.20). |
| T3 | CDKN2A deletion → CDK4 / CDK6 / EGFR | **D1's decisive test fails.** Deletion-defined CDKN2A does not predict EGFR dependency pan-cancer (OR 0.94, p = 0.76) and the within-HNSC effect *reverses* (OR 0.42, p = 0.17). CDK6 enrichment is real (OR 2.22, p = 1.1e-10) but fails the pre-registered mean-difference cut (−0.164) in every definition tried. CDK4 null. |
| T4 | PTEN deletion → B set (281 genes) | **Null at the primary definition** (0 passing; best EGLN1 q = 0.091). One exploratory passing pair at the strict homozygous-depth cut: PTEN-del≤0.25 → EGLN1 (n_alt = 17, OR 8.89, q = 0.011) — small-n, single screen, hypothesis-generating only. |
| T5 | BRCA1/2 deep deletion → PARP1 / PARP2 | **Does not reproduce.** PARP1 dependency is 0 in all BRCA-deleted lines (7 BRCA1-del, 20 BRCA2-del, 27 combined); PARP2 has a single dependent line (1/20 BRCA2-del, p = 0.050, q = 0.20). Same trapping-gap conclusion as the sequence-defined control. |
| T6 | ERBB2 / MYC amplification → B set | **ERBB2-amp: 6 passing pairs** (ERBB2, ERBB3, STXBP3, STX4, GRHL2, KLF5); only ERBB2, ERBB3 and STXBP3 survive the within-breast test. **MYC-amp: clean null** (0 of 281 prefiltered, 0 passing); MYC self-dependency is same-gene addiction on a 94.8%-dependent gene. |

## 1. The copy-number file — inspection and scale

**File:** `~/workspace/research_notes/dependency-biomarkers-20261129/data/OmicsCNGene_24Q4_figshare51065324.csv`
(DepMap 24Q4 `OmicsCNGene.csv`, Figshare file 51065324, 1,389,113,804 bytes).
**Structure:** 1,922 data rows × 38,591 columns. First column is ModelID (`ACH-…`);
remaining columns are `GENE (ENTREZ)`, e.g. `CDKN2A (1029)`, `MTAP (4507)`.
No duplicate ModelIDs. All nine genes this programme needs are present:
MTAP, CDKN2A, CDKN2B, NF2, PTEN, BRCA1, BRCA2, ERBB2, MYC.

**Scale — verified from the data, not assumed.** The task's suggested thresholds were
stated in log2 units, but the file is **linear relative copy number (diploid ~1.0),
not log2**. Evidence, computed in `step6_deletion_tests.py`:
- A 60-column evenly spaced sample (115,320 cells): global min 0.0000, median 1.0036,
  max 100.55, **zero negative values** (a log2 file would be centred near 0 with
  negatives throughout).
- Per-gene medians 0.77–1.19 (MTAP 0.83, CDKN2A 0.77, NF2 0.99, PTEN 0.99, BRCA1 1.01,
  BRCA2 0.98, ERBB2 1.02, MYC 1.19); homozygous CDKN2A-deleted lines sit near 0
  (538/1,922 lines ≤0.25); ERBB2 max 62.15 and MYC max 166.39 are high-level
  amplifications, as expected on a linear scale.

**Thresholds (linear units, with log2 equivalents).** Deep deletion **CN ≤ 0.5**
(≡ log2 relative CN ≤ −1); amplification **CN ≥ 2.0** (≡ log2 ≥ +1). Sensitivity cut:
homozygous-depth deletion **CN ≤ 0.25** (≡ log2 ≤ −2), and high amplification
CN ≥ 4. "WT" for a CN test means lines with CN data **not** in the altered class —
i.e. WT includes shallow loss, neutral and gain lines unless stated otherwise.
These cuts match the dependency-biomarkers programme's CN bins (amp ≥ 2.0, del ≤ 0.5),
which were derived from the same file.

**Overlap with the atlas lines:** 1,174 of the 1,178 atlas lines have CN data.
Missing (no CN row): ACH-000296, ACH-001039, ACH-001389, ACH-001835. All 21
mesothelioma lines have CN data. All 72 HNSC lines have CN data.

**File defect, and why it does not matter.** The last row (ACH-002163) has 4 empty
cells (MTAP, CDKN2B, BRCA1, MYC). Correction to the dependency-biomarkers
programme's docstring: the row is *not* truncated by field count — every line
including the last has exactly 38,591 fields; the defect is 4 empty cells. And
ACH-002163 is **not among the 1,178 CRISPR lines**, so it enters no test: all nine
genes have **zero NaN values among the 1,174 overlap lines** (every class-count
row below sums to exactly 1,174).

**Chronos missingness (audit).** The Chronos matrix contains 180,307 NaN cells
(0.85%). 18 of the 281 B-set genes have NaN Chronos values in some lines
(ANKRD36, C10orf95, CXADR, P3H3, RNASEK, SPRR1B, TIMM50, WDR49: 829 lines each;
LGALS9B, LRRC37A3, MZT2A, TUBA3D: 135; MT1G, MT1X, MT2A, TMSB10: 119; MT1E: 16;
UBC: 831). **None of the headline genes in any test below has a NaN Chronos value**
(PRMT5, MAT2A, TEAD1–4, YAP1, WWTR1, CDK4, CDK6, EGFR, PARP1, PARP2, ERBB2,
ERBB3, KLF5, STXBP3, STX4, GRHL2, EGLN1, DUSP4, FERMT2, MYC: all 0). For the
18 affected B genes, dependency counts treat NaN as not-dependent and means are
NaN, exactly as the atlas's matrix code would produce; their p-values are 1.0
(untested) and they cannot pass. Genome-wide dependency fractions on the
CN-overlap denominator reproduce the atlas exactly: PRMT5 1,105/1,174 (94.1%),
MAT2A 1,159/1,174 (98.7%).

## 2. Per-gene copy-number class counts (n = 1,174)

`deletion_cn_class_counts.csv`. Bins are disjoint except the "deep del ≤0.5" column,
which is the sum of the first two.

| Gene | ≤0.25 (hom-depth) | 0.25–0.5 | Deep del ≤0.5 | 0.5–0.8 (shallow loss) | 0.8–1.25 (neutral) | 1.25–2 (gain) | ≥2 (amplified) | ≥4 (high amp) |
|---|---|---|---|---|---|---|---|---|
| MTAP | 200 | 93 | **293** | 313 | 490 | 74 | 4 | 0 |
| CDKN2A | 354 | 75 | **429** | 248 | 433 | 61 | 3 | 0 |
| CDKN2B | 335 | 65 | **400** | 254 | 455 | 62 | 3 | 0 |
| NF2 | 4 | 13 | **17** | 240 | 821 | 96 | 0 | 0 |
| PTEN | 17 | 13 | **30** | 195 | 857 | 92 | 0 | 0 |
| BRCA1 | 0 | 7 | **7** | 107 | 894 | 161 | 5 | 1 |
| BRCA2 | 0 | 20 | **20** | 328 | 692 | 126 | 8 | 1 |
| ERBB2 | 0 | 6 | 6 | 91 | 878 | 160 | **39** | 25 |
| MYC | 0 | 0 | 0 | 29 | 543 | 427 | **175** | 69 |

Reading the table: CDKN2A/MTAP/CDKN2B loss is common and mostly homozygous-depth
(CDKN2A 354/429 ≤0.25); NF2 and PTEN deep deletion are uncommon (17 and 30 lines);
**no line in the panel reaches CN ≤ 0.25 for BRCA1 or BRCA2** (minima 0.364 and 0.321
in the full file) — true homozygous-depth BRCA1/2 deletion is essentially absent
from these lines, so the T5 "deep deletion" set is heterozygous-depth loss plus
impure homozygous loss; ERBB2 amplification is 39 lines (25 high-amp); MYC
amplification is common (175 lines, 69 high-amp).

## 3. Statistics (same discipline as the atlas)

Per (A,B): two-sided Fisher's exact test on B-dependent (Chronos < −0.5) in
A-altered vs A-WT lines; mean Chronos difference (alt minus WT); OR = (a·d)/(b·c)
(inf if b·c = 0 and a·d > 0; 1.0 if a·d = 0 too — the atlas convention).
**Pass filter:** dep_alt ≥ 5, mean Chronos difference ≤ −0.20, OR ≥ 2, BH FDR < 0.05.
BH is over the pairs tested in each test family, stated per test below. Small
pre-specified families: Fisher computed for every pair. Large families (PTEN,
ERBB2, MYC vs the 281-gene B set): Fisher computed only for directionally
prefiltered pairs (OR ≥ 1.5, dep_alt ≥ 3, mean difference ≤ −0.15), untested pairs
assigned p = 1, BH over m = 281 — the atlas's conservative convention. The B set
is the atlas's 281 Chronos-matrix genes (269 recurrent + 15 canonical effectors,
DNA2 excluded — no Chronos column).

## 4. T1 — MTAP deletion → PRMT5 / MAT2A

`deletion_T1_mtap.csv`. BH family m = 2 (the two pre-specified MTAP tests).
Genome-wide context: PRMT5 is dependent in 94.1% of lines, MAT2A in 98.7% — the
KO window the atlas warned about is 5.9 and 1.3 percentage points of WT lines
respectively.

| A | B | n_alt | B-dep alt | B-dep WT | Mean alt vs WT (diff) | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|---|
| MTAP-del ≤0.5 | PRMT5 | 293 | 283/293 (96.6%) | 822/881 (93.3%) | −1.144 vs −0.957 (−0.186) | 2.03 | 0.044 | 0.088 | **No** |
| MTAP-del ≤0.5 | MAT2A | 293 | 288/293 (98.3%) | 871/881 (98.9%) | −1.770 vs −1.721 (−0.049) | 0.66 | 0.55 | 0.55 | **No** |

**The 9p21 structure (the result that matters most here).** MTAP deletion is
almost entirely a subset of CDKN2A deletion:

| | CDKN2A-del | CDKN2A not del | Total |
|---|---|---|---|
| MTAP-del | **292** | **1** | 293 |
| MTAP not del | 137 | 744 | 881 |
| Total | 429 | 745 | 1,174 |

292/293 MTAP-deleted lines (99.7%) are also CDKN2A-deleted; only **one** line is
MTAP-deleted without CDKN2A deletion, so the stratified test of MTAP with CDKN2A
held constant is **not runnable** in the CDKN2A-not-deleted stratum (n_alt = 1;
that single line is PRMT5- and MAT2A-dependent, Fisher p = 1.0 — meaningless).
Within the CDKN2A-deleted stratum (n = 429), MTAP deletion adds nothing:
PRMT5 282/292 (96.6%) vs 130/137 (94.9%), OR 1.52, p = 0.43, mean diff −0.162;
MAT2A 287/292 (98.3%) vs 136/137 (99.3%), OR 0.42, p = 0.67. The CDKN2A-deletion
comparator itself shows the same PRMT5 numbers as MTAP (412/429, 96.0% vs 93.0%
WT, p = 0.039 nominal) — the nominal MTAP→PRMT5 signal is a **9p21-block effect,
not an MTAP-specific effect**, and it fails the pass filters anyway (q = 0.088,
mean diff −0.186 above the −0.20 cut). Strict-cut sensitivity (MTAP ≤ 0.25,
n = 200): PRMT5 OR 1.60, p = 0.25, mean diff −0.226; MAT2A OR 0.82, p = 0.73 —
no rescue. CDKN2B is co-deleted with MTAP in 285/293 lines (the 9p21 block is
MTAP–CDKN2B–CDKN2A).

**Verdict: no usable KO window.** The textbook MTAP–PRMT5/MAT2A interaction is not
detectable as a knockout dependency in this panel — PRMT5 is 93.3% dependent even
in WT lines, so a knockout screen cannot separate MTAP-deleted from WT lines, and
the one nominal signal is confounded 99.7% by CDKN2A co-deletion. This does not
refute the drug-level interaction (partial PRMT5/MAT2A inhibition in MTAP-null
cells, as with PARP trapping — see the atlas §Q4 lesson); it says a CRISPR-KO
dependency screen is the wrong instrument for it, exactly as the atlas found for
BRCA/PARP.

## 5. T2 — NF2 deletion → TEAD1/2/3/4, YAP1, WWTR1

`deletion_T2_nf2_pancancer.csv`, `deletion_T2_nf2_mesothelioma.csv`,
`deletion_T2_nf2_combined_pancancer.csv`, `deletion_T2_nf2_combined_mesothelioma.csv`.
BH family m = 6 in each set. NF2 deep deletion: only 17 lines (4 at ≤0.25).

**Pan-cancer (n = 1,174):**

| B | n_alt | B-dep alt | B-dep WT | Mean diff | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|
| TEAD1 | 17 | 7/17 (41.2%) | 190/1,157 (16.4%) | −0.173 | 3.56 | 0.015 | 0.087 | **No** |
| YAP1 | 17 | 8/17 (47.1%) | 252/1,157 (21.8%) | −0.183 | 3.19 | 0.033 | 0.099 | **No** |
| TEAD3 | 17 | 3/17 (17.6%) | 75/1,157 (6.5%) | −0.044 | 3.09 | 0.098 | 0.20 | **No** |
| TEAD4 | 17 | 1/17 (5.9%) | 23/1,157 (2.0%) | −0.103 | 3.08 | 0.30 | 0.45 | **No** |
| WWTR1 | 17 | 6/17 (35.3%) | 286/1,157 (24.7%) | −0.068 | 1.66 | 0.39 | 0.47 | **No** |
| TEAD2 | 17 | 0/17 (0%) | 5/1,157 (0.4%) | −0.038 | 0.00 | 1.0 | 1.0 | **No** |

**Mesothelioma (all 21 lines have CN data; 6 NF2-deleted):**

| B | n_alt | B-dep alt | B-dep WT | Mean diff | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|
| TEAD3 | 6 | 3/6 (50.0%) | 2/15 (13.3%) | −0.134 | 6.50 | 0.11 | 0.69 | **No** |
| TEAD1 | 6 | 4/6 (66.7%) | 6/15 (40.0%) | −0.174 | 3.00 | 0.36 | 1.0 | **No** |
| TEAD2 | 6 | 0/6 | 0/15 | −0.070 | 1.00 | 1.0 | 1.0 | **No** |
| TEAD4 | 6 | 1/6 (16.7%) | 2/15 (13.3%) | −0.055 | 1.30 | 1.0 | 1.0 | **No** |
| YAP1 | 6 | 3/6 (50.0%) | 7/15 (46.7%) | −0.018 | 1.14 | 1.0 | 1.0 | **No** |
| WWTR1 | 6 | 3/6 (50.0%) | 6/15 (40.0%) | −0.022 | 1.50 | 1.0 | 1.0 | **No** |

**The two NF2-loss mechanisms are disjoint.** Zero of the 17 NF2-deleted lines
carries a truncating (VEP HIGH) NF2 sequence variant, and zero of the 33
NF2-HIGH lines is NF2-deleted. In mesothelioma the same holds: the 6 deleted
lines (ACH-000569, ACH-000645, ACH-001547, ACH-001558, ACH-001560, ACH-001562)
and the 3 truncating lines (ACH-000086, ACH-000153, ACH-000319) are disjoint
sets. So the fair "NF2 loss" test is the union — **NF2 loss by either mechanism,
n = 50 pan-cancer, n = 9 in mesothelioma:**

| Test | B | n_alt | B-dep alt vs WT | Mean diff | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|
| Combined, pan-cancer | TEAD1 | 50 | 19/50 (38.0%) vs 178/1,124 (15.8%) | −0.178 | 3.26 | 2.8e-04 | 0.0017 | **No** (mean cut) |
| Combined, pan-cancer | YAP1 | 50 | 18/50 (36.0%) vs 21.5% | −0.175 | 2.05 | 0.023 | 0.045 | **No** (mean cut) |
| Combined, pan-cancer | WWTR1 | 50 | 20/50 (40.0%) vs 24.2% | −0.132 | 2.09 | 0.018 | 0.045 | **No** (mean cut) |
| Combined, mesothelioma | TEAD1 | 9 | 6/9 (66.7%) vs 4/12 (33.3%) | −0.197 | 4.00 | 0.20 | 0.60 | **No** |
| Combined, mesothelioma | TEAD3 | 9 | 4/9 (44.4%) vs 1/12 (8.3%) | −0.119 | 8.80 | 0.12 | 0.60 | **No** |

**Verdict: still null.** The atlas's caveat said deletion-defined NF2 loss would,
if anything, bias *toward* finding an association. It does not: the
deletion-defined test is nominal-only pan-cancer (TEAD1 q = 0.087) and null in
mesothelioma (p = 0.36). Combining both loss mechanisms strengthens the
pan-cancer signal to genome-wide significance for TEAD1 (q = 0.0017) but it
**still fails the pre-registered pass filter** — mean difference −0.178 against
the −0.20 cut — and mesothelioma stays null (p = 0.20, n_alt = 9). The negative
control stands: NF2 loss, by sequence or by deletion, does not predict TEAD1
dependency. Caveat, kept in: n_alt is small (17 deleted, 50 combined), so a
weak effect cannot be excluded — but no passing association exists at any
definition tried.

## 6. T3 — CDKN2A deletion → CDK4 / CDK6 / EGFR

`deletion_T3_cdkn2a.csv`, `deletion_T3_cdkn2a_strict.csv`,
`deletion_T3_cdkn2a_anyloss.csv`. BH family m = 4 (3 pan-cancer tests +
within-HNSC EGFR, the pre-specified test). HNSC lines with CN data: 72;
CDKN2A-deleted within HNSC: 22.

**Pan-cancer (n = 1,174):**

| B | n_alt | B-dep alt | B-dep WT | Mean diff | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|
| CDK6 | 429 | 270/429 (62.9%) | 323/745 (43.4%) | −0.164 | 2.22 | 1.1e-10 | 4.5e-10 | **No** (mean cut) |
| CDK4 | 429 | 306/429 (71.3%) | 476/745 (63.9%) | +0.016 | 1.41 | 0.010 | 0.020 | **No** |
| EGFR | 429 | 79/429 (18.4%) | 144/745 (19.3%) | +0.030 | 0.94 | 0.76 | 0.76 | **No** |

**Within HNSC (n = 72):**

| B | n_alt | B-dep alt | B-dep WT | Mean diff | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|
| EGFR | 22 | 12/22 (54.5%) | 37/50 (74.0%) | +0.198 | 0.42 | 0.17 | 0.23 | **No** (reversed) |
| CDK6 | 22 | 15/22 (68.2%) | 40/50 (80.0%) | +0.165 | 0.54 | 0.37 | — | **No** (reversed) |
| CDK4 | 22 | 14/22 (63.6%) | 29/50 (58.0%) | −0.046 | 1.27 | 0.80 | — | **No** |

**Why the deletion test and the sequence test disagree — the two definitions
pick almost disjoint line sets.** CDKN2A-deleted: 429 lines; CDKN2A-truncating
(HIGH): 94 lines; overlap: **11 lines**. Within HNSC the overlap is **zero**
(22 deleted, 25 truncating, 0 shared). This is expected biology — a line
inactivates CDKN2A by deletion *or* by truncating mutation, rarely both — but
it means the two D1 tests were run on different populations. The atlas's
sequence-defined result reproduces exactly from the mutation matrices
(`step6b`, independent code path): within-HNSC CDKN2A-HIGH → EGFR, 21/25
(84.0%) vs 28/47 (59.6%), mean diff −0.238, OR 3.56, **p = 0.0383** — the
atlas's p = 0.038 to three decimals. The deletion-defined test on the disjoint
set goes the other way (54.5% vs 74.0%). Combining both loss mechanisms
(any-loss, n = 512 pan-cancer, n = 47 in HNSC) washes the signal out entirely:
pan-cancer EGFR OR 1.49, p = 0.0086, mean diff −0.038 (fails); within-HNSC EGFR
33/47 (70.2%) vs 16/25 (64.0%), OR 1.33, p = 0.61.

**CDK6: a real enrichment that never clears the mean cut.** CDKN2A-deleted lines
are CDK6-dependent more often than WT in every definition tried — deletion
OR 2.22, p = 1.1e-10; strict ≤0.25 (n = 354) OR 2.46, p = 5.0e-12, mean diff
−0.177; any-loss (n = 512) OR 2.41, p = 2.4e-13, mean diff **−0.197** — three
thousandths short of the −0.20 cut. The mean shift stays small because CDK6 is
dependent in 43–50% of WT lines: a 20-point enrichment on a 43% baseline moves
the mean by less than −0.20 by construction. The cut is **not** moved a second
time (the atlas already relaxed it once, −0.25 → −0.20, for ARID1A→ARID1B);
moving it to fit this result would be p-hacking. CDK6 stays a **near-miss**:
significant enrichment, fails the pre-registered pass filter. Within HNSC the
CDK6 signal reverses (68.2% vs 80.0% WT — HNSC lines are usually CDK6-dependent
regardless of CDKN2A), so there is no HNSC window either. CDK4 is null in every
definition (pan-cancer mean diff +0.016; strict +0.051).

**Verdict: D1's decisive test fails.** The atlas named EGFR dependency in
CDKN2A-deleted lines as the decisive test component for candidate D1
(CDKN2A-truncating → EGFR). The deletion-defined test is null pan-cancer and
reversed within HNSC, and the combined any-loss test is null within HNSC
(p = 0.61). D1's signal is confined to the small truncating-mutation subset
(94 lines, 25 in HNSC) and does not generalise to CDKN2A loss as a class — and
CDKN2A loss in patients is overwhelmingly deletion, not truncating mutation.
D1 is therefore **downgraded: not supported by its decisive test**. It is not
refuted inside the truncating subset, where the atlas's numbers stand, but it
cannot be presented as a CDKN2A-loss → EGFR candidate without the deletion
failure stated alongside. The CDK6 enrichment is the more robust CDKN2A-loss
signal in this panel, and it fails the pass filter on the mean-difference
criterion.

## 7. T4 — PTEN deletion → the B set (281 genes)

`deletion_T4_pten_bset.csv` (primary, CN ≤ 0.5), `deletion_T4_pten_strict_bset.csv`
(strict, CN ≤ 0.25, full 281-gene screen), `deletion_T4_pten_strict.csv`
(4-gene re-test — superseded, see below). BH over m = 281 in both full screens.

**Primary definition (PTEN-del ≤ 0.5, n_alt = 30): 0 passing.** 8 of 281 pairs
prefiltered for Fisher; 3 nominal p < 0.05. Best rows:

| B | n_alt | B-dep alt | B-dep WT | Mean diff | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|
| EGLN1 | 30 | 11/30 (36.7%) | 128/1,144 (11.2%) | −0.201 | 4.60 | 3.3e-04 | 0.091 | **No** (FDR) |
| DUSP4 | 30 | 6/30 (20.0%) | 65/1,144 (5.7%) | −0.222 | 4.15 | 0.0074 | 1.0 | **No** |
| FERMT2 | 30 | 20/30 (66.7%) | 529/1,144 (46.2%) | −0.368 | 2.33 | 0.040 | 1.0 | **No** |
| ITGAV | 30 | 21/30 (70.0%) | 596/1,144 (52.1%) | −0.260 | 2.15 | 0.064 | 1.0 | **No** |

EGLN1 is the single near-miss: it clears every filter except FDR (q = 0.091
against 0.05), with the mean difference (−0.201) just inside the cut.

**Strict cut (PTEN-del ≤ 0.25, n_alt = 17), full 281-gene screen: 1 passing.**
17 of 281 prefiltered; 11 nominal p < 0.05; 1 passing:

| B | n_alt | B-dep alt | B-dep WT | Mean diff | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|
| **EGLN1** | 17 | 9/17 (52.9%) | 130/1,157 (11.2%) | −0.281 | 8.89 | 3.8e-05 | **0.011** | **Yes** |
| PEA15 | 17 | 3/17 (17.6%) | 16/1,157 (1.4%) | −0.168 | 15.28 | 0.0021 | 0.30 | No |
| LMNA | 17 | 9/17 (52.9%) | 243/1,157 (21.0%) | −0.252 | 4.23 | 0.0040 | 0.38 | No |
| FERMT2 | 17 | 13/17 (76.5%) | 536/1,157 (46.3%) | −0.641 | 3.77 | 0.015 | 0.64 | No |
| DUSP4 | 17 | 4/17 (23.5%) | 67/1,157 (5.8%) | −0.252 | 5.01 | 0.016 | 0.64 | No |

**A correction, stated plainly.** An intermediate step re-tested only the 4
primary near-miss genes at the strict cut with BH over 4, and FERMT2 "passed"
there (q = 0.021). That was selective re-testing of the winners. The honest
check is the full 281-gene screen above: under BH over 281, FERMT2 is q = 0.64
and DUSP4 q = 0.64 — the 4-gene result was a multiple-testing artefact and is
withdrawn. Only EGLN1 survives the full screen.

**Verdict: null at the primary definition; one exploratory passing pair at the
strict cut.** PTEN-del≤0.25 → EGLN1 passes every filter (dep_alt 9 ≥ 5, mean
diff −0.281, OR 8.89, q = 0.011), but it rests on **n_alt = 17** — below the
atlas's n_alt < 20 exploratory threshold — at a sensitivity definition, in a
single screen, with no mechanism established. EGLN1 (PHD2) is the prolyl
hydroxylase that marks HIF-α for degradation, and PTEN loss activates
PI3K/AKT/mTOR → HIF signalling, so a hypothesis exists — labelled as a
hypothesis, not evidence. Decisive test: EGLN1 inhibitor (or HIF-pathway)
sensitivity in isogenic PTEN-knockout vs parental lines, with HIF readout.
EGLN1 is **not** an atlas entry; it is a hypothesis-generating lead. Note also
that PTEN deletion is uncommon in this panel (30 lines at ≤0.5, 17 at ≤0.25),
so all T4 statements are small-n.

## 8. T5 — BRCA1/BRCA2 deep deletion → PARP1 / PARP2

`deletion_T5_brca.csv`, `deletion_T5_brca_combined.csv`. BH family m = 4.
BRCA1-del: 7 lines; BRCA2-del: 20 lines; combined (either): 27 lines.
No line reaches CN ≤ 0.25 for either gene (§2).

| A | B | n_alt | B-dep alt | B-dep WT | Mean diff | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|---|
| BRCA1-del ≤0.5 | PARP1 | 7 | 0/7 (0%) | 30/1,167 (2.6%) | −0.058 | 0.00 | 1.0 | 1.0 | **No** |
| BRCA1-del ≤0.5 | PARP2 | 7 | 0/7 (0%) | 3/1,167 (0.3%) | −0.017 | 0.00 | 1.0 | 1.0 | **No** |
| BRCA2-del ≤0.5 | PARP1 | 20 | 0/20 (0%) | 30/1,154 (2.6%) | +0.027 | 0.00 | 1.0 | 1.0 | **No** |
| BRCA2-del ≤0.5 | PARP2 | 20 | 1/20 (5.0%) | 2/1,154 (0.2%) | −0.031 | 30.32 | 0.050 | 0.20 | **No** |
| BRCA1/2-del (either) | PARP1 | 27 | 0/27 (0%) | 30/1,147 (2.6%) | +0.005 | 0.00 | 1.0 | 1.0 | **No** |
| BRCA1/2-del (either) | PARP2 | 27 | 1/27 (3.7%) | 2/1,147 (0.2%) | −0.028 | 22.02 | 0.067 | 0.13 | **No** |

The single PARP2-dependent BRCA2-deleted line drives the OR of 30.32 — one line,
nominal p = 0.050, q = 0.20. PARP2 dependency genome-wide is 3/1,174 (0.3%).

**Verdict: does not reproduce.** Deletion-defined BRCA1/2 loss does not predict
PARP1 dependency (0 dependent lines in every BRCA-deleted set) or PARP2
dependency. Same conclusion as the sequence-defined control, now with the
deletion definition tested: the PARP/BRCA interaction is invisible to a
knockout screen because PARP inhibitors kill by trapping, not by removing PARP
protein. Caveats, kept in: BRCA1-del n = 7 is underpowered, and no line reaches
homozygous-depth (≤0.25) deletion for either gene, so a test restricted to true
homozygous BRCA deletion could not be run at all — report it as not run for
that reason, not as negative evidence about homozygous loss specifically.

## 9. T6 — Amplification sensitisers: ERBB2 and MYC → the B set

`deletion_T6_erbb2_amp_bset.csv`, `deletion_T6_myc_amp_bset.csv`,
`deletion_T6_erbb2_amp_within_breast.csv`, `deletion_T6_erbb2_amp_ge4.csv`,
`deletion_T6_myc_self.csv`. BH over m = 281 in both full screens.

### ERBB2 amplification (≥2.0, n_alt = 39): 6 passing pairs

14 of 281 prefiltered for Fisher; 12 nominal p < 0.05; **6 passing**:

| B | n_alt | B-dep alt | B-dep WT | Mean diff | OR | Fisher p | BH q | Pass |
|---|---|---|---|---|---|---|---|---|
| ERBB2 | 39 | 32/39 (82.1%) | 145/1,135 (12.8%) | −0.984 | 31.21 | 2.4e-21 | 6.8e-19 | **Yes** |
| ERBB3 | 39 | 19/39 (48.7%) | 93/1,135 (8.2%) | −0.411 | 10.64 | 1.3e-10 | 1.8e-08 | **Yes** |
| STXBP3 | 39 | 32/39 (82.1%) | 361/1,135 (31.8%) | −0.385 | 9.80 | 3.1e-10 | 2.9e-08 | **Yes** |
| STX4 | 39 | 30/39 (76.9%) | 337/1,135 (29.7%) | −0.440 | 7.89 | 3.1e-09 | 2.2e-07 | **Yes** |
| GRHL2 | 39 | 15/39 (38.5%) | 64/1,135 (5.6%) | −0.346 | 10.46 | 4.8e-09 | 2.7e-07 | **Yes** |
| KLF5 | 39 | 20/39 (51.3%) | 269/1,135 (23.7%) | −0.204 | 3.39 | 2.5e-04 | 0.012 | **Yes** |

Near-miss: ERBB2-amp → EGFR, 17/39 (43.6%) vs 18.2% WT, OR 3.48, p = 2.9e-04,
q = 0.012 — clears FDR but fails the mean-difference cut (−0.153).

**Lineage profile of the 39 ERBB2-amp lines:** invasive breast carcinoma 14,
esophagogastric adenocarcinoma 6, esophageal squamous 4, HNSC 3, endometrial 2,
NSCLC 2, ovarian 2, breast DCIS 2, colorectal 1, non-Hodgkin lymphoma 1,
bile-duct IPNB 1, ampullary 1. Top-lineage share 0.36 (breast). **Within-breast
test** (48 breast lines with CN data, 14 ERBB2-amp) splits the six:

| B | Within-breast: B-dep alt vs WT | Mean diff | OR | Fisher p | BH q (m=6) | Pass |
|---|---|---|---|---|---|---|
| ERBB2 | 11/14 (78.6%) vs 5/34 (14.7%) | −1.254 | 21.27 | 4.7e-05 | 1.5e-04 | **Yes** |
| ERBB3 | 9/14 (64.3%) vs 2/34 (5.9%) | −0.761 | 28.80 | 5.1e-05 | 1.5e-04 | **Yes** |
| STXBP3 | 13/14 (92.9%) vs 12/34 (35.3%) | −0.229 | 23.83 | 3.2e-04 | 6.4e-04 | **Yes** |
| STX4 | 11/14 (78.6%) vs 15/34 (44.1%) | −0.246 | 4.64 | 0.054 | 0.081 | **No** |
| GRHL2 | 7/14 (50.0%) vs 8/34 (23.5%) | −0.336 | 3.25 | 0.094 | 0.11 | **No** |
| KLF5 | 3/14 (21.4%) vs 6/34 (17.6%) | −0.029 | 1.27 | 1.0 | 1.0 | **No** |

**Co-amplification check** (is the B gene itself amplified in ERBB2-amp lines?
CN ≥ 2): ERBB2 39/39 by construction (median CN 8.40 in amp lines, 0/1,135 in
the rest); ERBB3 1/39 (2.6%); STXBP3 0/39; STX4 0/39; GRHL2 5/39 (12.8%,
median CN 1.43); KLF5 0/39. None of the passing pairs is a co-amplification
artefact. **Stricter cut** (ERBB2 ≥ 4.0, n = 25): all six still pass pan-cancer
(KLF5 mean diff exactly −0.200, q = 0.0096 — on the cut, not inside it).

**Classification.** ERBB2 → ERBB2 is **same-gene addiction** (oncogene addiction,
like KRAS → KRAS in the atlas — listed so it is not mistaken for synthetic
lethality). ERBB2 → ERBB3 is **same-pathway** (the HER2–HER3 heterodimer is
established biology; ERBB3 dependency 48.7% vs 8.2% WT is the strongest
cross-gene signal here). STXBP3 survives the within-breast test with a large
effect (92.9% vs 35.3%) but has no established mechanism linking it to HER2 —
**hypothesis-generating**: STXBP3/STX4 are vesicle-fusion (SNARE) machinery and
HER2-amplified cells carry a high trafficking load, which is a hypothesis, not
evidence; STXBP3 is also 31.8% dependent in WT lines, so the window is
moderate. STX4, GRHL2 and KLF5 fail the within-breast test and are
**lineage-suspect** (GRHL2 and KLF5 are epithelial transcription factors; the
pan-cancer signal is likely carried by the breast enrichment of ERBB2-amp
lines). No ERBB2-amp pair is a paralog synthetic lethality, and none is a
cross-pathway candidate of the D1 kind.

### MYC amplification (≥2.0, n_alt = 175): clean null

**0 of 281 pairs prefiltered for Fisher; 0 nominal p < 0.05; 0 passing.** No B
gene shows even a directional enrichment worth a Fisher test in MYC-amplified
lines. MYC itself is not in the 281-gene B set, so MYC-amp → MYC was tested
separately: 174/175 (99.4%) vs 939/999 (94.0%) WT, mean diff −0.429, OR 11.12,
p = 7.4e-04 — **same-gene addiction on a 94.8%-dependent gene**, not synthetic
lethality; the absolute window is 5.4 points on a 94% baseline.

## 10. What this changes in the atlas

- **MTAP → PRMT5/MAT2A: tested, no window.** The atlas's "incomplete" for MTAP
  is closed as a negative: the interaction is not detectable by knockout
  dependency, and 99.7% 9p21 co-deletion makes an MTAP-specific KO test
  impossible in this panel. The drug-level interaction is untouched by this
  result (see §4).
- **NF2 → TEAD1: tested, still null.** Deletion-defined and combined-loss
  definitions both fail; the atlas's negative control stands and is now
  stronger (the "bias toward finding an association" caveat has been tested
  and does not produce one).
- **D1 (CDKN2A → EGFR): downgraded.** Its decisive test — deletion-defined
  CDKN2A — fails (null pan-cancer, reversed within HNSC). The candidate's
  signal is confined to the truncating-mutation subset. CDK6 enrichment under
  CDKN2A loss is real but fails the pass filter on the mean-difference cut in
  every definition.
- **PTEN → B set: null at the primary definition; one exploratory lead.**
  PTEN-del≤0.25 → EGLN1 passes the full 281-gene screen at the strict cut
  (n_alt = 17, q = 0.011) — hypothesis-generating, not an atlas entry.
- **BRCA1/2 → PARP1/PARP2: tested, does not reproduce** under the deletion
  definition either; same trapping-gap conclusion.
- **Amplification: ERBB2-amp yields 6 passing pairs** (2 same-gene/same-pathway,
  1 breast-robust unexplained — STXBP3 — and 3 lineage-suspect); **MYC-amp
  yields nothing**. The atlas gains no new paralog synthetic lethality and no
  new cross-pathway candidate from the copy-number tests.
- **Unchanged:** the 14 ranked atlas entries, the WRN/MSI and paralog
  conclusions, and all caveats (cross-release mutation data, KO ≠ drug
  response, lineage as dominant confounder). The atlas's pass filter was not
  moved: the CDK6 near-miss (−0.197 vs the −0.20 cut) and the NF2-combined
  near-miss (−0.178) are reported as failures, not re-cut to pass.

## 11. Files and reproducibility

All files in `~/workspace/research_notes/synthetic-lethality-atlas-20261129/`:

| File | Contents |
|---|---|
| `deletion-tests-20261129.md` | This report |
| `step6_deletion_tests.py` | Main script: CN load + scale diagnostics + T1–T6 |
| `step6b_deletion_followups.py` | NaN audit; NF2 combined loss; CDKN2A definition overlap + atlas reproduction; ERBB2-amp lineage / within-breast / co-amp; PTEN strict 4-gene re-test |
| `step6c_pten_strict_screen.py` | PTEN strict-cut full 281-gene screen; MYC self-test |
| `step7_verify_deletion.py` | Independent re-computation from raw CSVs (60/60 checks OK) |
| `deletion_cn_class_counts.csv` | Per-gene CN class counts (n = 1,174) |
| `deletion_T1_mtap.csv` | MTAP tests + 9p21 comparator/stratified/strict rows |
| `deletion_T2_nf2_pancancer.csv` / `deletion_T2_nf2_mesothelioma.csv` | NF2-del → TEAD axis |
| `deletion_T2_nf2_combined_pancancer.csv` / `deletion_T2_nf2_combined_mesothelioma.csv` | NF2 loss by either mechanism |
| `deletion_T3_cdkn2a.csv` / `deletion_T3_cdkn2a_strict.csv` / `deletion_T3_cdkn2a_anyloss.csv` | CDKN2A-del tests, strict cut, any-loss |
| `deletion_T4_pten_bset.csv` | PTEN-del → all 281 B genes (primary) |
| `deletion_T4_pten_strict.csv` | PTEN strict 4-gene re-test (superseded — see §7) |
| `deletion_T4_pten_strict_bset.csv` | PTEN-del≤0.25 → all 281 B genes (full screen) |
| `deletion_T5_brca.csv` / `deletion_T5_brca_combined.csv` | BRCA1/2-del → PARP1/PARP2 |
| `deletion_T6_erbb2_amp_bset.csv` / `deletion_T6_myc_amp_bset.csv` | ERBB2-amp / MYC-amp → all 281 B genes |
| `deletion_T6_erbb2_amp_within_breast.csv` / `deletion_T6_erbb2_amp_ge4.csv` | ERBB2-amp follow-ups |
| `deletion_T6_myc_self.csv` | MYC-amp → MYC self-test (MYC not in B set) |

Sources: dependency `research_notes/vrk1-codependency-20261108/CRISPRGeneEffect.csv` +
`Model.csv` (24Q4, 1,178 × 17,916 — verified from the raw files in step 7);
copy number `research_notes/dependency-biomarkers-20261129/data/OmicsCNGene_24Q4_figshare51065324.csv`
(24Q4, Figshare file 51065324); mutation matrices `mutation_high_matrix.npz`
(26Q3-era file joined by ModelID — mutation-based results remain **directional**,
as in the atlas; the CN-based results in this note are same-release 24Q4).

Nothing in the DepMap manuscript, the TEAD ranked-indications file, the RTG
proposal draft, the two paper drafts, or any earlier programme's files was
edited. The two atlas files received a dated addendum only (see the addendum
sections in `synthetic-lethality-atlas-20261129.md` and `one-table-summary.md`).
