# Synthetic lethality atlas from DepMap — PARP/BRCA-model screen

**Date:** 29 Nov 2026 · **Folder:** `~/workspace/research_notes/synthetic-lethality-atlas-20261129/`

**Release / definition / denominator (applies to every table):** DepMap Public **24Q4**,
CRISPR **Chronos** gene effect, **dependent = Chronos < −0.5**, denominator **n = 1,178**
cell lines (including the 137 non-cancerous lines, the same convention as the
twenty-cancer programme). One definition per table; no gene-page
dependency-probability marginals are mixed in. "Wild-type" (WT) means no
sequence variant in the mutation file — not "gene intact" (see copy-number
caveat). All counts were computed from downloaded files, never from the portal
screen. Every headline number was recomputed a second time from the raw CSVs
with independent code (`step5_verify.py`): **13/13 headline pairs matched
exactly, and the NF2 mesothelioma control reproduced at p = 0.5865.**

## Headline answer (by question)

**Q1 — How many pairs pass the filters?** Two screens tested **1,202,118 pairs**
(S1: 579,422; S2: 622,696). Under the pre-registered strict filter
(dep_alt ≥ 5, mean Chronos difference ≤ −0.25, OR ≥ 2, BH FDR < 0.05),
**371 (S1) + 870 (S2) pairs pass** — but 1,113 of the 1,241 pair-rows are
two biologies (see Q2), and the strict mean-difference cut wrongly excluded
the textbook paralog pair ARID1A→ARID1B (mean difference −0.224, OR 38.4,
FDR 6.6e-16), because only ~20% of ARID1A-altered lines are ARID1B-dependent
and a partial-penetrance effect makes a small mean shift by construction. The
filter was therefore relaxed to mean difference ≤ −0.20, stated here rather
than hidden: revised passing **660 (S1) + 934 (S2) = 1,326 distinct (A,B)
pairs**. The atlas below is what survives triage of those 1,326 pairs —
**14 ranked entries**, not 1,326 pairs.

**Q2 — What is actually in the 1,326 pairs?** Two blocks dominate, and both
collapse to one entry each:
- **931 pairs (70%) have B = WRN.** They are not 931 synthetic lethalities.
  They are one shared state — microsatellite instability / mismatch-repair
  deficiency — with 931 marker genes. The single collapsed entry is
  **MSI/dMMR → WRN** (77 MSI-HIGH lines, 23/77 WRN-dependent, 29.9% vs 2.6%
  WT, OR 15.7, p = 1.7e-15). This is the published WRN–MSI synthetic
  lethality, now with a Phase 1 inhibitor in patients (see §5).
- **210 pairs (16%) have B = RPL22L1.** 127 of their 180 S2 A-genes have ≥50%
  of altered lines inside RPL22-HIGH lines: they are proxies for RPL22 loss.
  The single collapsed entry is **RPL22 → RPL22L1**, and it survives every
  de-confounding test, including *within* MSI lines (see §4).
- The remaining **185 pairs** are the rest of the atlas: 3 more paralog pairs,
  the Wnt and RB/E2F same-pathway blocks, one druggable cross-pathway
  candidate (CDKN2A → EGFR), and one unexplained association (MSH3 → MDM2).

**Q3 — The genuine synthetic lethalities (paralog pairs)?** Four, all
truncating-mutation (VEP HIGH) defined, all surviving within-lineage tests:
**ARID1A → ARID1B** (OR 38.4 — the cleanest selectivity in the atlas: WT
dependency 0.7%), **SMARCA4 → SMARCA2** (OR 24.6, NSCLC 13/21 vs 10% WT),
**STAG2 → STAG1** (OR 23.7, glioma 5/7 vs 0/65 WT), **RPL22 → RPL22L1**
(OR 29.2, 61.2% vs 5.1% WT). All four B genes are **not assessed** in the
28 Nov druggability filter — no druggability verdict is given for them here.

**Q4 — Does the PARP/BRCA model reproduce in CRISPR knockout data? No.**
BRCA1/BRCA2 mutation does not predict PARP1 dependency (BRCA2-HIGH → PARP1:
4/42 dependent, 9.5% vs 2.3% WT, p = 0.0195 nominal, mean difference −0.061 —
fails every pass filter; BRCA1 → PARP1 p = 0.41/0.098). PARP2 dependency is
zero in BRCA-mutant lines. This is the expected knockout-vs-drug gap: PARP
inhibitors kill BRCA-mutant cells by **trapping** PARP on DNA, not by removing
PARP protein, so a knockout screen cannot see the interaction. **A CRISPR-KO
atlas is the wrong instrument for trapping-based synthetic lethality** — stated
plainly, because it bounds everything else in this report.

**Q5 — The NF2/TEAD1 negative control? Reproduced exactly.** In the 21
mesothelioma lines, NF2 loss-of-function does not predict TEAD1 dependency:
2/3 LoF lines vs 8/18 WT lines dependent, **Fisher p = 0.5865** (the
twenty-cancer programme's 0.586). Pan-cancer the enrichment is nominal only
(any-variant p = 0.0117, LoF p = 0.0068) and does not survive genome-wide
correction (FDR 0.78 / 0.95 in the 14 Nov screen) or the atlas pass filters.
**Q6 — Any druggable B gene in a genuine cross-pathway pair?** Only one
candidate: **CDKN2A → EGFR** (EGFR is druggable now; 39/94 CDKN2A-HIGH lines
EGFR-dependent, 41.5% vs 17.1% WT, OR 3.45, q = 3.1e-04; survives
within-head-and-neck test at p = 0.038 nominal). It needs independent
validation before any use. No other druggable-now B gene (CDK6, FGFR1, ITGAV)
appears in a passing cross-pathway pair.

## Data and sources

| Source | File | What was verified |
|---|---|---|
| Dependency (24Q4) | `research_notes/vrk1-codependency-20261108/CRISPRGeneEffect.csv` + `Model.csv` | **1,178 lines × 17,916 genes**; TEAD1-dependent **197/1,178 (16.7%)**, matching the programme |
| Somatic mutations (26Q3-era file) | `browser_downloads/sess-1145554613/browser-download-20261108T082841.719973602Z-1-OmicsSomaticMutations.csv` (642 MB) | **1,392,076 rows** counted from the file; **1,178/1,178 (100%)** 24Q4 lines covered; 20,003 genes with ≥1 variant, 17,729 with ≥1 LikelyLoF variant |
| Copy number | **NOT AVAILABLE** — no `OmicsCNGene`/`OmicsCN*` file anywhere on disk | See "What could not be verified" below |
| Twenty-cancer B set | `multi-cancer-selective-targets-20261120/*/top20.csv` (19 cancers) + `depmap-tnbc-selective-targets-20261120/top20.csv` | **385 slots, 269 distinct genes** — reproduced exactly, after normalising the Ewing file's `"GENE (ENTREZ)"` symbols; 200 singletons, matching the programme synthesis |
| Druggability verdicts | `druggability-filter-20261128/one-table-verdicts.md` | Reused, not redone: 4 druggable now (EGFR, CDK6, FGFR1, ITGAV), 2 with work (CXADR, UBE2S), 19 hard |

**Cross-release warning (kept in):** the mutation file carries no release stamp;
its row/model counts are those established for the 26Q3-era file in the 14 Nov
screen. It is joined to 24Q4 dependency data by ModelID (ACH-…). Mutation
calls are essentially stable between adjacent releases, but every
mutation-based result here is **directional**, not same-release. The NF2
counts reproduce the 14 Nov screen exactly (any-variant 44 lines, LoF 33
lines), which is the internal consistency check for the join.

**Correction to the 14 Nov "LoF-only" definition (kept in):** DepMap's
`LikelyLoF` flag is broad, not truncating-only — it flags 2,547/2,667 TP53
rows as LikelyLoF while only 833 are VEP HIGH impact, and 444/509 CDKN2A rows
vs 281 HIGH. The 14 Nov screen's "LoF-only" results therefore used a
likely-damaging flag, not a truncating-only definition. This atlas's Screen 2
uses **VEP HIGH impact (nonsense / frameshift / splice)** as the strict
truncating definition instead. For NF2 the two definitions give the identical
33-line set, so the NF2 control is unaffected. For TP53 they differ sharply
(HIGH 275 lines vs LikelyLoF 779 lines).

**Copy-number failure (kept in):** the matching 24Q4 `OmicsCNGene.csv`
(Figshare file 51065324, 1.39 GB) and `OmicsAbsoluteCNGene.csv` (file 51065303,
238 MB) were identified in the Figshare 24Q4 article (27993248) but could not
be downloaded from this VM: `ndownloader.figshare.com` returns an empty 202
with an AWS WAF challenge, and `depmap.org` returns a Cloudflare Turnstile
verification page. A live-browser download is the unblocker for that step.
Consequence: **every deletion/amplification test is incomplete** — MTAP →
PRMT5/MAT2A, NF2/CDKN2A/PTEN/BRCA1/2 deep deletion, and any amplification
sensitiser (e.g. ERBB2 → ?) were not run and nothing was substituted.
"Wild-type" throughout means "no sequence variant in the file".

## Method

**Scope (all-vs-all is infeasible: ~18,000 × ~18,000 pairs).**
- **A (sensitiser), Screen S1 any-variant:** genes mutated (any variant) in
  ≥50/1,178 lines — **2,062 genes**.
- **A, Screen S2 truncating:** genes with a VEP HIGH-impact variant in
  ≥10/1,178 lines — **2,216 genes**.
- **B (effector), both screens:** the 269 recurrent dependency genes + 15
  canonical synthetic-lethality effectors (PARP1, PARP2, ATR, PRMT5, MAT2A,
  ARID1B, SMARCA2, STAG1, POLQ, WRN, CHEK1, WEE1, CDK4, USP1, DNA2) =
  **282 genes, of which 281 are in the Chronos matrix (DNA2 has no column)**
  and 2 of the 15 (STAG1, USP1) were already in the 269.
- **Pairs tested:** S1 **579,422**; S2 **622,696**; total **1,202,118**.

**Test per (A,B):** two-sided Fisher's exact test on B-dependent
(Chronos < −0.5) in A-altered vs A-WT lines; mean Chronos difference
(A-altered minus A-WT). Fisher was computed only for directionally prefiltered
pairs (OR ≥ 1.5, dep_alt ≥ 3, mean difference ≤ −0.15): S1 3,366 pairs, S2
24,415 pairs. Benjamini–Hochberg FDR over **m = all pairs in the screen**,
untested pairs assigned p = 1 (conservative).

**Pass filters (pre-registered, then one stated revision):** dep_alt ≥ 5,
OR ≥ 2.0, BH FDR < 0.05, and mean Chronos difference ≤ −0.25. The mean
difference cut excluded ARID1A → ARID1B (−0.224) despite OR 38.4 and FDR
6.6e-16, because a partial-penetrance interaction (only 20.5% of altered
lines dependent) makes a small mean shift by construction. The cut was relaxed
to **≤ −0.20** and both counts are reported: strict 371 (S1) + 870 (S2);
revised **660 (S1) + 934 (S2) = 1,326 distinct (A,B) pairs**. No other
threshold was changed, and the triage gates below — not the pass filter —
decide what enters the atlas.

**Triage gates (applied to all 1,326 passing pairs):**
1. **Collapse shared-state blocks.** When many A genes predict the same B,
   test whether the A genes are markers of one state (MSI; RPL22 loss) rather
   than independent sensitisers: overlap of A-altered lines with the state,
   and re-testing after excluding state lines.
2. **Lineage gate.** For each pair, the share of A-altered lines in the single
   largest cancer (OncotreePrimaryDisease) and the effect *within* that cancer
   (Fisher p, mean difference). A pair whose effect vanishes within its top
   lineage is lineage, not synthetic lethality. 53/1,241 original passing
   pair-rows had ≥50% of altered lines in one lineage.
3. **Per-cancer recurrence.** For finalists, B-dependency in A-altered vs
   A-WT lines within each cancer with ≥5 A-altered lines.
4. **Class assignment.** Paralog SL (A and B are paralogs / same complex);
   shared-state SL (A is a state, e.g. MSI); same-pathway addiction
   (A and B in one pathway — real, but not synthetic lethality); same-gene
   addiction (A = B); lineage artefact; unexplained.
5. **Small groups flagged exploratory:** any entry resting on n_alt < 20 is
   labelled exploratory with its line count.

**Pre-specified controls (computed directly, not via the screens):**
BRCA1/2 → PARP1/PARP2, ATM → ATR, ARID1A → ARID1B, SMARCA4 → SMARCA2,
STAG2 → STAG1, CDKN2A → CDK4/CDK6, TP53 → WEE1/CHEK1, BRCA1 → POLQ,
ATM → CHEK1, KRAS → KRAS, BRAF → DUSP4, and the NF2 → TEAD1/2/3/4/YAP1/WWTR1
negative control (pan-cancer and the exact 21-line mesothelioma set).
TEAD1 is not in the B set (never a top-20 gene), so the NF2 control was
computed separately by design.

## The atlas — ranked entries

Ranking: paralog SL first (strongest, most recurrent, cleanest WT
selectivity), then the shared-state entry, then same-pathway addiction, then
the single cross-pathway candidate and the unexplained association. Druggability
verdicts are the 28 Nov filter's, reused only; "not assessed" means the gene
was not among the 25 recurrent genes the filter assessed — no verdict is
invented for it.

### Class A — Paralog synthetic lethality (genuine; the core of the atlas)

**A1. ARID1A (truncating) → ARID1B.** S2: n_alt 127; dependent 26/127
(20.5%) vs 7/1,051 WT (0.7%); mean Chronos −0.211 vs +0.014 (diff −0.224);
OR 38.39; Fisher p = 1.4e-20; BH q = 6.6e-16. S1 (any-variant, n = 170):
26/170 (15.3%) vs 0.7% WT, OR 25.8, p = 4.2e-17, q = 1.3e-12. The cleanest
selectivity in the atlas: ARID1B dependency is essentially absent in WT lines
(0.7%), so the therapeutic window is defined by the altered lines alone.
Penetrance is partial (only ~1 in 5 ARID1A-truncating lines are ARID1B
dependent) — which is why the mean difference is small and the original
≤ −0.25 cut missed it. Recurrence (cancers with ≥5 ARID1A-HIGH lines):
endometrial 5/21 (WT 0/7), ovarian 5/15 (WT 0/43), esophagogastric 2/9
(WT 0/36), bladder 1/8, breast 1/5, mature B-cell 2/6, pancreatic 2/11 —
**7 cancers with signal, WT dependency 0.0 in every one**. Heterogeneity
flag: colorectal 0/12 ARID1A-HIGH lines ARID1B-dependent (and NSCLC 0/6) —
in MSI-heavy colorectal cancer, ARID1A mutations are often passengers, so the
pair does not travel there. Druggability of ARID1B: **not assessed** in the
28 Nov filter. Prediction (labelled as such): ARID1B-selective degradation
would be the therapeutic route; no clinical ARID1B agent is verified here.

**A2. SMARCA4 (truncating) → SMARCA2.** S2: n_alt 53; dependent 19/53
(35.8%) vs 24/1,125 WT (2.2%); mean −0.345 diff; OR 24.59; p = 5.1e-16;
q = 1.2e-11. S1 (any-variant, n = 154): 26/154 (16.9%) vs 1.8% WT, OR 11.4,
p = 2.0e-13. Recurrence: NSCLC 13/21 (62%) vs 8/77 WT (10%) — the lead
indication; ovarian 1/7. Within-NSCLC test: mean difference −0.521,
p = 3.6e-06 — survives the lineage gate. Top-lineage share 0.396 (NSCLC),
so this is a lung-led pair, not a pan-cancer one. Druggability of SMARCA2:
**not assessed**.

**A3. STAG2 (truncating) → STAG1.** S2: n_alt 40; dependent 20/40 (50.0%)
vs 45/1,138 WT (4.0%); mean diff −0.531; OR 23.74; p = 2.8e-16;
q = 6.7e-12. S1 (any-variant, n = 78): 22/78 (28.2%) vs 4.0% WT, OR 9.4,
p = 1.2e-11. Recurrence: diffuse glioma 5/7 (71%) vs 0/65 WT (0%) — the
cleanest leg; Ewing sarcoma 6/6 (100%) vs 9/21 WT (43%) — real but on a high
WT baseline, so the Ewing window is narrower. The truncating definition
matters: any-variant STAG2 (n = 78) dilutes the effect by half. Druggability
of STAG1: **not assessed**.

**A4. RPL22 (truncating) → RPL22L1.** S2: n_alt 49; dependent 30/49 (61.2%)
vs 58/1,129 WT (5.1%); mean diff −0.453; OR 29.16; p = 6.1e-24;
q = 7.6e-19. S1 (any-variant, n = 51): 30/51 (58.8%) vs 5.1% WT, OR 26.3,
p = 3.3e-23. Recurrence: colorectal 8/12 (67%) vs 5/51 WT (10%);
endometrial 6/12 (50%) vs 1/16 WT (6%). This pair sits inside the MSI block
(RPL22 frameshifts are a classic MSI consequence) but is **not** reducible to
it: excluding all 77 MSI-HIGH lines, RPL22-HIGH still predicts RPL22L1
dependency (16/23, 69.6% vs 6.2% WT, OR 34.4, p = 3.9e-14); and *within*
the 77 MSI-HIGH lines, RPL22-HIGH 14/26 dependent vs RPL22-WT 4/51
(Fisher p = 1.6e-05). RPL22 loss adds predictive value on top of MSI status.
The other 209 RPL22L1 passing pairs are proxies for RPL22 loss (127/180 S2
A-genes have ≥50% of altered lines inside RPL22-HIGH lines) and are collapsed
here. Druggability of RPL22L1: **not assessed**.

### Class B — Shared-state synthetic lethality (one entry, 931 pairs collapsed)

**B1. MSI / mismatch-repair deficiency → WRN.** Single collapsed entry for all
931 WRN passing pairs (S1 564 + S2 609 revised; 597 S2 A-genes). Defined
directly: lines with a VEP HIGH-impact variant in ≥1 of MLH1/MSH2/MSH6/PMS2
(**MSI-HIGH, n = 77**): WRN-dependent 23/77 (29.9%) vs 29/1,101 WT (2.6%);
mean Chronos −0.511 vs −0.080 (diff −0.431); OR 15.74; Fisher p = 1.7e-15.
Any-variant MMR definition (n = 150) is weaker (27/150, 18.0% vs 2.4% WT,
OR 8.8, p = 2.3e-12), as expected — missense MMR variants dilute the state.
Per-cancer: colorectal 8/13 (62%) vs 2/50 WT (4%); endometrial 10/16 (62%)
vs 1/12 WT (8%); ovarian 1/7 vs 4/51; B-lymphoblastic 0/6; HNSC 0/3; NSCLC
0/3; RCC 0/3. The effect is a colorectal/endometrial story. Why 931 pairs
and not one: 350/597 S2 WRN A-genes have ≥50% of their altered lines inside
the 77 MSI-HIGH lines (median 50%), and the rest are the same passengers —
RPL22, ACVR2A, TGFBR2, RAD50, MBD6, DDX27, KMT2D — all genes with
microsatellite repeats that mutate *because* a line is MSI. After excluding
MSI-HIGH lines, RPL22/ACVR2A/TGFBR2 still predict WRN dependency (e.g.
RPL22-HIGH ex-MSI 10/23, 43.5% vs 3.6% WT, p = 8.6e-09), because the 4-gene
MMR definition under-calls MSI (MLH1 methylation and other MMR lesions are
invisible to a mutation file). **Open question, stated as such:** whether
RPL22/ACVR2A/TGFBR2 HIGH mutations add predictive value beyond an orthogonal
MSI assay (MSI-PCR / MSIsensor) is unresolved here. Decisive test: re-test
WRN dependency against MSI status measured independently of the mutation file;
if the A-gene signals vanish, they were pure MSI markers.
**Clinical context (peer-reviewed, kept apart from DepMap evidence):** WRN is
already a clinical synthetic-lethality target in MSI cancer. RO7589831
(VVD-133214), a covalent WRN inhibitor, reported first-in-human Phase 1
results in MSI/dMMR advanced solid tumours (Yap et al., *Nat Med* 2026;
NCT06004245; n = 88 treated, 66 MSI efficacy-evaluable: ORR 10.6%, 7/66;
disease control 74.2%, 49/66; median PFS 6.7 months). HRO761 (Novartis) is in
Phase I/Ib (NCT05838768). Druggability verdict for WRN from the 28 Nov filter:
**not assessed** — the clinical-stage status above comes from the literature,
not from the filter, and the DepMap numbers here are the independent
corroboration, not the basis for the clinical claim.

### Class C — Same-pathway addiction (real, but not synthetic lethality)

These pairs pass the statistical filters and mostly survive the lineage gate,
but A and B sit in one pathway, so the dependency is pathway addiction, not a
cross-pathway vulnerability. They are ranked, not hidden, because the
distinction matters for drug design (a pathway inhibitor, not a
sensitiser/effector pair).

**C1. APC (truncating) → CTNNB1 (β-catenin).** S2: n_alt 78; 53/78 (67.9%)
vs 69/1,100 WT (6.3%); mean diff −0.765; OR 31.68; p = 1.1e-38;
q = 7.1e-33 — the strongest same-pathway signal in the atlas. Colorectal
39/49 (80%) vs 8/14 WT (57%): even WT colorectal lines are usually
CTNNB1-dependent, so the window is narrow and the pair is colorectal
Wnt addiction. APC → TCF7L2 (S2: 43/78, 55.1% vs 3.7% WT, OR 31.7,
p = 9.5e-34) is the same biology one step down the pathway; it fails the
within-colorectal test (p = 0.52), so CTNNB1 is the stronger of the two.
Druggability: CTNNB1 and TCF7L2 — TCF7L2 is **hard** in the 28 Nov filter
(no ChEMBL target; largely disordered); CTNNB1 **not assessed**.

**C2. RB1 (truncating) → E2F3.** S2: n_alt 74; 42/74 (56.8%) vs 106/1,104
WT (9.6%); mean diff −0.462; OR 12.36; p = 1.9e-21; q = 1.2e-16.
Recurrence: diffuse glioma 9/9 (100%) vs 9/63 WT (14%); lung neuroendocrine
(SCLC) 11/16 (69%) vs 4/10 WT (40%); bladder 3/6 (50%) vs 6/24 WT (25%);
NSCLC 2/5 vs 5/93 (5%). Within-SCLC mean difference −0.373, p = 0.038 —
survives the lineage gate. RB1 → SKP2 (S2: 67/74, 90.5% vs 56.2% WT,
OR 7.4, p = 2.6e-06) is the same RB/E2F axis, but SKP2 is dependent in 58%
of all lines, so the window is poor; E2F3 is the better effector.
Druggability: E2F3 is **hard** in the 28 Nov filter (no ChEMBL target; no
ligands; no pocket). SKP2 **not assessed**.

**C3. BRAF (any-variant) → DUSP4.** S1: n_alt 126; 46/126 (36.5%) vs 26/1,052
WT (2.5%); mean diff −0.389; OR 22.69; p = 1.8e-30; q = 5.2e-25. Melanoma
36/51 (71%) vs 3/15 WT (20%); colorectal 5/19 (26%) vs 1/44 WT (2%).
Within-melanoma mean difference −0.626, p = 0.0007 — survives the lineage
gate. DUSP4 is a MAPK phosphatase (ERK feedback regulator), so this is MAPK
pathway addiction in BRAF-mutant melanoma, not cross-pathway SL. The
truncating definition kills it (BRAF-HIGH n = 11: 1/11 dependent, p = 0.50),
as expected for an activating oncogene — the any-variant definition is the
right one here. BRAF → PEA15 (S1 revised: 18/126, 14.3% vs 0.1% WT,
OR 175, q = 6.3e-13; within-melanoma mean difference −0.297, p = 0.015) is
the same MAPK-feedback biology at lower penetrance. BRAF → SOX10 (S1:
51/126, 40.5% vs 5.0% WT) fails the within-melanoma test (p = 0.68) —
SOX10 is a melanoma lineage factor, not an effector. Druggability of DUSP4
and PEA15: **not assessed**.

**C4. Same-gene addiction (A = B).** KRAS → KRAS (S1: n = 190; 177/190,
93.2% vs 22.5% WT; mean diff −1.161; OR 47.0; p = 7.0e-80) and
CTNNB1 → CTNNB1 (S1: n = 58; 26/58, 44.8% vs 8.6% WT; OR 8.7;
p = 3.1e-08). These are oncogene addiction, not synthetic lethality, and are
listed only so they are not mistaken for it.

### Class D — Cross-pathway candidate (one; needs validation)

**D1. CDKN2A (truncating) → EGFR.** S2 revised: n_alt 94; 39/94 EGFR-dependent
(41.5%) vs 185/1,084 WT (17.1%); mean diff −0.219; OR 3.45; q = 3.1e-04.
Top lineage HNSC (share 0.266); within-HNSC mean difference −0.238,
Fisher p = 0.038 (nominal — not corrected for the lineage tests). This is the
only passing cross-pathway pair whose B gene is **druggable now** (EGFR:
21,342 ChEMBL activities, approved drugs including osimertinib, in the 28 Nov
filter). It is a candidate, not a finding: the within-lineage p-value is
nominal, the mechanism is not established (CDKN2A loss → cell-cycle
deregulation → EGFR dependence is a hypothesis, not evidence), and CDKN2A
loss is common in cancers where EGFR is a lineage dependency. Decisive test:
EGFR inhibitor sensitivity in isogenic CDKN2A-knockout vs parental lines in
two lineages (HNSC and glioma), plus EGFR dependency in CDKN2A-deleted
(CNA-defined) lines once copy-number data are available — the current test
uses sequence variants only, and CDKN2A is most often lost by deletion.

### Class E — Unexplained association (one; needs validation)

**E1. MSH3 (truncating) → MDM2.** S2: n_alt 41; 28/41 MDM2-dependent (68.3%)
vs 356/1,137 WT (31.3%); mean diff −0.274; OR 4.73; p = 3.5e-06;
q = 0.0042. Within-endometrial mean difference −0.544, p = 0.0004. It is not
explained by MSI status (MSI-HIGH → MDM2: 30/77, 39% vs 32% WT, OR 1.35,
p = 0.257) and not by TP53 status (MSH3-HIGH lines are 20% TP53-HIGH vs 23%
overall; in TP53-WT lines only, MSH3-HIGH 23/33 MDM2-dependent, 70%, vs
331/870 WT, 38%). MSH3 is a mismatch-repair gene (MutSβ, insertion/deletion
loops; EMAST), and no mechanism linking MSH3 loss to MDM2 dependency is
established here. Treat as hypothesis-generating: n = 41, single screen,
no mechanism. Decisive test: MDM2 inhibitor sensitivity in isogenic
MSH3-knockout vs parental lines, with TP53 status held constant.
Druggability of MDM2: **not assessed** in the 28 Nov filter.

## Rejected after triage (passing pairs that are not synthetic lethality)

Every pair below passed the revised statistical filters but fails a triage
gate. They are listed so the rejections are auditable, not silent.

| Pair | Screen / n_alt | Why rejected |
|---|---|---|
| VHL → PAX8, HNF1B, CDH2, PARD6B, PARD3, EPAS1 | S2 / 18 | **Renal lineage.** 16/18 VHL-HIGH lines are RCC (top-lineage share 0.889). Within RCC, PAX8 dependency is 13/16 (81%) vs 11/14 WT (79%) — no effect (within-lineage mean diff +0.103, p = 1.0). PAX8/HNF1B/CDH2 are RCC lineage factors; VHL loss defines RCC. |
| BRAF → SOX10 | S1 / 126 | **Melanoma lineage.** Within-melanoma p = 0.68; SOX10 dependent in 80% of WT melanoma lines. |
| BRAF → MDM2 | S1 / 126 | **Weak / lineage.** Within-melanoma mean diff −0.152, p = 0.108; MDM2 dependent in 53% of WT melanoma lines. |
| SMAD4 → KLF5 | S1 / 87 | **Fails within-lineage.** Within-colorectal mean diff −0.083, p = 0.114; per-cancer fractions inconsistent (HNSC 4/11 vs 40/61 WT — reversed). |
| KRAS → CFLAR | S1 / 190 | **Fails within-lineage** (p = 0.54); CFLAR dependent in 49% of WT lines — no window. Per-cancer: colorectal 22/36 vs 17/27 WT. |
| KRAS → CTNNB1, KRAS → DOCK5 | S1 revised / 190 | **Fails within-lineage** (p = 0.55 and 0.25). |
| PHRF1 → UMPS | S1 / 76 | **Fails within-lineage** (p = 0.55); UMPS dependent in 29% of WT lines; per-cancer inconsistent. |
| TERT → SOX10 | S1 revised / 352 | **Melanoma lineage** (TERT promoter mutations mark melanoma); within-melanoma p = 0.29. |
| FAT1 → EGFR | S2 / 62 | **Fails within-lineage** (HNSC mean diff −0.135, p = 1.0). |
| NRAS → CBFB, NRAS → IRF4 | S1 / 71 | **Fails within-lineage** (p = 0.41 and 1.0); CBFB/IRF4 are haematopoietic lineage factors. |
| APC → RAB10, APC → KLF5, APC → KRAS, APC → FERMT1 | S2 / 78 | **Colorectal lineage.** Top-lineage share 0.628; within-colorectal mean diffs −0.019, −0.030, −0.330 (p = 0.29), −0.212 — no consistent within-lineage effect. |
| RB1 → TFDP1 | S2 revised / 74 | **No within-lineage effect** (mean diff +0.004, p = 1.0); TFDP1 dependent in 37% of WT lines. |
| PTEN → WRN | S2 revised / 87 | **MSI marker.** PTEN mutations concentrate in MSI endometrial/colorectal lines; within-top-lineage p = 0.053. Collapsed into B1. |
| ZNF862 → FAM50A, MAP1B → CDX2, FNIP1 → MDM4, WDR55 → ARID1B, and ~150 further small-n pairs (n_alt 10–27) | S2 / 10–27 | **Exploratory only.** Small groups, mostly common-dependency B genes (GART, PAICS, CAD, CYC1, UMPS: 29–51% WT-dependent) or single-lineage B genes (CDX2). Listed in the full passing files; none is an atlas entry. |

## Controls

### Negative control — NF2 vs TEAD1: reproduced exactly

| Test | n_alt | TEAD1-dep, alt | TEAD1-dep, WT | Mean Chronos alt vs WT | OR | Fisher p |
|---|---|---|---|---|---|---|
| **Mesothelioma (21 lines), NF2 LoF** | 3 | 2/3 (66.7%) | 8/18 (44.4%) | — | — | **0.5865** |
| Pan-cancer, NF2 any-variant | 44 | 14/44 (31.8%) | 183/1,134 (16.1%) | −0.377 vs −0.231 | 2.43 | 0.0117 |
| Pan-cancer, NF2 truncating (HIGH) | 33 | 12/33 (36.4%) | 185/1,145 (16.2%) | −0.406 vs −0.231 | 2.97 | 0.0068 |
| Pan-cancer, NF2 LikelyLoF (14 Nov def.) | 33 | 12/33 (36.4%) | 185/1,145 (16.2%) | −0.406 vs −0.231 | 2.97 | 0.0068 |

The mesothelioma 2×2 is [[2, 1], [8, 10]] — the programme's p = 0.586
reproduced to four decimal places from the raw files, with the exact 21-line
set and the three LoF lines (ACH-000086 p.Q389Ter, ACH-000153 p.R341Ter,
ACH-000319 p.P486HfsTer26; TEAD1-dependent: the first two only). The
pan-cancer enrichment is nominal only: it does not survive genome-wide
correction (BH FDR 0.78 any-variant / 0.95 LoF-only in the 14 Nov screen) and
it fails the atlas pass filters (mean difference −0.146 / −0.175, above the
−0.20 cut). NF2 vs the other TEAD-axis genes, pan-cancer (LoF): TEAD2 0/33
dependent (p = 1.0), TEAD3 3/33 (9.1%) vs 6.6% WT (p = 0.48), TEAD4 2/33
(6.1%) vs 1.9% WT (p = 0.14), YAP1 10/33 (30.3%) vs 21.9% WT (p = 0.29),
WWTR1/TAZ 14/33 (42.4%) vs 24.4% WT (p = 0.024, nominal only). **Standing:**
NF2 mutation does not predict TEAD1 dependency — in mesothelioma or
pan-cancer — consistent with Merlin-low by IHC, not NF2 mutation, being the
selector. Limitation, kept in: sequence variants only; NF2 lost by deletion
is invisible here and would, if anything, bias *toward* finding an
association.

### Positive controls — what the knockout screen can and cannot see

| Control pair | Result | Verdict |
|---|---|---|
| BRCA1 → PARP1 | Any-variant n = 69: 3/69 dep (4.3%) vs 2.4% WT, p = 0.41, mean diff −0.024. HIGH n = 21: 2/21 (9.5%) vs 2.4% WT, p = 0.098, mean diff −0.075 | **Does not reproduce.** Fails all pass filters |
| BRCA2 → PARP1 | Any-variant n = 107: 4/107 (3.7%) vs 2.4% WT, p = 0.34. HIGH n = 42: 4/42 (9.5%) vs 2.3% WT, p = 0.0195 nominal, mean diff −0.061 | **Does not reproduce.** Nominal p only; dep_alt = 4 < 5 |
| BRCA1/2 → PARP2 | 0 dependent lines among BRCA-mutant lines in either definition | **Null.** PARP2 dependency is ~0.3% genome-wide |
| BRCA1 → POLQ | Any-variant 8/69 (11.6%) vs 8.7% WT, p = 0.38; HIGH 3/21 (14.3%) vs 8.7% WT, p = 0.42 | Null |
| ATM → ATR | ATR dependent in 99.2% of **all** lines (120/120 ATM-mutant, 99.1% WT) | **Untestable.** Pan-essential effector; Fisher is meaningless |
| TP53 → WEE1 / CHEK1 | WEE1 and CHEK1 dependent in 100% of lines (796/796 TP53-mutant and 382/382 WT) | **Untestable.** Pan-essential effectors |
| ATM → CHEK1 | CHEK1 dependent in 100% of lines | **Untestable** |
| MTAP → PRMT5 / MAT2A | — | **Incomplete.** Needs copy-number (MTAP is lost by deletion); no CNA file (see above). PRMT5 is 94.1% dependent and MAT2A 98.7% genome-wide, so even with CNA the KO window would be narrow |
| CDKN2A → CDK4 | Any-variant n = 174: 128/174 (73.6%) vs 65.5% WT, p = 0.045 nominal, mean diff −0.046. HIGH n = 94: 70/94 (74.5%) vs 66.1% WT, p = 0.11, mean diff +0.008 | **No signal.** CDK4 is 66.7% dependent genome-wide |
| CDKN2A → CDK6 | Any-variant 89/174 (51.1%) vs 50.4% WT, p = 0.87. HIGH 57/94 (60.6%) vs 49.6% WT, p = 0.042 nominal, mean diff −0.135 | **No signal.** CDK6 is druggable now, but CDKN2A loss does not predict CDK6 dependency |

**Lesson of the controls:** the textbook PARP/BRCA interaction is invisible to
a knockout screen, and three canonical effectors (ATR, WEE1, CHEK1) are
untestable because they are pan-essential in CRISPR-KO data. The atlas's
positive results are therefore concentrated where knockout data *can* see an
interaction — paralog pairs and the MSI/WRN state — and the absence of a pair
from this atlas is **not** evidence that the drug-level interaction does not
exist. Any follow-up that needs a trapping or inhibition readout (PARP, ATR,
WEE1, CDK4/6) belongs in PRISM drug-sensitivity data, not in this atlas.

## What could not be verified (incomplete, not guessed)

- **Copy number (all of it).** No CNA file on disk; Figshare and depmap.org
  downloads blocked by WAF / Cloudflare verification on 29 Nov 2026 (see Data
  section). Deletion-defined sensitisers (MTAP, NF2, CDKN2A, PTEN, BRCA1/2
  homozygous deletion) and amplification-defined sensitisers were not tested.
  A live-browser download of 24Q4 `OmicsCNGene.csv` (Figshare file 51065324)
  or `OmicsAbsoluteCNGene.csv` (file 51065303) would unblock this.
- **DNA2 as a B gene.** DNA2 has no column in `CRISPRGeneEffect.csv`
  (17,916 genes); the B set is effectively 281, not 282.
- **Cancer Gene Census / OncoKB A-restriction.** The COSMIC CGC download
  redirects to login and the OncoKB API v1 now returns 401 without
  authentication, so no external cancer-gene list was used. The A sets are
  instead the data-driven "recurrently altered in the 1,178 lines" definition
  the task allows (≥50 lines any-variant; ≥10 lines truncating).
- **WRN inhibitor clinical detail beyond the cited Phase 1 report.**
  RO7589831 results are from the peer-reviewed report (Yap et al., *Nat Med*
  2026, DOI 10.1038/s41591-026-04657-3, NCT06004245) found by web search on
  29 Nov 2026; recruitment status of the other WRN programmes was not
  re-verified against ClinicalTrials.gov for this report and is not stated.
- **No drug-sensitivity (PRISM) data** were used. All "druggable" statements
  are the 28 Nov filter's verdicts or the cited clinical literature, not
  measurements from this screen.

## Caveats (kept in the deliverable)

- **Cross-release mutation data.** The mutation file is 26Q3-era joined to
  24Q4 dependency data. Label all mutation-based results directional.
- **Mutation counts include all variants unless stated.** Screen S1 uses
  any-variant (missense, nonsense, frameshift, splice, in-frame indel) with no
  filter to proven drivers. Screen S2 uses VEP HIGH impact only. Neither
  screen filters to hotspot/driver mutations.
- **A knockout dependency is not a drug response.** Paralog compensation,
  incomplete knockdown, and removal-vs-inhibition apply throughout; the
  BRCA/PARP control is the direct demonstration.
- **Partial penetrance is the rule, not the exception.** Even the strongest
  paralog pair (RPL22 → RPL22L1, 61%) leaves ~40% of altered lines
  non-dependent; ARID1A → ARID1B is 20%. A sensitiser that predicts dependency
  in 1 in 5 altered lines needs a second biomarker, not a bigger cohort.
- **Lineage is the dominant confounder.** 53/1,241 original passing pair-rows
  had ≥50% of altered lines in one cancer; the VHL/RCC block shows a
  genome-wide-significant pair can be pure lineage. Every atlas entry passed
  a within-lineage test; every rejected pair is listed with its reason.
- **Small groups are exploratory.** Entries resting on n_alt < 20 (none in
  the ranked atlas; the ~150 small-n pairs in the passing files) are
  hypothesis-generating only.
- **The 137 non-cancerous lines** are included in all denominators, per the
  twenty-cancer programme's convention.
- **Multiple testing.** BH FDR is over all pairs in each screen (579,422 and
  622,696), with untested pairs at p = 1 — conservative. Within-lineage
  p-values in triage are nominal (not corrected across the lineage tests).
- **No pair in this atlas is a clinical recommendation.** The two candidates
  (CDKN2A → EGFR, MSH3 → MDM2) name their decisive test in the entry; the
  paralog pairs and MSI → WRN need isogenic and in-vivo validation before any
  translational claim.

## Files and reproducibility

All files in `~/workspace/research_notes/synthetic-lethality-atlas-20261129/`:

| File | Contents |
|---|---|
| `synthetic-lethality-atlas-20261129.md` | This report |
| `one-table-summary.md` | One-table glanceable summary of the ranked pairs |
| `step1_load_verify.py` | Load + verify denominators; build mutation matrices |
| `step2_screen.py` | The two screens (S1, S2) |
| `step3_triage_controls.py` | Lineage profiles, MSI tests, pre-specified controls, NF2 control |
| `step4_msi_and_recurrence.py` | MSI/RPL22L1 de-confounding, per-cancer recurrence |
| `step5_verify.py` | Independent re-computation from raw CSVs (13/13 headline pairs OK) |
| `screen_S1_anyvariant_prefiltered.csv` / `screen_S2_truncating_prefiltered.csv` | All Fisher-tested pairs with p/q values (3,366 / 24,415 rows) |
| `screen_S1_anyvariant_passing_revised.csv` / `screen_S2_truncating_passing_revised.csv` | Passing pairs under the revised filter (660 / 934 rows) |
| `screen_S1_passing.csv` / `screen_S2_passing.csv` | Passing pairs under the original strict filter (371 / 870 rows) |
| `screen_S1_anyvariant_full.npz` / `screen_S2_truncating_full.npz` | Full pair matrices (OR, mean diff, p, q) |
| `passing_pairs_lineage_profile.csv` | Lineage profile for every original passing pair |
| `finalist_per_cancer_recurrence.csv` | Per-cancer recurrence for the finalists |
| `control_pairs.csv` | Pre-specified control pairs (both A definitions) |
| `wrn_a_genes_msi_overlap.csv` / `rpl22l1_a_genes_overlap.csv` | MSI/RPL22 overlap for the WRN and RPL22L1 A-genes |
| `mutation_anyvariant_counts.csv` / `mutation_lof_counts.csv` / `mutation_high_counts.csv` | Per-gene altered-line counts |
| `mutation_matrices.npz` / `mutation_high_matrix.npz` / `chronos.npy` / `chronos_genes.json` / `model_ids.json` / `model_1178.csv` | Analysis inputs (derived from the source files; sources in the Data table) |
| `meso_nf2_control.json` | Mesothelioma 21-line set and NF2-LoF lines |

Nothing in the DepMap manuscript, the TEAD ranked-indications file, the RTG
proposal draft, the two paper drafts, or any earlier programme's files was
edited.

---

## Addendum — deletion / amplification tests (29 Nov 2026)

The copy-number file identified as unavailable in this note is now on disk
(DepMap 24Q4 `OmicsCNGene.csv`, Figshare file 51065324), and the deletion /
amplification tests listed as incomplete above have been run. Full evidence in
`deletion-tests-20261129.md`; scripts and per-test CSVs alongside it. The
atlas's ranked entries and conclusions are unchanged; what changes is the
status of the six incomplete tests:

- **Scale (verified, not assumed).** OmicsCNGene values are **linear** relative
  copy number (diploid ~1.0), not log2: 60-column sample median 1.0036, zero
  negatives, CDKN2A hom-deleted lines near 0. Thresholds: deep deletion
  CN ≤ 0.5 (≡ log2 ≤ −1), amplification CN ≥ 2.0 (≡ log2 ≥ +1), strict
  homozygous-depth cut CN ≤ 0.25. Overlap with the atlas lines: **1,174/1,178**
  (missing ACH-000296, ACH-001039, ACH-001389, ACH-001835). Independent
  re-computation from the raw CSVs: **60/60 checks passed, zero mismatches**.
- **MTAP → PRMT5/MAT2A: tested, no window.** PRMT5 nominal only (283/293,
  96.6% vs 93.3% WT, OR 2.03, p = 0.044, q = 0.088, mean diff −0.186 — fails
  FDR and the mean cut); MAT2A null (OR 0.66, p = 0.55). 292/293 MTAP-deleted
  lines are also CDKN2A-deleted, so no MTAP-specific KO effect can be
  separated — the nominal signal is a 9p21-block effect. The drug-level
  interaction is untouched by this result (KO ≠ drug, as for PARP/BRCA).
- **NF2 → TEAD1: tested, still null.** Deletion-defined NF2 (n = 17) is
  nominal-only pan-cancer (TEAD1 7/17, 41.2% vs 16.4% WT, OR 3.56, p = 0.015,
  q = 0.087) and null in mesothelioma (4/6 vs 6/15, p = 0.36). NF2 loss by
  either mechanism (deletion OR truncating, n = 50; the two sets are disjoint)
  strengthens the pan-cancer signal (TEAD1 q = 0.0017) but still fails the
  pass filter (mean diff −0.178) and stays null in mesothelioma (p = 0.20).
  The negative control stands, and the "bias toward finding an association"
  caveat has now been tested and does not produce one.
- **CDKN2A → EGFR (candidate D1): decisive test fails — D1 downgraded.**
  Deletion-defined CDKN2A does not predict EGFR dependency pan-cancer
  (79/429, 18.4% vs 19.3% WT, OR 0.94, p = 0.76) and the within-HNSC effect
  reverses (12/22, 54.5% vs 37/50, 74.0%, OR 0.42, p = 0.17). The two
  definitions pick almost disjoint line sets (429 deleted vs 94 truncating,
  11 shared; 0 shared within HNSC), and the atlas's sequence-defined
  within-HNSC result reproduces exactly (p = 0.0383). D1's signal is confined
  to the truncating subset and does not generalise to CDKN2A loss as a class.
  CDK6 enrichment under CDKN2A loss is real (OR 2.22, p = 1.1e-10) but fails
  the pre-registered mean-difference cut (−0.164; any-loss −0.197) in every
  definition tried — reported as a near-miss, not re-cut to pass. CDK4 null.
- **PTEN → B set: null at the primary definition; one exploratory lead.**
  PTEN-del ≤ 0.5 (n = 30) vs all 281 B genes: 0 passing; best EGLN1
  (11/30, 36.7% vs 11.2% WT, OR 4.60, p = 3.3e-04, q = 0.091). At the strict
  cut (PTEN-del ≤ 0.25, n = 17), full 281-gene screen: **PTEN-del → EGLN1
  passes** (9/17, 52.9% vs 11.2% WT, OR 8.89, mean diff −0.281, q = 0.011) —
  n_alt < 20, single screen, hypothesis-generating only, not an atlas entry.
  (An intermediate 4-gene re-test that also "passed" FERMT2 was selective
  re-testing and is withdrawn: under full-281 BH, FERMT2 q = 0.64.)
- **BRCA1/2 → PARP1/PARP2: tested, does not reproduce.** PARP1 dependency is
  0 in all BRCA-deleted lines (7 BRCA1-del, 20 BRCA2-del, 27 combined); PARP2
  has a single dependent line (1/20 BRCA2-del, p = 0.050, q = 0.20). Same
  trapping-gap conclusion as the sequence-defined control. Caveat: no line
  reaches CN ≤ 0.25 for BRCA1 or BRCA2, so true homozygous-depth BRCA
  deletion could not be tested at all.
- **Amplification: ERBB2-amp yields 6 passing pairs; MYC-amp yields nothing.**
  ERBB2-amp (n = 39) → ERBB2 (same-gene addiction), ERBB3 (same-pathway,
  HER2–HER3), STXBP3, STX4, GRHL2, KLF5 (all q < 0.05, all mean diffs
  ≤ −0.20). Only ERBB2, ERBB3 and STXBP3 survive the within-breast test;
  STX4/GRHL2/KLF5 are lineage-suspect; none is a co-amplification artefact
  (STXBP3/STX4/KLF5 amplified in 0/39 ERBB2-amp lines). STXBP3 is the one
  breast-robust unexplained pair (13/14 vs 12/34 within breast) and is
  hypothesis-generating, not an atlas entry. MYC-amp (n = 175) → 0 of 281
  prefiltered, 0 passing; MYC self-dependency is same-gene addiction on a
  94.8%-dependent gene (174/175 vs 94.0% WT).

**Status update.** The "Copy number (all of it)" item under "What could not be
verified" is now **closed**: deletion-defined sensitisers (MTAP, NF2, CDKN2A,
PTEN, BRCA1/2) and amplification-defined sensitisers (ERBB2, MYC) have all been
tested at the stated thresholds, and the "incomplete" labels on the MTAP, NF2,
CDKN2A, PTEN and BRCA controls in this note are superseded by the results
above. No other content in this note is changed by this addendum.
