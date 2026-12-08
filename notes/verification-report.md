# Independent verification — synthetic lethality atlas manuscript (29 Nov 2026)

**Ordered by:** parent orchestrator, in the style of the 29 Nov 2026 paper-verification programme.
**Verifier:** subagent, independent pass. **Method:** every headline number recomputed with code (Python + scipy) from the source CSVs or from the raw Chronos/mutation matrices, never copied from the draft. Fisher's exact two-sided throughout. `step5_verify.py` and `step7_verify_deletion.py` re-run from the atlas folder; `figures/make_figures.py` re-run.
**Draft verified:** `~/workspace/research_notes/synthetic-lethality-paper-20261129/manuscript.md` (+ `tables/`, `figures/`).
**Source truth (read-only, not edited):** `~/workspace/research_notes/synthetic-lethality-atlas-20261129/` (atlas note, deletion-tests note, all screen/deletion CSVs, `step5_verify.py`, `step7_verify_deletion.py`, `chronos.npy`, mutation matrices, `model_1178.csv`, `screen_sets.json`); `~/workspace/research_notes/druggability-filter-20261128/one-table-verdicts.md`; the DepMap manuscript (`~/workspace/research_notes/multi-cancer-selective-targets-20261120/manuscript/`); the surface-targets and top-50 paper drafts (cross-paper only). Reference details for refs 1, 2, 8–14, 25 were checked against the primary sources by web search.

## Verdict

- **Checks: 98 performed — 87 pass, 10 fail rows, 1 item flagged unverified.** The 10 fail rows cover 8 distinct substantive errors (F7 appears in three rows: 2.17, 5.6, 6.7). All were fixed in the draft/tables, plus two clarification/documentation fixes (F8, F10) on otherwise-passing checks — 10 fixes in total (F1–F10, §B). One further item (refs 6, 7, 16, 17, 23, 24, 26 volume/pages, check 10.4) could not be individually re-verified from the sources in hand and remains explicitly flagged in the draft — see §C.
- **Two failures are substantive, not typographical:** the C2 within-SCLC test quoted the any-variant numbers for a truncating-defined pair (F6), and the Discussion's "largest odds ratio" claim was false (F2). Both are fixed; the C2 fix changes the pair's lineage-gate standing and needs the author's confirmation (new [TO CHECK] item 7).
- **Journal recommendation confirmed: *Nature Communications*, Research Article (Resource)** — see §D. Main text is now 6,073 words (up from 5,966 because the fixes added words); the trim path in the header still applies.

---

## A. Checks performed

### Check 1 — Headline / screen numbers (vs atlas CSVs, `screen_sets.json`, Chronos matrix)

| # | Check | Result |
|---|---|---|
| 1.1 | 1,202,118 pairs = 579,422 (S1) + 622,696 (S2); 2,062 × 281 = 579,422; 2,216 × 281 = 622,696 | PASS |
| 1.2 | Screen sets: S1_A 2,062; S2_A 2,216; B269 269; B set 281; EXTRA 15; DNA2 absent from Chronos genes; STAG1 and USP1 both in B269 | PASS |
| 1.3 | Directionally prefiltered (Fisher-tested): S1 3,366; S2 24,415; total 27,781 | PASS |
| 1.4 | Strict pass 371 (S1) + 870 (S2) = 1,241 rows; revised 660 + 934 rows, 1,326 distinct pairs (268 shared) | PASS |
| 1.5 | Composition: B = WRN 931 (S1 564 + S2 609 rows), B = RPL22L1 210, rest 185; 70% / 16% / 14% | PASS |
| 1.6 | Lineage: 53 of 1,241 strict pair-rows with top_share ≥ 0.50 | PASS |
| 1.7 | WRN overlap: 350 of 597 S2 WRN A-genes with ≥50% of altered lines inside the 77 MSI-HIGH lines; median 50% | PASS |
| 1.8 | RPL22L1 overlap: 127 of 180 S2 A-genes with ≥50% of altered lines inside RPL22-HIGH lines | PASS |
| 1.9 | B1 direct computation: MSI-HIGH 23/77 (29.9%) vs 29/1,101 WT (2.6%), OR 15.74, p = 1.66e-15 (draft: 1.7e-15); mean −0.511 vs −0.080, diff −0.431 | PASS |
| 1.10 | B1 any-variant MMR definition: 27/150 (18.0%) vs 2.4% WT, OR 8.8, p = 2.3e-12 (atlas-note sourced) | PASS |
| 1.11 | B1 per-cancer: colorectal 8/13, endometrial 10/16, ovarian 1/7, B-lymphoblastic/HNSC/NSCLC/RCC 0 (atlas-note sourced) | PASS |
| 1.12 | RPL22 ex-MSI 16/23 (69.6%) vs 6.2% WT, OR 34.4, p = 3.9e-14; within-MSI 14/26 vs 4/51, p = 1.6e-05 (atlas-note sourced) | PASS |
| 1.13 | RPL22/ACVR2A/TGFBR2 ex-MSI WRN prediction, e.g. RPL22-HIGH ex-MSI 10/23 (43.5%) vs 3.6% WT, p = 8.6e-09 (atlas-note sourced) | PASS |
| 1.14 | Mutation file: 20,003 genes with ≥1 variant, 17,729 with ≥1 LikelyLoF (count files: 20,003 / 17,729 data rows); 1,392,076 rows and 1,178/1,178 coverage as stated in the atlas note (not re-counted from the 642 MB file in this pass) | PASS (provenance) |
| 1.15 | TP53 HIGH 275 lines vs LikelyLoF 779; CDKN2A HIGH 94; NF2 any 44 / HIGH 33 (count files). The *row* counts in the Methods correction note (TP53 2,547/2,667 LikelyLoF vs 833 HIGH; CDKN2A 444/509 vs 281 HIGH) are atlas-note sourced, not re-derived here | PASS (provenance) |
| 1.16 | TEAD1-dependent lines 197/1,178 (16.7%) — recomputed from `chronos.npy` | PASS |
| 1.17 | Genome-wide dependency (recomputed from `chronos.npy`, n = 1,178): ATR 99.2%, WEE1 100%, CHEK1 100%, MAT2A 98.7%, PRMT5 94.1%, CDK4 66.7%, SKP2 58.4%, CDK6 50.5% | PASS |
| 1.18 | B set provenance: 385 slots, 269 distinct genes, 200 singletons (atlas note + `screen_sets.json` B269 = 269) | PASS |
| 1.19 | Discussion arithmetic: 931 + 210 = 1,141 of 1,326 (86%); penetrance order RPL22 61% / STAG2 50% / SMARCA4 36% / ARID1A 20% | PASS |

### Check 2 — Table 1 (14 entries) and per-entry text

| # | Check | Result |
|---|---|---|
| 2.1 | A1 ARID1A → ARID1B: n 127, 26/127 vs 7/1,051, −0.224, OR 38.39, p 1.4e-20, q 6.6e-16; S1 OR 25.8 | PASS |
| 2.2 | **A2 SMARCA4 → SMARCA2: text said WT dependent 24/1,125; CSV dep_wt = 25/1,125 (2.2% unchanged).** → Fixed, see F1 | **FAIL → FIXED** |
| 2.3 | A3 STAG2 → STAG1: 20/40 vs 46/1,138, −0.531, OR 23.74, p 2.8e-16, q 6.7e-12; S1 OR 9.4 | PASS |
| 2.4 | A4 RPL22 → RPL22L1: 30/49 vs 58/1,129, −0.453, OR 29.16, p 6.1e-24, q 7.6e-19; S1 OR 26.3; other 209 RPL22L1 pairs = 210 − 1 | PASS |
| 2.5 | B1 MSI → WRN: see 1.9 | PASS |
| 2.6 | C1 APC → CTNNB1: 53/78 vs 69/1,100, −0.765, OR 31.68, p 1.1e-38, q 7.1e-33 | PASS |
| 2.7 | C1b APC → TCF7L2: 43/78 vs 41/1,100, −0.478, OR 31.73, p 9.5e-34, q 3.0e-28 | PASS |
| 2.8 | C2 RB1 → E2F3: 42/74 vs 106/1,104, −0.462, OR 12.36, p 1.9e-21, q 1.2e-16 | PASS |
| 2.9 | C2b RB1 → SKP2: 67/74 vs 621/1,104, −0.547, OR 7.44, p 5.3e-10, q 2.6e-06 | PASS |
| 2.10 | C3 BRAF → DUSP4: 46/126 vs 26/1,052, −0.389, OR 22.69, p 1.8e-30, q 5.2e-25; BRAF-HIGH n = 11, 1/11, p = 0.50 | PASS |
| 2.11 | C3b BRAF → PEA15: 18/126 vs 1/1,052, −0.207, OR 175.17, p 1.9e-17, q 6.3e-13 | PASS |
| 2.12 | C4 KRAS → KRAS 177/190 vs 222/988, −1.161, OR 46.98, p 7.0e-80, q 4.1e-74; CTNNB1 → CTNNB1 26/58 vs 96/1,120, −0.439, OR 8.67, p 2.7e-12, q 3.1e-08 | PASS (text); Table 1 TSV omitted the CTNNB1 row — see 6.5 |
| 2.13 | D1 CDKN2A → EGFR: 39/94 vs 185/1,084, −0.219, OR 3.45, p 1.4e-07, q 3.1e-04; top lineage HNSC share 0.266; within-HNSC −0.238, p = 0.0383 (reproduced by `step7_verify_deletion.py`) | PASS |
| 2.14 | E1 MSH3 → MDM2: 28/41 vs 356/1,137, −0.274, OR 4.73, p 3.5e-06, q 0.0042; within-endometrial −0.544, p = 0.0004 (recomputed from raw matrices); MSI → MDM2 p = 0.257; MSH3-HIGH 20% TP53-HIGH vs 23% overall (recomputed 19.5% vs 23.3%); TP53-WT-only 23/33 (70%) vs 331/870 (38%) | PASS |
| 2.15 | **The two p-value corrections are used correctly everywhere:** RB1 → SKP2 p = 5.3e-10 (q = 2.6e-06) and CTNNB1 → CTNNB1 p = 2.7e-12 (q = 3.1e-08) in Results, Table 1 and Table 1 TSV (C2b, C4). No surviving use of the atlas-note's q-as-p values found | PASS |
| 2.16 | **C2 within-SCLC: draft said mean diff −0.373, p = 0.038, "survives the lineage gate". Recomputed from the raw matrices (truncating definition): 11/16 vs 4/10, mean diff −0.236, Fisher p = 0.228. The quoted −0.373/p = 0.038 is the *any-variant* RB1 test (13/18 vs 2/8); both rows exist in `passing_pairs_lineage_profile.csv` (S1: −0.373/p = 0.0384; S2: −0.236/p = 0.2280). C2 does not pass the SCLC gate on its stated definition.** → Fixed, see F6 | **FAIL → FIXED** |
| 2.17 | **APC → FERMT1 within-colorectal: draft said mean diff −0.212. Recomputed from the raw matrices (APC HIGH): −0.181, p = 0.49 (any-variant: −0.185). −0.212 is the pair's *pan-cancer* mean difference (S2 row), copied into the within-lineage list.** → Fixed, see F7 | **FAIL → FIXED** |
| 2.18 | All other within-lineage numbers recomputed from raw matrices / lineage profile: SMARCA4 within-NSCLC −0.521/p = 3.6e-06; BRAF → DUSP4 within-melanoma −0.626/p = 0.0007; BRAF → PEA15 within-melanoma −0.297/p = 0.015; APC → TCF7L2 within-colorectal p = 0.52; BRAF → SOX10 within-melanoma p = 0.68; SMAD4 within-colorectal −0.083/p = 0.114; APC within-colorectal RAB10 −0.019 / KLF5 −0.030 / KRAS −0.330 (p = 0.29); KRAS → CTNNB1 p = 0.55 / DOCK5 p = 0.25; TERT → SOX10 p = 0.29; RB1 → TFDP1 +0.004/p = 1.0; PTEN → WRN p = 0.053; VHL within-RCC +0.103/p = 1.0; BRAF → MDM2 within-melanoma −0.152/p = 0.108; FAT1 within-HNSC −0.135/p = 1.0; PHRF1 p = 0.55; NRAS → CBFB p = 0.41 / IRF4 p = 1.0 | PASS |
| 2.19 | Per-cancer recurrence (vs `finalist_per_cancer_recurrence.csv`): A1 seven cancers with signal, WT 0.0 everywhere, colorectal 0/12, NSCLC 0/6; A2 NSCLC 13/21 vs 8/77, ovarian 1/7; A3 glioma 5/7 vs 0/65, Ewing 6/6 vs 9/21; A4 colorectal 8/12 vs 5/51, endometrial 6/12 vs 1/16; C1 colorectal 39/49 vs 8/14; C1b 34/49; C2 glioma 9/9 vs 9/63, SCLC 11/16 vs 4/10, bladder 3/6 vs 6/24, NSCLC 2/5 vs 5/93; C3 melanoma 36/51 vs 3/15, colorectal 5/19 vs 1/44 | PASS |
| 2.20 | **Discussion: "APC → CTNNB1 has the largest odds ratio in the atlas (31.7)" is false.** BRAF → PEA15 OR 175.17, KRAS → KRAS OR 46.98 and ARID1A → ARID1B OR 38.39 all exceed it; even APC → TCF7L2's OR 31.73 marginally exceeds CTNNB1's 31.68. → Fixed, see F2 | **FAIL → FIXED** |

### Check 3 — Deletion and amplification tests T1–T6 (vs deletion CSVs + `deletion-tests-20261129.md`; `step7_verify_deletion.py` re-run: ALL CHECKS PASSED)

| # | Check | Result |
|---|---|---|
| 3.1 | T1 MTAP-del → PRMT5: 283/293 (96.6%) vs 822/881 (93.3%), OR 2.03, p = 0.044, q = 0.088, mean −0.186; MAT2A 288/293 vs 871/881, OR 0.66, p = 0.55; strict ≤0.25 (n = 200) PRMT5 OR 1.60, p = 0.25; within-CDKN2A-del stratum OR 1.52, p = 0.43 | PASS |
| 3.2 | T2 NF2-del → TEAD1 pan-cancer: 7/17 (41.2%) vs 190/1,157 (16.4%), OR 3.56, p = 0.015, q = 0.087, mean −0.173; mesothelioma 4/6 vs 6/15, p = 0.36, mean −0.174 | PASS |
| 3.3 | T3 CDKN2A-del → EGFR pan-cancer 79/429 (18.4%) vs 144/745 (19.3%), OR 0.94, p = 0.76, mean +0.030; within-HNSC 12/22 (54.5%) vs 37/50 (74.0%), OR 0.42, p = 0.17, mean +0.198; overlap of the two CDKN2A definitions 11 lines, 0 in HNSC; CDK6 270/429 (62.9%) vs 323/745 (43.4%), OR 2.22, p = 1.1e-10, mean −0.164; strict CDK6 −0.177; any-loss CDK6 −0.197 (three thousandths short); CDK4 pan-cancer mean +0.016; CDK6 within-HNSC reversed (68.2% vs 80.0%) | PASS |
| 3.4 | T4 PTEN-del (n = 30) → B set: 0 passing, 8 prefiltered, 3 nominal; best EGLN1 11/30 (36.7%) vs 128/1,144 (11.2%), OR 4.60, q = 0.091, mean −0.201. Strict cut (n = 17) full 281-gene screen: 17 prefiltered, 11 nominal, 1 passing — EGLN1 9/17 (52.9%) vs 130/1,157 (11.2%), OR 8.89, mean −0.281, q = 0.011. FERMT2 in the full strict screen q = 0.64 (the 4-gene re-test q = 0.021 is withdrawn) | PASS |
| 3.5 | T5 BRCA-del → PARP1: 0 dependent in all sets (7 BRCA1-del, 20 BRCA2-del, 27 combined); PARP2 1/20 BRCA2-del, p = 0.050, q = 0.20; no line reaches CN ≤ 0.25 for BRCA1/2 | PASS |
| 3.6 | T6 ERBB2-amp (n = 39): 6 passing — ERBB2 32/39, OR 31.21, q = 6.8e-19; ERBB3 19/39, OR 10.64, q = 1.8e-08; STXBP3 32/39, OR 9.80, q = 2.9e-08; STX4 30/39, OR 7.89, q = 2.2e-07; GRHL2 15/39, OR 10.46, q = 2.7e-07; KLF5 20/39, OR 3.39, q = 0.012. Within-breast (48 lines, 14 amplified): only ERBB2, ERBB3, STXBP3 survive (STXBP3 13/14, 92.9% vs 12/34, 35.3%, OR 23.83, q = 6.4e-04). Co-amplification ERBB3 1/39, STXBP3 0/39, STX4 0/39, GRHL2 5/39, KLF5 0/39. All six still pass at ≥4.0 (n = 25), KLF5 mean diff exactly −0.200 | PASS |
| 3.7 | NF2 combined loss (either mechanism): pan-cancer TEAD1 19/50 (38.0%) vs 178/1,124 (15.8%), OR 3.26, q = 0.0017, mean −0.178 (fails pass filter); mesothelioma 6/9 vs 4/12, p = 0.20. Mechanisms disjoint (0 of 17 deleted lines carries a truncating NF2 variant; 0 of 33 NF2-HIGH lines is deleted) | PASS |
| 3.8 | MTAP 9p21 structure: 292/293 MTAP-deleted lines also CDKN2A-deleted; CDKN2B co-deleted in 285/293 (deletion-note sourced) | PASS |
| 3.9 | Thresholds/denominator: linear relative CN (diploid ~1.0); deep deletion CN ≤ 0.5, amplification CN ≥ 2.0, strict CN ≤ 0.25; n = 1,174 (1,178 minus ACH-000296, ACH-001039, ACH-001389, ACH-001835); class counts per gene verified against `deletion_cn_class_counts.csv` (MTAP 293, CDKN2A 429, NF2 17, PTEN 30, BRCA1 7, BRCA2 20, ERBB2 39, MYC 175) | PASS |

### Check 4 — Table 2 controls (manuscript Table 2 vs `control_pairs.csv` + deletion CSVs)

| # | Check | Result |
|---|---|---|
| 4.1 | BRCA1 → PARP1 any 3/69 (4.3%) vs 2.4%, p = 0.41; HIGH 2/21 (9.5%), p = 0.098 | PASS |
| 4.2 | BRCA2 → PARP1 any 4/107 (3.7%), p = 0.34; HIGH 4/42 (9.5%) vs 2.3%, p = 0.0195 nominal, mean −0.061, dep_alt = 4 < 5 | PASS |
| 4.3 | BRCA1/2 → PARP2: 0 dependent in BRCA-mutant lines in either definition; PARP2 ~0.3% genome-wide (3/1,178) | PASS |
| 4.4 | BRCA1 → POLQ p = 0.38 / 0.42 | PASS |
| 4.5 | ATM → ATR 120/120 (100%) vs 99.1% WT; 99.2% genome-wide; p = 0.61 | PASS |
| 4.6 | TP53 → WEE1/CHEK1 796/796 (100%) vs 382/382 (100%); mean diffs −0.040 / −0.092 | PASS |
| 4.7 | ATM → CHEK1 120/120, mean +0.034, p = 1.0 | PASS |
| 4.8 | MTAP-del → PRMT5/MAT2A row: see 3.1; 292/293 co-deletion stated | PASS |
| 4.9 | BRCA-del → PARP1/PARP2 row: PARP1 0 in all sets; PARP2 1/20; p = 1.0 / 0.050. Mean-diff range as written covered PARP1 only — clarified, see F8 | PASS (clarified) |
| 4.10 | NF2-del → TEAD1 rows (mesothelioma + pan-cancer): see 3.2; combined-loss q = 0.0017 / p = 0.20 stated | PASS |
| 4.11 | CDKN2A-del → EGFR / CDK6 rows: see 3.3 | PASS |
| 4.12 | CDKN2A → CDK4 any 128/174 (73.6%) vs 65.5%, p = 0.045, mean −0.046; HIGH 70/94 (74.5%) vs 66.1%, p = 0.11, mean +0.008 | PASS |
| 4.13 | CDKN2A → CDK6 any 89/174 (51.1%) vs 50.4%, p = 0.87, mean −0.046; HIGH 57/94 (60.6%) vs 49.6%, p = 0.042 nominal, mean −0.135 | PASS |
| 4.14 | NF2 → TEAD1 mesothelioma 2/3 vs 8/18, p = 0.5865 (recomputed from `meso_nf2_control.json`: 2 × 2 [[2, 1], [8, 10]], p = 0.58647; the three LoF lines ACH-000086, ACH-000153, ACH-000319 as stated) | PASS |
| 4.15 | NF2 → TEAD1 pan-cancer any 14/44 (31.8%) vs 16.1%, p = 0.0117; HIGH 12/33 (36.4%) vs 16.2%, p = 0.0068; FDR 0.78 / 0.95 (atlas-note sourced, 14 Nov screen); TEAD2 0/33; WWTR1/TAZ p = 0.024 nominal | PASS |

### Check 5 — Table 3 rejected pairs and Rejected text

| # | Check | Result |
|---|---|---|
| 5.1 | VHL block: 16/18 RCC (share 0.889); within-RCC PAX8 13/16 (81%) vs 11/14 (79%), mean +0.103, p = 1.0 | PASS |
| 5.2 | BRAF → SOX10 within-melanoma p = 0.68, SOX10 80% WT melanoma; BRAF → MDM2 within-melanoma −0.152, p = 0.108, MDM2 53% WT melanoma | PASS |
| 5.3 | SMAD4 → KLF5: S1 n_alt 87; within-colorectal −0.083, p = 0.114 (recomputed); HNSC 4/11 vs 40/61 WT reversed | PASS |
| 5.4 | KRAS → CFLAR (p = 0.54), CTNNB1 (p = 0.55), DOCK5 (p = 0.25); CFLAR 49% WT | PASS |
| 5.5 | PHRF1 → UMPS (p = 0.55); TERT → SOX10 within-melanoma p = 0.29; FAT1 → EGFR within-HNSC −0.135, p = 1.0; NRAS → CBFB (p = 0.41) / IRF4 (p = 1.0) | PASS |
| 5.6 | APC → RAB10/KLF5/KRAS within-colorectal −0.019 / −0.030 / −0.330 (p = 0.29) — all pass; **FERMT1 −0.212 is wrong (see 2.17)** | **FAIL → FIXED (F7)** |
| 5.7 | RB1 → TFDP1 mean +0.004, p = 1.0; TFDP1 37% WT | PASS |
| 5.8 | PTEN → WRN within-top-lineage p = 0.053; S2 n_alt 87 | PASS |
| 5.9 | **Small-n group: ZNF862 → FAM50A is S1-only with n_alt 53 (not S2 / 10–27); MAP1B → CDX2 (S2, 13), FNIP1 → MDM4 (S2, 13) and WDR55 → ARID1B (S2, 16) are correctly small-n. The unclassified remainder is 146 pairs (92 S2-only, 47 S1-only, 7 both; 75 with n_alt 10–27), not "~150 small-n pairs (n_alt 10–27)".** → Fixed, see F4 | **FAIL → FIXED** |

### Check 6 — Supplementary tables and machine-readable tables

| # | Check | Result |
|---|---|---|
| 6.1 | Supplementary Table 1 (1,326 rows) vs the two revised passing files: key sets identical; every numeric field matches the S2 row where a pair is in both screens (S2-preferred; 268 shared pairs) — **0 differences** | PASS |
| 6.2 | Supplementary Table 2 (60 rows) vs `finalist_per_cancer_recurrence.csv`: identical — **0 differences** | PASS |
| 6.3 | Supplementary Table 3 (1,241 rows) vs `passing_pairs_lineage_profile.csv`: identical — **0 differences** | PASS |
| 6.4 | Supplementary Table 4 (1,190 rows) vs all 19 deletion CSVs: exact match once the withdrawn 4-gene re-test (`deletion_T4_pten_strict.csv`, 4 rows) is excluded. The exclusion was undocumented in the draft — now stated in Methods and Data Availability, see F10 | PASS (documented) |
| 6.5 | **Table 1 TSV (`table-1-atlas-entries.tsv`, 14 rows): the C4 row covers KRAS → KRAS only; the CTNNB1 → CTNNB1 pair of the manuscript's C4 row was missing from the machine-readable table.** → Fixed, see F5 | **FAIL → FIXED** |
| 6.6 | Table 2 TSV (43 rows) vs `control_pairs.csv`: identical — **0 differences** | PASS |
| 6.7 | Table 3 TSV (28 rows): same two errors as 5.6/5.9 (FERMT1 −0.212; ZNF862 screen/n_alt; "~150" row) → Fixed with F4/F7 | **FAIL → FIXED** |

### Check 7 — Figures (re-ran `figures/make_figures.py`: all assertions passed, all five PNG/PDF pairs regenerated with unchanged values)

| # | Check | Result |
|---|---|---|
| 7.1 | Figure 1: flow [1,202,118; 27,781; 1,241; 1,326; 14]; composition WRN 931 (70%), RPL22L1 210 (16%), other 185 (14%) | PASS |
| 7.2 | Figure 2: 14 rows; ORs [38.4, 24.6, 23.7, 29.2, 15.7, 31.7, 31.7, 12.4, 7.4, 22.7, 175.2, 47.0, 3.5, 4.7] recomputed from the passing files; B1 direct computation; C3/C3b/C4 are S1, the rest S2 | PASS |
| 7.3 | Figure 3: (a) control fractions from `control_pairs.csv`; (b) pan-essential fractions recomputed from Chronos (see 1.17); (c) mesothelioma 2/3 vs 8/18, p = 0.5865, table [[2, 1], [8, 10]] | PASS |
| 7.4 | Figure 4: 11 cancers from the recurrence file; cell values dep_alt/n_alt match the file for all four paralog pairs | PASS |
| 7.5 | Figure 5: panel (a) deletion-test fractions from the deletion CSVs; panel (b) ERBB2-amp ORs [31.2, 10.6, 9.8, 7.9, 10.5, 3.4]; filled = within-breast survivors (ERBB2, ERBB3, STXBP3) | PASS |
| 7.6 | Figure legends vs text: Fig 1–5 legends agree with the Results and Methods (including the Fig 5 threshold/denominator statement and the Fig 2 screen note) | PASS |

### Check 8 — Word counts and stale statements

| # | Check | Result |
|---|---|---|
| 8.1 | Word counts: before this pass the header (5,966 / 261 / 1,373) recomputed exactly with the draft's method (whitespace split over the full sections including headings; excluding headings: 5,875 / 259 / 1,355). **The fixes in this pass added words, so the header became stale; updated to 6,073 / 261 / 1,401** (excluding headings: 5,982 / 259 / 1,355) | **FAIL → FIXED (F9)** |
| 8.2 | Stale copy-number statements: no surviving "incomplete" / "placeholder" / "not run" statement about copy number except (a) the Journal-recommendation note that "the placeholder condition is satisfied" (historical, accurate) and (b) the two correct statements that a test restricted to true homozygous BRCA deletion could not be run. Abstract and Introduction state the deletion tests are run and D1 is downgraded | PASS |

### Check 9 — Cross-paper consistency

| # | Check | Result |
|---|---|---|
| 9.1 | Druggability verdicts (vs `druggability-filter-20261128/one-table-verdicts.md`): EGFR druggable now (21,342 ChEMBL activities, osimertinib) ✓; CDK6, FGFR1, ITGAV druggable now ✓; TCF7L2 hard (no ChEMBL target; largely disordered) ✓; E2F3 hard (no ChEMBL target; no ligands; no pocket) ✓; 4-2-19 split (4 now / 2 with work / 19 hard of 25) ✓. Passing-pair check: no passing pair has B = CDK6, FGFR1 or ITGAV; EGFR passing A genes are AJUBA (n_alt 19, in the unclassified remainder), CDKN2A (D1) and FAT1 (rejected, Table 3) — consistent with "D1 is the only passing cross-pathway pair with a druggable-now effector" as stated | PASS |
| 9.2 | NF2 → TEAD1 p = 0.5865: identical in this draft, the DepMap manuscript and the atlas note | PASS |
| 9.3 | WRN clinical figures: see 10.1 | PASS |
| 9.4 | Shared counts 269 distinct genes / 385 slots / 200 singletons: identical in this draft and the atlas note; the DepMap manuscript's "14 Non-Cancerous lines in the CRISPR matrix" is the evidence for F3 | PASS |
| 9.5 | Surface-targets paper and top-50 paper: no shared number conflicts (EGFR/ERBB2/ERBB3/ITGAV/MET selective-dependency statements in the surface-targets paper describe a different (surface-target) analysis and do not collide; the top-50 paper shares no SL number) | PASS |
| 9.6 | **"137 non-cancerous lines" (Methods Data paragraph and Limitations, 2 places). `model_1178.csv`: 14 lines have OncotreePrimaryDisease = Non-Cancerous (14 lines contain the string anywhere). The DepMap manuscript states "14 in the CRISPR matrix and 85 in the expression matrix". The 137 figure is wrong and is also in the atlas note (read-only, not edited).** → Fixed, see F3 | **FAIL → FIXED** |

### Check 10 — References

| # | Check | Result |
|---|---|---|
| 10.1 | Ref 14 (Yap et al., RO7589831): verified against the primary source (*Nat Med* 2026;32:4068–4078, doi:10.1038/s41591-026-04657-3; NCT06004245): ORR 10.6% (7/66), DCR 74.2% (49/66), median PFS 6.7 months (95% CI 4.1–8.5), n = 88 treated, 66 MSI efficacy-evaluable. All manuscript figures match. Ref completed with title + volume/pages | PASS (completed) |
| 10.2 | Refs 9, 10, 11, 13, 25 completed from the primary sources: Hoffman et al., *PNAS* 2014;111:3128–3133, doi:10.1073/pnas.1316793111; van der Lelij et al., *eLife* 2017;6:e26980, doi:10.7554/eLife.26980; Weinstein et al., *Cell Rep* 2024;43:114622, doi:10.1016/j.celrep.2024.114622 (RPL22/RPL22L1 paralog biology in MSI cancer — the dependency itself is this atlas's finding, noted in the ref); Lieb et al., *eLife* 2019;8:e43333, doi:10.7554/eLife.43333; Dick & Rubin, *Nat Rev Mol Cell Biol* 2013;14:297–306, doi:10.1038/nrm3567 | PASS (completed) |
| 10.3 | Refs 1, 2, 8, 12 completed/verified: Tsherniak et al., *Cell* 2017;170:564–576.e16, doi:10.1016/j.cell.2017.06.010; Behan et al., *Nature* 2019;568:511–516, doi:10.1038/s41586-019-1103-9; Helming et al., *Nat Med* 2014;20:251–254; Chan et al., *Nature* 2019;568:551–556, doi:10.1038/s41586-019-1102-x | PASS (completed) |
| 10.4 | **Refs 6, 7, 16, 17, 23, 24, 26: volume/pages are as given in the draft but were not individually re-verified against PubMed in this pass.** Remains flagged in [TO CHECK] item 1 — see §C | **UNRESOLVED (flagged)** |
| 10.5 | Refs 19 (Hong, *Adv Sci* 2026, e78240, doi:10.1002/advs.78240) and 20 (Zenodo doi:10.5281/zenodo.24561860, v1.0.1): carried from programme records, not re-verified against the primary sources in this pass; no conflict found | PASS (provenance) |

---

## B. Fixes made

All fixes are in `~/workspace/research_notes/synthetic-lethality-paper-20261129/` only (manuscript.md, tables/, figures/ regenerated). No other file was edited.

| # | Location | Old → New | Source |
|---|---|---|---|
| F1 | Results, A2 | "19/53 (35.8%) versus 24/1,125 WT (2.2%)" → "versus 25/1,125 WT (2.2%)" | `screen_S2_truncating_passing_revised.csv` / `control_pairs.csv`: dep_wt = 25 |
| F2 | Discussion; Results C1 | "APC → CTNNB1 has the largest odds ratio in the atlas (31.7)" → "has the strongest same-pathway signal by p-value (p = 1.1e-38; odds ratio 31.7 — not the largest odds ratio in the atlas: BRAF → PEA15 is 175 and KRAS → KRAS is 47.0)". C1 "the strongest same-pathway signal" → "…by p-value" (TCF7L2's OR, 31.73, marginally exceeds CTNNB1's 31.68) | Passing CSVs: PEA15 OR 175.17, KRAS OR 46.98, ARID1A OR 38.39, TCF7L2 OR 31.73 |
| F3 | Methods, Data; Limitations (2 places) | "the 137 non-cancerous lines" → "the 14 non-cancerous lines" | `model_1178.csv` (14 Non-Cancerous lines); DepMap manuscript ("14 in the CRISPR matrix and 85 in the expression matrix") |
| F4 | Results, Rejected text; Limitations Sixth; Table 3 intro + last row; `tables/table-3-rejected-pairs.tsv` (4 rows) | ZNF862 → FAM50A removed from the small-n group: S1, n_alt 53, reason "common-dependency B gene (FAM50A 39.7% WT-dependent)". "~150 further small-n pairs (n_alt 10–27)" → "146 further unclassified pairs (92 S2-only, 47 S1-only, 7 in both screens; 75 with n_alt 10–27)". MAP1B/FNIP1/WDR55 rows now carry exact n_alt (13, 13, 16) | Passing CSVs; remainder recomputed (185 rest − 13 atlas − 26 named Table 3 = 146) |
| F5 | `tables/table-1-atlas-entries.tsv` | Added C4b row: CTNNB1 → CTNNB1, S1, n_alt 58, dep 26/58, dep_wt 96/1,120, mean −0.439, OR 8.67, p 2.7447124081222776e-12, q 3.058359140267358e-08, Same-gene addiction (15 rows now) | `screen_S1_anyvariant_passing_revised.csv` |
| F6 | Results, C2; Limitations Fifth; new [TO CHECK] item 7 | "Within-SCLC mean difference −0.373, p = 0.038 — survives the lineage gate" → "Within-SCLC mean difference −0.236, p = 0.228 (truncating definition) — the SCLC leg does not survive the lineage gate; the pair is kept as a same-pathway entry on the pan-cancer signal and the clean glioma leg (9/9 versus 14% WT)", with an explicit correction note. Limitations now cites only the CDKN2A → EGFR p = 0.038 as a nominal gate | Raw matrices (`chronos.npy` + `mutation_high_matrix.npz`): 11/16 vs 4/10, −0.236, p = 0.228; `passing_pairs_lineage_profile.csv` S2 row agrees; the −0.373/p = 0.038 is the S1 any-variant row (13/18 vs 2/8) |
| F7 | Table 3, APC row; `tables/table-3-rejected-pairs.tsv` (APC → FERMT1 row) | Within-colorectal mean diffs "…, −0.330 (p = 0.29), −0.212" → "…, −0.330 (p = 0.29), −0.181 (p = 0.49)" | Raw matrices: APC HIGH within colorectal → FERMT1 −0.181, p = 0.4862 (any-variant −0.185); −0.212 is the pair's pan-cancer mean difference |
| F8 | Table 2, BRCA1/2-del row (minor clarification) | Mean-diff range "+0.005 to +0.027" → "+0.005 to +0.027 (PARP1); −0.017 to −0.031 (PARP2)" | `deletion_T5_brca.csv` / `deletion_T5_brca_combined.csv` |
| F9 | Header (draft note) | Word counts 5,966 / 261 / 1,373 → **6,073 / 261 / 1,401** (main text / abstract / Methods; counting method now stated in the header, with the excluding-headings counts 5,982 / 259 / 1,355) | Recount after the fixes in this pass |
| F10 | Methods, Deletion tests; Data availability | Added: Supplementary Table 4 lists all 1,190 deletion/amplification test rows; the withdrawn 4-gene FERMT2 re-test is excluded (its full 281-gene screen is included instead) | `deletion_T4_pten_strict.csv` (4 rows) vs Supplementary Table 4 (1,190 rows) |
| R1 | References 1, 2, 8, 9, 10, 11, 12, 13, 14, 25; [TO CHECK] items 1 and 6 | Completed/verified against the primary sources (see 10.1–10.3); [TO CHECK] item 1 now lists only refs 6, 7, 16, 17, 23, 24, 26 as not individually re-verified; item 6 now records the WRN figures as verified against Yap et al. | Web search against PubMed/Nature/PNAS/eLife/Cell Reports records |

**Not edited (deliberately):** the DepMap manuscript, the TEAD ranked-indications file, the RTG proposal draft, the two paper drafts, and all atlas/source files. Note the errors fixed here also exist in the read-only atlas note (`synthetic-lethality-atlas-20261129.md`): the "137 non-cancerous lines" (lines 7, 474), the C2 within-SCLC −0.373/p = 0.038 (line 294), the APC → FERMT1 −0.212 (line 371), and the ZNF862 small-n grouping (line 374). The manuscript is now correct; the atlas note was left untouched per the task rules. If the atlas note is ever re-issued, correct it there too.

**Figures:** `figures/make_figures.py` re-run; all assertions passed; all five PNG/PDF pairs regenerated with unchanged values (no figure file needed a content fix).

---

## C. Items still unresolved (exact [TO CHECK] wording now in the draft)

1. "Reference details: volume, page and DOI for every reference — refs 1, 2, 8, 9, 10, 11, 12, 13, 14 and 25 were completed and verified against the primary sources in the independent verification pass (29 Nov 2026); refs 6, 7, 16, 17, 23, 24 and 26 carry volume/pages as given in the draft but were not individually re-verified against PubMed in that pass — confirm them before submission. Do not submit with incomplete references."
2. Two p-value corrections (RB1 → SKP2; CTNNB1 → CTNNB1) — confirmed used correctly everywhere in this pass; retained in the draft as a record.
3. Deletion tests integrated (29 Nov 2026) — verified in this pass (T1–T6 all recomputed; `step7_verify_deletion.py` re-run, ALL CHECKS PASSED).
4. Copy-number data available (24Q4 `OmicsCNGene.csv`, Figshare file 51065324) — verified (thresholds, denominator and class counts recomputed).
5. Author affiliations and corresponding-author email to be confirmed by the author.
6. WRN clinical figures — **verified in this pass** against Yap et al., *Nat Med* 2026;32:4068–4078. Recruitment status of other WRN programmes was not re-verified against ClinicalTrials.gov and is not stated (except the HRO761 trial number).
7. **NEW — C2 (RB1 → E2F3) lineage gate:** the within-SCLC test quoted in the draft was the any-variant test; the truncating-definition test is −0.236, p = 0.228 and does not pass the gate. The author should confirm C2 stays ranked as a same-pathway entry on the glioma leg and the pan-cancer signal.
- Plus the in-text "[TO CHECK — confirm.]" on the Competing interests statement.

### Notes for the author (not blocking, not [TO CHECK] in the draft)

- The atlas note's own errors (137 lines; C2 within-SCLC; FERMT1 −0.212; ZNF862 grouping) persist in that read-only file; the manuscript is fixed. The deletion-tests note and `step7_verify_deletion.py` were correct throughout — the deletion leg had zero number errors.
- The "1,392,076 rows" mutation-file count and the LikelyLoF *row* counts in the Methods correction note (TP53 2,547/2,667 vs 833 HIGH; CDKN2A 444/509 vs 281 HIGH) were taken from the atlas note and not re-derived from the 642 MB file in this pass; the *line* counts behind them (TP53 HIGH 275 / LikelyLoF 779; CDKN2A HIGH 94; NF2 44/33) were verified from the count files.
- Refs 19 and 20 were carried from programme records without a fresh primary-source check in this pass.

---

## D. Journal recommendation (confirm)

**Confirm: *Nature Communications*, Research Article (Resource).** The paper is a primary, resource-scale data analysis with a cleaned, reusable atlas (14 entries, full 1,326-pair / per-cancer / lineage / deletion tables), honest negative controls, and no strict word limit at the journal. Main text is now 6,073 words — above the typical 4,000–5,000-word range, so the trim path in the header (condense the deletion-tests section; cut per-cancer recurrence detail; cut within-lineage numbers in the rejected-pairs paragraph) should be kept in mind, but the length does not change the target: *Nature Communications* has no strict word limit and this is a resource paper. *Cell Genomics* remains the credible second choice; *Nature Genetics* and *Nature Reviews Drug Discovery* remain unsuitable for the reasons stated in the draft. Do not submit anything without the author's decision.

---

*End of verification report.*
