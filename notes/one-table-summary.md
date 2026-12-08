# Synthetic lethality atlas — one table

DepMap Public **24Q4**, dependent = Chronos < **−0.5**, denominator **n = 1,178** lines.
Two screens, **1,202,118 pairs** tested; revised pass filter dep_alt ≥ 5,
mean Chronos difference ≤ −0.20, OR ≥ 2, BH FDR < 0.05: **660 (S1) + 934 (S2)
= 1,326 distinct pairs**. Triage collapses the WRN block (931 pairs) and the
RPL22L1 block (210 pairs) to one entry each and rejects lineage artefacts.
**14 ranked entries below.** Full evidence, controls and caveats in
`synthetic-lethality-atlas-20261129.md`. Druggability verdicts are the
28 Nov filter's, reused only; "not assessed" = not among the filter's 25 genes.

| # | Sensitiser A (definition) | Effector B | A-alt lines | B-dep: alt vs WT | Mean Chronos diff | OR | Fisher p (BH q) | Recurs in | Druggability of B | Class / note |
|---|---|---|---|---|---|---|---|---|---|---|
| A1 | ARID1A (truncating) | ARID1B | 127 | 26/127 (20.5%) vs 0.7% | −0.224 | 38.4 | 1.4e-20 (6.6e-16) | Endometrial 5/21, ovarian 5/15, ESGA 2/9, bladder, breast, B-cell, PDAC; WT dep 0.0 everywhere; colorectal 0/12 | Not assessed | **Paralog SL.** Cleanest selectivity in the atlas; partial penetrance (~1 in 5) |
| A2 | SMARCA4 (truncating) | SMARCA2 | 53 | 19/53 (35.8%) vs 2.2% | −0.345 | 24.6 | 5.1e-16 (1.2e-11) | NSCLC 13/21 (62%) vs 10% WT; ovarian 1/7 | Not assessed | **Paralog SL.** Lung-led; survives within-NSCLC test (p = 3.6e-06) |
| A3 | STAG2 (truncating) | STAG1 | 40 | 20/40 (50.0%) vs 4.0% | −0.531 | 23.7 | 2.8e-16 (6.7e-12) | Glioma 5/7 vs 0/65 WT; Ewing 6/6 vs 43% WT | Not assessed | **Paralog SL.** Truncating definition matters (any-variant dilutes by half) |
| A4 | RPL22 (truncating) | RPL22L1 | 49 | 30/49 (61.2%) vs 5.1% | −0.453 | 29.2 | 6.1e-24 (7.6e-19) | Colorectal 8/12, endometrial 6/12 | Not assessed | **Paralog SL.** Survives ex-MSI (16/23) and within-MSI (14/26 vs 4/51, p = 1.6e-05) tests |
| B1 | MSI / dMMR (HIGH in MLH1/MSH2/MSH6/PMS2) | WRN | 77 | 23/77 (29.9%) vs 2.6% | −0.431 | 15.7 | 1.7e-15 | Colorectal 8/13, endometrial 10/16 | Not assessed in filter; WRN inhibitors in Phase 1 (RO7589831, Nat Med 2026, NCT06004245; HRO761, NCT05838768) | **Shared-state SL.** Collapses 931 WRN pairs — the A genes are MSI markers, not independent sensitisers |
| C1 | APC (truncating) | CTNNB1 | 78 | 53/78 (67.9%) vs 6.3% | −0.765 | 31.7 | 1.1e-38 (7.1e-33) | Colorectal 39/49 (80%) vs 57% WT | Not assessed | Same-pathway (Wnt) addiction, not SL; narrow window |
| C1b | APC (truncating) | TCF7L2 | 78 | 43/78 (55.1%) vs 3.7% | −0.478 | 31.7 | 9.5e-34 (3.0e-28) | Colorectal 34/49; fails within-colorectal test (p = 0.52) | **Hard** (28 Nov filter) | Same-pathway (Wnt); weaker than CTNNB1 |
| C2 | RB1 (truncating) | E2F3 | 74 | 42/74 (56.8%) vs 9.6% | −0.462 | 12.4 | 1.9e-21 (1.2e-16) | Glioma 9/9 vs 14% WT; SCLC 11/16; bladder 3/6 | **Hard** (28 Nov filter) | Same-pathway (RB/E2F) addiction |
| C2b | RB1 (truncating) | SKP2 | 74 | 67/74 (90.5%) vs 56.2% | −0.547 | 7.4 | 2.6e-06 | Glioma 9/9, bladder 6/6 | Not assessed | Same RB/E2F axis; poor window (SKP2 58% WT-dependent) |
| C3 | BRAF (any-variant) | DUSP4 | 126 | 46/126 (36.5%) vs 2.5% | −0.389 | 22.7 | 1.8e-30 (5.2e-25) | Melanoma 36/51 (71%) vs 20% WT; colorectal 5/19 | Not assessed | Same-pathway (MAPK feedback) in BRAF-mutant melanoma; survives within-melanoma test (p = 0.0007) |
| C3b | BRAF (any-variant) | PEA15 | 126 | 18/126 (14.3%) vs 0.1% | −0.207 | 175 | 6.3e-13 | Melanoma-led; within-melanoma p = 0.015 | Not assessed | Same MAPK-feedback biology, lower penetrance |
| C4 | KRAS / CTNNB1 (any-variant) | KRAS / CTNNB1 (same gene) | 190 / 58 | 177/190 (93.2%) vs 22.5%; 26/58 (44.8%) vs 8.6% | −1.161 / −0.439 | 47.0 / 8.7 | 7.0e-80 / 3.1e-08 | Pancreatic, colorectal-led | KRAS: not assessed here (approved KRAS G12C drugs exist — not a filter verdict) | Same-gene addiction, listed only so it is not mistaken for SL |
| D1 | CDKN2A (truncating) | EGFR | 94 | 39/94 (41.5%) vs 17.1% | −0.219 | 3.45 | 3.1e-04 (q) | HNSC-led; within-HNSC p = 0.038 nominal | **Druggable now** (28 Nov filter) | **Cross-pathway candidate — needs validation.** Only druggable-B candidate in the atlas; decisive test = isogenic CDKN2A-KO EGFR sensitivity |
| E1 | MSH3 (truncating) | MDM2 | 41 | 28/41 (68.3%) vs 31.3% | −0.274 | 4.73 | 3.5e-06 (0.0042) | Endometrial-led (within-endometrial p = 0.0004) | Not assessed | **Unexplained.** Not MSI (MSI→MDM2 p = 0.26) and not TP53-WT confounding; no mechanism — hypothesis-generating |

## Controls (same denominator and definition)

| Control | Result | Verdict |
|---|---|---|
| NF2 LoF → TEAD1, mesothelioma (21 lines) | 2/3 vs 8/18 dependent, **Fisher p = 0.5865** | **Negative control reproduced exactly** (programme's 0.586) |
| NF2 → TEAD1, pan-cancer | Any-variant p = 0.0117; truncating p = 0.0068; FDR 0.78 / 0.95; fails pass filters | Nominal only — NF2 mutation does not predict TEAD1 dependency |
| BRCA1/2 → PARP1 | BRCA2 truncating 4/42 (9.5%) vs 2.3% WT, p = 0.0195 nominal, mean diff −0.061; BRCA1 p = 0.41 | **Does not reproduce** — KO cannot see PARP trapping |
| ATM → ATR; TP53 → WEE1/CHEK1 | ATR 99.2%, WEE1/CHEK1 100% dependent genome-wide | **Untestable** — pan-essential effectors |
| MTAP → PRMT5/MAT2A | Not run | **Incomplete** — needs copy-number data (no CNA file available) |
| CDKN2A → CDK4 / CDK6 | CDK4 p = 0.11, mean diff +0.008; CDK6 p = 0.87 | No signal (CDK6 is druggable now, but CDKN2A loss does not predict CDK6 dependency) |

## What could not be verified

- **Copy number (all of it):** no CNA file on disk; Figshare (WAF challenge) and depmap.org (Cloudflare Turnstile) downloads blocked 29 Nov 2026. All deletion/amplification tests incomplete.
- **DNA2** has no column in the Chronos matrix (B set effectively 281, not 282).
- **Cancer Gene Census / OncoKB** lists not accessible without login (CGC redirects; OncoKB API 401); A sets are the data-driven "recurrently altered" definition instead.
- Mutation file is 26Q3-era joined to 24Q4 dependency — all mutation results are **directional**, not same-release.

## Addendum — deletion / amplification tests (29 Nov 2026)

Copy-number data (DepMap 24Q4 `OmicsCNGene.csv`, Figshare file 51065324) are now
on disk. Values are **linear** relative CN (diploid ~1.0), not log2 — thresholds:
deep deletion CN ≤ 0.5, amplification CN ≥ 2.0; denominator n = 1,174 (of 1,178).
Full evidence in `deletion-tests-20261129.md`; independent re-computation from
raw CSVs 60/60 OK. The 14 ranked entries above are unchanged; the "incomplete"
controls are now resolved:

| Test | Result | Status |
|---|---|---|
| MTAP-del → PRMT5 / MAT2A | PRMT5 nominal only (96.6% vs 93.3% WT, OR 2.03, p = 0.044, q = 0.088, mean diff −0.186); MAT2A null (OR 0.66, p = 0.55). 292/293 MTAP-del lines also CDKN2A-del — no MTAP-specific effect separable | **Tested, no window** |
| NF2-del → TEAD1 | Pan-cancer nominal only (7/17, 41.2% vs 16.4%, p = 0.015, q = 0.087); mesothelioma p = 0.36. NF2 loss by either mechanism (n = 50): TEAD1 q = 0.0017 but mean diff −0.178 fails the pass filter; mesothelioma p = 0.20 | **Tested, still null** |
| CDKN2A-del → EGFR (D1) | Pan-cancer null (OR 0.94, p = 0.76); within-HNSC reversed (54.5% vs 74.0% WT, OR 0.42, p = 0.17). Sequence-defined within-HNSC result reproduces exactly (p = 0.038) on a disjoint line set | **D1 downgraded — decisive test fails** |
| CDKN2A-del → CDK6 | Real enrichment (OR 2.22, p = 1.1e-10) but mean diff −0.164 fails the pre-registered cut in every definition (any-loss −0.197) | **Near-miss, fails pass filter** |
| PTEN-del → B set | Primary (n = 30): 0 passing; best EGLN1 q = 0.091. Strict cut (n = 17), full 281-gene screen: PTEN-del → EGLN1 passes (52.9% vs 11.2%, OR 8.89, q = 0.011) | **Null at primary; one exploratory lead (EGLN1)** |
| BRCA1/2-del → PARP1/PARP2 | PARP1 0 dependent in all BRCA-del lines; PARP2 1/20 BRCA2-del (p = 0.050, q = 0.20). No line reaches CN ≤ 0.25 for BRCA1/2 | **Tested, does not reproduce** |
| ERBB2-amp → B set | 6 passing: ERBB2 (same-gene), ERBB3 (same-pathway), STXBP3, STX4, GRHL2, KLF5. Only ERBB2/ERBB3/STXBP3 survive within-breast; STXBP3 hypothesis-generating | **6 passing, 3 breast-robust** |
| MYC-amp → B set | 0 of 281 prefiltered, 0 passing; MYC self = same-gene addiction (99.4% vs 94.0% WT) | **Clean null** |

No other content in this summary is changed by this addendum.
