# A DepMap synthetic lethality atlas of paralog pairs, MSI–WRN dependency, and CRISPR-knockout limits

**Author:** WanJin Hong (Institute of Molecular and Cell Biology, A*STAR, Singapore; hong_wanjin@a-star.edu.sg)

**Status:** Submitted to *Nature Communications*, December 2026. This repository archives the manuscript, tables, supplementary data, figures and analysis code for the submitted version. A Zenodo DOI for this archive will be minted on release and cited here.

## What this is

A systematically triaged synthetic lethality atlas built from DepMap Public 24Q4 (1,178 cell lines; dependency defined as Chronos < −0.5). Two pan-cancer mutation screens tested 1,202,118 (sensitiser, effector) gene pairs; 1,326 distinct pairs pass the revised filter (odds ratio ≥ 2, Benjamini–Hochberg FDR < 0.05, mean Chronos difference ≤ −0.20) and collapse, after shared-state and within-lineage gates, to 14 ranked atlas entries (15 gene pairs). Four paralog synthetic lethalities survive all gates — ARID1A → ARID1B, SMARCA4 → SMARCA2, STAG2 → STAG1, RPL22 → RPL22L1 — alongside one shared-state entry (MSI/dMMR → WRN). Same-release copy-number deletion/amplification tests (1,190 tests, n = 1,174 lines) add no atlas entries and downgrade the CDKN2A → EGFR candidate. Controls (BRCA1/2 → PARP1 null in CRISPR knockout; NF2 → TEAD1 null, P = 0.5865) bound what knockout screens can and cannot detect.

## Repository layout

- `manuscript/` — submitted merged proof PDF (`manuscript_submitted_proof.pdf`) and the source draft text (`manuscript_source_draft.md`; the submitted proof carries the final title).
- `tables/` — Tables 1–3 (atlas entries; controls; rejected pairs), each as `.xlsx` and `.tsv`.
- `supplementary-data/` — Supplementary Data 1–4, each as `.xlsx` plus a delimited text version (`.tsv`/`.csv`):
  - SD1: all 1,326 distinct revised passing pairs.
  - SD2: per-cancer recurrence for the finalists (60 rows).
  - SD3: lineage profile for all 1,241 original strict passing pair-rows.
  - SD4: all 1,190 copy-number deletion/amplification test results.
- `figures/` — Figures 1–5 (PDF + PNG) and `make_figures.py`, which recomputes every plotted number from the derived CSVs in `data/derived/`.
- `analysis/` — the atlas pipeline, in order:
  - `step1_load_verify.py` — load DepMap 24Q4, verify denominators, build alteration matrices.
  - `step2_screen.py` — S1/S2 pair screens (1,202,118 pairs).
  - `step3_triage_controls.py` — triage gates and control pairs.
  - `step4_msi_and_recurrence.py` — MSI/WRN collapse and per-cancer recurrence.
  - `step5_verify.py` — independent verification from raw files.
  - `step6_deletion_tests.py`, `step6b_deletion_followups.py`, `step6c_pten_strict_screen.py` — copy-number deletion/amplification tests.
  - `step7_verify_deletion.py` — independent verification of the deletion tests.
- `data/derived/` — derived tables and small matrices produced by the pipeline (screen passing/prefiltered CSVs, control pairs, recurrence tables, deletion-test outputs, model list for the 1,178 lines). The 84 MB Chronos matrix (`chronos.npy`) and the full-screen result matrices are not archived here; `step1_load_verify.py` and `step2_screen.py` regenerate them from the external inputs below.
- `data/external/` — place the downloaded DepMap inputs here (not redistributed; see below).
- `notes/` — atlas research note, deletion-tests note, one-table summary, and the independent verification report.

## Data sources (external inputs)

All primary data are public DepMap Public 24Q4 files, downloadable from https://depmap.org/portal/download/ :

- `CRISPRGeneEffect.csv` and `Model.csv` (dependency scores and cell-line metadata) → `data/external/`
- `OmicsSomaticMutations.csv` (somatic mutations) → `data/external/`
- `OmicsCNGene.csv` (copy number; Figshare file 51065324), saved as `OmicsCNGene_24Q4_figshare51065324.csv` → `data/external/`
- Effector (B-gene) set: the 269 recurrent cancer-type dependencies from the companion twenty-cancer programme (archived at Zenodo, doi:10.5281/zenodo.24561860) plus 12 canonical synthetic-lethality effectors; `step2_screen.py` reads the companion `top20.csv` files from `data/external/multi-cancer-selective-targets-20261120/` and `data/external/depmap-tnbc-top20.csv` — copy those from the companion archive, or use the archived `data/derived/screen_sets.json`, which records the exact sets used.

Release, definition and denominator throughout: **DepMap Public 24Q4; dependent = Chronos < −0.5; n = 1,178 cell lines** (copy-number tests n = 1,174).

## Reproducing the analysis

Requirements: Python 3.12 with `numpy`, `pandas`, `scipy`, `matplotlib` (and `openpyxl` only to regenerate the `.xlsx` workbooks).

```bash
# 1. Download the DepMap 24Q4 inputs listed above into data/external/
# 2. Build matrices and verify denominators
python3 analysis/step1_load_verify.py
# 3. Run the screens and triage
python3 analysis/step2_screen.py
python3 analysis/step3_triage_controls.py
python3 analysis/step4_msi_and_recurrence.py
# 4. Copy-number tests
python3 analysis/step6_deletion_tests.py
python3 analysis/step6b_deletion_followups.py
python3 analysis/step6c_pten_strict_screen.py
# 5. Independent verification (recomputes headline numbers from raw files)
python3 analysis/step5_verify.py
python3 analysis/step7_verify_deletion.py
# 6. Figures (recomputes every plotted number from data/derived/)
python3 figures/make_figures.py
```

Scripts resolve all paths relative to the repository root, so they can be run from any working directory.

## Citation

Please cite the manuscript (details on publication) and this archive. Machine-readable citation metadata are in `CITATION.cff`.

## Licence

- Code (`analysis/`, `figures/make_figures.py`): MIT Licence (see `LICENSE`).
- Data, tables, figures and documentation in this repository: Creative Commons Attribution 4.0 International (CC BY 4.0).
- DepMap source data remain under the DepMap terms of use and are not redistributed here.

## Companion archive

Twenty-cancer DepMap selective-dependency programme: Zenodo doi:10.5281/zenodo.24561860 (v1.0.1).
