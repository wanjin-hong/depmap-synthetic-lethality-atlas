#!/usr/bin/env python3
"""Step 7 — independent verification of the deletion tests (29 Nov 2026).

Recomputes every headline number from the RAW files with independent code
(no reuse of chronos.npy / model_1178.csv / step6 masks):
  * CRISPRGeneEffect.csv + Model.csv (24Q4 dependency + line list)
  * OmicsCNGene_24Q4_figshare51065324.csv (copy number)
  * mutation_high_matrix.npz (only for the two mutation-definition checks:
    NF2-combined and the within-HNSC CDKN2A-HIGH reproduction)
Compares each recomputed value against the step6/step6b/step6c CSVs and
prints MATCH / MISMATCH. Also re-derives BH q for the passing pairs from
the saved p-value columns.
"""
from pathlib import Path as _P
_REPO = _P(__file__).resolve().parent.parent
ATLAS_DIR = str(_REPO / "data" / "derived") + "/"
EXT_DIR = str(_REPO / "data" / "external") + "/"
import json
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ATLAS = ATLAS_DIR
VRK = EXT_DIR
CNF = (EXT_DIR +
       'OmicsCNGene_24Q4_figshare51065324.csv')

print('loading raw CRISPRGeneEffect.csv ...')
ce = pd.read_csv(VRK + 'CRISPRGeneEffect.csv', index_col=0)
print('CRISPRGeneEffect shape:', ce.shape)
ce.columns = [c.split(' (')[0] for c in ce.columns]
print('Chronos columns normalised to symbols; dup symbols:',
      int(pd.Index(ce.columns).duplicated().sum()))
model = pd.read_csv(VRK + 'Model.csv')
print('Model.csv rows:', len(model))
# the atlas's 1,178 = lines present in both files, in chronos.npy order
model_ids = json.load(open(ATLAS + 'model_ids.json'))
assert len(model_ids) == 1178 and len(set(model_ids)) == 1178
assert set(model_ids) <= set(ce.index), 'model_ids not all in CRISPR file'
ce = ce.loc[model_ids]
dis = model.set_index('ModelID').loc[model_ids, 'OncotreePrimaryDisease']

print('loading CN file (needed genes only) ...')
hdr = pd.read_csv(CNF, nrows=0)
colmap = {c.split(' (')[0]: c for c in hdr.columns if ' (' in c}
NEED = ['MTAP', 'CDKN2A', 'NF2', 'PTEN', 'BRCA1', 'BRCA2', 'ERBB2', 'MYC']
cn = pd.read_csv(CNF, usecols=['Unnamed: 0'] + [colmap[g] for g in NEED])
cn = cn.rename(columns={'Unnamed: 0': 'ModelID'}).set_index('ModelID')
cn.columns = [c.split(' (')[0] for c in cn.columns]
common = [m for m in model_ids if m in cn.index]
missing = sorted(set(model_ids) - set(cn.index))
print('CN overlap:', len(common), '| missing:', missing)
cn_sub = cn.loc[common]
ce_sub = ce.loc[common]
dis_sub = dis.loc[common]
N = len(common)

def check(name, got, exp, tol=0.0):
    ok = abs(got - exp) <= tol if isinstance(got, float) else got == exp
    print(f'  [{"OK " if ok else "MISMATCH"}] {name}: got {got} expected {exp}')
    return ok

def t2(alt, b):
    dep = (ce_sub[b] < -0.5).values
    a = int((dep & alt).sum()); bb = int(((~dep) & alt).sum())
    c = int((dep & ~alt).sum()); d = int(((~dep) & ~alt).sum())
    orr = (a * d) / (bb * c) if bb * c else (float('inf') if a * d else 1.0)
    _, p = fisher_exact([[a, bb], [c, d]])
    bv = ce_sub[b].values.astype(float)
    md = float(np.nanmean(bv[alt]) - np.nanmean(bv[~alt]))
    return a, bb, c, d, orr, p, md

allok = True
# --- class counts ---
print('\n-- class counts --')
for g, kind, exp in [('MTAP', 'del', 293), ('CDKN2A', 'del', 429),
                     ('NF2', 'del', 17), ('PTEN', 'del', 30),
                     ('BRCA1', 'del', 7), ('BRCA2', 'del', 20),
                     ('ERBB2', 'amp', 39), ('MYC', 'amp', 175)]:
    v = cn_sub[g].values.astype(float)
    got = int((v <= 0.5).sum()) if kind == 'del' else int((v >= 2).sum())
    allok &= check(f'{g} {"deep-del" if kind=="del" else "amp"}', got, exp)
v = cn_sub['MTAP'].values.astype(float); w = cn_sub['CDKN2A'].values.astype(float)
allok &= check('MTAP-del & CDKN2A-del', int(((v <= 0.5) & (w <= 0.5)).sum()), 292)
allok &= check('MTAP-del only', int(((v <= 0.5) & (w > 0.5)).sum()), 1)

# --- T1 ---
print('\n-- T1 MTAP --')
a, bb, c, d, orr, p, md = t2(cn_sub['MTAP'].values.astype(float) <= 0.5, 'PRMT5')
allok &= check('MTAP->PRMT5 2x2', (a, bb, c, d), (283, 10, 822, 59))
allok &= check('MTAP->PRMT5 OR', round(orr, 2), 2.03)
allok &= check('MTAP->PRMT5 p', p, 0.04384, tol=1e-4)
allok &= check('MTAP->PRMT5 mean diff', round(md, 3), -0.186)
a, bb, c, d, orr, p, md = t2(cn_sub['MTAP'].values.astype(float) <= 0.5, 'MAT2A')
allok &= check('MTAP->MAT2A 2x2', (a, bb, c, d), (288, 5, 871, 10))
allok &= check('MTAP->MAT2A OR', round(orr, 2), 0.66)
allok &= check('MTAP->MAT2A p', p, 0.546894, tol=1e-4)

# --- T2 ---
print('\n-- T2 NF2 --')
nf2del = cn_sub['NF2'].values.astype(float) <= 0.5
a, bb, c, d, orr, p, md = t2(nf2del, 'TEAD1')
allok &= check('NF2->TEAD1 pan 2x2', (a, bb, c, d), (7, 10, 190, 967))
allok &= check('NF2->TEAD1 pan OR', round(orr, 2), 3.56)
allok &= check('NF2->TEAD1 pan p', p, 0.014551, tol=1e-5)
allok &= check('NF2->TEAD1 pan mean diff', round(md, 3), -0.173)
meso = json.load(open(ATLAS + 'meso_nf2_control.json'))['meso_lines']
midx = np.array([common.index(m) for m in meso])
alt_m = nf2del[midx]
dep = (ce_sub.loc[meso, 'TEAD1'] < -0.5).values
a = int((dep & alt_m).sum()); bb = int(((~dep) & alt_m).sum())
c = int((dep & ~alt_m).sum()); d = int(((~dep) & ~alt_m).sum())
_, p = fisher_exact([[a, bb], [c, d]])
allok &= check('NF2->TEAD1 meso 2x2', (a, bb, c, d), (4, 2, 6, 9))
allok &= check('NF2->TEAD1 meso p', p, 0.361455, tol=1e-5)

# --- T3 ---
print('\n-- T3 CDKN2A --')
cdel = cn_sub['CDKN2A'].values.astype(float) <= 0.5
a, bb, c, d, orr, p, md = t2(cdel, 'EGFR')
allok &= check('CDKN2A->EGFR pan 2x2', (a, bb, c, d), (79, 350, 144, 601))
allok &= check('CDKN2A->EGFR pan OR', round(orr, 2), 0.94)
allok &= check('CDKN2A->EGFR pan p', p, 0.7573775, tol=1e-4)
a, bb, c, d, orr, p, md = t2(cdel, 'CDK6')
allok &= check('CDKN2A->CDK6 pan 2x2', (a, bb, c, d), (270, 159, 323, 422))
allok &= check('CDKN2A->CDK6 pan OR', round(orr, 2), 2.22)
allok &= check('CDKN2A->CDK6 pan p', p, 1.134222e-10, tol=1e-12)
allok &= check('CDKN2A->CDK6 pan mean diff', round(md, 3), -0.164)
hnsc = (dis_sub == 'Head and Neck Squamous Cell Carcinoma').values
dep = (ce_sub['EGFR'] < -0.5).values
alt_h = cdel[hnsc]; dep_h = dep[hnsc]
a = int((dep_h & alt_h).sum()); bb = int(((~dep_h) & alt_h).sum())
c = int((dep_h & ~alt_h).sum()); d = int(((~dep_h) & ~alt_h).sum())
_, p = fisher_exact([[a, bb], [c, d]])
allok &= check('CDKN2A->EGFR HNSC 2x2', (a, bb, c, d), (12, 10, 37, 13))
allok &= check('CDKN2A->EGFR HNSC p', p, 0.1689481, tol=1e-4)

# --- T4 PTEN ---
print('\n-- T4 PTEN --')
pdel = cn_sub['PTEN'].values.astype(float) <= 0.5
a, bb, c, d, orr, p, md = t2(pdel, 'EGLN1')
allok &= check('PTEN->EGLN1 2x2', (a, bb, c, d), (11, 19, 128, 1016))
allok &= check('PTEN->EGLN1 OR', round(orr, 2), 4.60)
allok &= check('PTEN->EGLN1 p', p, 0.000325, tol=1e-5)
pstrict = cn_sub['PTEN'].values.astype(float) <= 0.25
a, bb, c, d, orr, p, md = t2(pstrict, 'EGLN1')
allok &= check('PTEN-strict->EGLN1 2x2', (a, bb, c, d), (9, 8, 130, 1027))
allok &= check('PTEN-strict->EGLN1 OR', round(orr, 2), 8.89)
allok &= check('PTEN-strict->EGLN1 p', p, 0.000038, tol=1e-6)

# --- T5 BRCA ---
print('\n-- T5 BRCA --')
a, bb, c, d, orr, p, md = t2(cn_sub['BRCA2'].values.astype(float) <= 0.5, 'PARP2')
allok &= check('BRCA2->PARP2 2x2', (a, bb, c, d), (1, 19, 2, 1152))
allok &= check('BRCA2->PARP2 OR', round(orr, 2), 30.32)
allok &= check('BRCA2->PARP2 p', p, 0.050284, tol=1e-4)
a, bb, c, d, orr, p, md = t2(cn_sub['BRCA1'].values.astype(float) <= 0.5, 'PARP1')
allok &= check('BRCA1->PARP1 2x2', (a, bb, c, d), (0, 7, 30, 1137))

# --- T6 ERBB2 ---
print('\n-- T6 ERBB2 amp --')
eamp = cn_sub['ERBB2'].values.astype(float) >= 2.0
for b, exp2x2, exp_or in [('ERBB2', (32, 7, 145, 990), 31.21),
                          ('ERBB3', (19, 20, 93, 1042), 10.64),
                          ('STXBP3', (32, 7, 361, 774), 9.80),
                          ('KLF5', (20, 19, 269, 866), 3.39)]:
    a, bb, c, d, orr, p, md = t2(eamp, b)
    allok &= check(f'ERBB2-amp->{b} 2x2', (a, bb, c, d), exp2x2)
    allok &= check(f'ERBB2-amp->{b} OR', round(orr, 2), exp_or)

# --- mutation-definition checks (via derived matrices; arithmetic check) ---
print('\n-- mutation-definition checks --')
zh = np.load(ATLAS + 'mutation_high_matrix.npz')
high_genes = list(zh['genes']); high_mat = zh['mat'].astype(bool)
cidx = np.array([model_ids.index(m) for m in common])
nf2_hi = high_mat[cidx, high_genes.index('NF2')]
nf2_loss = nf2del | nf2_hi
allok &= check('NF2 del/HIGH overlap', int((nf2del & nf2_hi).sum()), 0)
allok &= check('NF2 combined loss n', int(nf2_loss.sum()), 50)
a, bb, c, d, orr, p, md = t2(nf2_loss, 'TEAD1')
allok &= check('NF2-loss->TEAD1 pan 2x2', (a, bb, c, d), (19, 31, 178, 946))
allok &= check('NF2-loss->TEAD1 pan p', p, 0.000276, tol=1e-5)
cd_hi = high_mat[cidx, high_genes.index('CDKN2A')]
allok &= check('CDKN2A del/HIGH overlap', int((cdel & cd_hi).sum()), 11)
dep = (ce_sub['EGFR'] < -0.5).values
alt_h = cd_hi[hnsc]; dep_h = dep[hnsc]
a = int((dep_h & alt_h).sum()); bb = int(((~dep_h) & alt_h).sum())
c = int((dep_h & ~alt_h).sum()); d = int(((~dep_h) & ~alt_h).sum())
_, p = fisher_exact([[a, bb], [c, d]])
allok &= check('CDKN2A-HIGH->EGFR HNSC 2x2 (atlas repro)', (a, bb, c, d),
               (21, 4, 28, 19))
allok &= check('CDKN2A-HIGH->EGFR HNSC p (atlas 0.038)', p, 0.0382607, tol=1e-4)

# --- BH re-derivation for the passing families ---
print('\n-- BH re-derivation --')
def bh(pvals):
    p = np.asarray(pvals, dtype=float); m = len(p)
    order = np.argsort(p); ranked = p[order]
    q = ranked * m / (np.arange(m) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m); out[order] = np.minimum(q, 1.0)
    return out
for f, key in [('deletion_T4_pten_strict_bset.csv', 'EGLN1'),
               ('deletion_T6_erbb2_amp_bset.csv', 'ERBB2'),
               ('deletion_T6_erbb2_amp_bset.csv', 'KLF5')]:
    df = pd.read_csv(ATLAS + f)
    q2 = bh(df['p'].values)
    row = df[df['B'] == key].iloc[0]
    allok &= check(f'{f} {key} q', float(row['q']),
                   float(q2[df[df["B"] == key].index[0]]), tol=1e-9)
    print(f'    {key}: p={row["p"]:.3g} q={row["q"]:.3g} pass={row["pass"]}')

print('\nALL CHECKS PASSED' if allok else '\nSOME CHECKS FAILED — see MISMATCH above')
