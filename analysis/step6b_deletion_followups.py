#!/usr/bin/env python3
"""Step 6b — follow-ups to the deletion tests (29 Nov 2026).

1. Chronos-NaN audit for the B set.
2. NF2 loss by EITHER mechanism (deep deletion OR truncating sequence
   variant) -> TEAD axis, pan-cancer and mesothelioma (the del and HIGH
   sets are disjoint, so the combined set is the fair "NF2 loss" test).
3. CDKN2A: overlap of deletion vs truncating definitions; reproduce the
   atlas's within-HNSC CDKN2A-HIGH -> EGFR result from the mutation
   matrices; CDKN2A any-loss (del OR HIGH) -> EGFR pan-cancer + HNSC.
4. ERBB2-amp passing pairs: lineage profile of the 39 amp lines,
   within-breast tests, and co-amplification check of the passing B genes
   (is the B gene itself amplified in ERBB2-amp lines?).
5. PTEN strict-cut (<=0.25) sensitivity for the T4 near-misses.
6. MYC -> MYC row from the T6 MYC file.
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
CNF = (EXT_DIR +
       'OmicsCNGene_24Q4_figshare51065324.csv')
DEL, AMP = 0.5, 2.0

chronos = np.load(ATLAS + 'chronos.npy').astype(np.float64)
cgenes = json.load(open(ATLAS + 'chronos_genes.json'))
gidx = {g: i for i, g in enumerate(cgenes)}
model_ids = json.load(open(ATLAS + 'model_ids.json'))
model = pd.read_csv(ATLAS + 'model_1178.csv', index_col=0).loc[model_ids]
disease = model['OncotreePrimaryDisease'].values
bset = json.load(open(ATLAS + 'screen_sets.json'))['Bset']

hdr = pd.read_csv(CNF, nrows=0)
colmap = {c.split(' (')[0]: c for c in hdr.columns if ' (' in c}
NEED = ['MTAP', 'CDKN2A', 'NF2', 'PTEN', 'ERBB2', 'ERBB3', 'STXBP3',
        'STX4', 'GRHL2', 'KLF5', 'EGFR']
cn = pd.read_csv(CNF, usecols=['Unnamed: 0'] + [colmap[g] for g in NEED])
cn = cn.rename(columns={'Unnamed: 0': 'ModelID'}).set_index('ModelID')
cn.columns = [c.split(' (')[0] for c in cn.columns]
common = [m for m in model_ids if m in cn.index]
cidx = np.array([model_ids.index(m) for m in common])
cn_sub = cn.loc[common]
dis_sub = disease[cidx]
N = len(common)
print('overlap n =', N)

zh = np.load(ATLAS + 'mutation_high_matrix.npz')
high_genes = list(zh['genes']); high_mat = zh['mat'].astype(bool)

def bh(pvals):
    p = np.asarray(pvals, dtype=float); m = len(p)
    order = np.argsort(p); ranked = p[order]
    q = ranked * m / (np.arange(m) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m); out[order] = np.minimum(q, 1.0)
    return out

def test_on(idx, alt, b, label):
    """Fisher + means on the line subset idx (indices into the CN overlap)."""
    bv = chronos[cidx[idx], gidx[b]]
    dep = bv < -0.5
    a_ = alt
    a = int((dep & a_).sum()); bb = int(((~dep) & a_).sum())
    c = int((dep & ~a_).sum()); d = int(((~dep) & ~a_).sum())
    n_alt, n_wt = a + bb, c + d
    orr = (a * d) / (bb * c) if bb * c else (float('inf') if a * d else 1.0)
    _, p = fisher_exact([[a, bb], [c, d]])
    ma = float(np.nanmean(bv[a_])) if n_alt else float('nan')
    mw = float(np.nanmean(bv[~a_])) if n_wt else float('nan')
    return dict(A=label, B=b, n_alt=n_alt, dep_alt=a,
                dep_frac_alt=round(a / n_alt, 4) if n_alt else np.nan,
                n_wt=n_wt, dep_wt=c,
                dep_frac_wt=round(c / n_wt, 4) if n_wt else np.nan,
                mean_alt=round(ma, 3), mean_wt=round(mw, 3),
                mean_diff=round(ma - mw, 3),
                OR=(round(float(orr), 2) if np.isfinite(orr) else float('inf')),
                p=float(p))

# --- 1. Chronos NaN audit for the B set ---
nan_per_gene = np.isnan(chronos).sum(axis=0)
affected = [(b, int(nan_per_gene[gidx[b]])) for b in bset
            if nan_per_gene[gidx[b]] > 0]
print('\n--- B-set genes with NaN Chronos values:',
      len(affected), 'of', len(bset), '---')
print(affected)
print('total Chronos NaN cells:', int(np.isnan(chronos).sum()), 'of',
      chronos.size)

# --- 2. NF2 combined loss ---
nf2_del = cn_sub['NF2'].values.astype(float) <= DEL
nf2_hi = high_mat[cidx, high_genes.index('NF2')]
print(f'\n--- NF2 del ({int(nf2_del.sum())}) vs HIGH ({int(nf2_hi.sum())}) '
      f'overlap: {int((nf2_del & nf2_hi).sum())} ---')
nf2_loss = nf2_del | nf2_hi
print('NF2 loss by either mechanism:', int(nf2_loss.sum()))
TEAD = ['TEAD1', 'TEAD2', 'TEAD3', 'TEAD4', 'YAP1', 'WWTR1']
allidx = np.arange(N)
rows = [test_on(allidx, nf2_loss, b, 'NF2-loss (del OR HIGH) pan-cancer')
        for b in TEAD]
df = pd.DataFrame(rows); df['q'] = bh(df['p'].values)
df['pass'] = ((df['dep_alt'] >= 5) & (df['mean_diff'] <= -0.20) &
              (df['OR'] >= 2.0) & (df['q'] < 0.05))
df.to_csv(ATLAS + 'deletion_T2_nf2_combined_pancancer.csv', index=False)
print(df.to_string(index=False))
meso = json.load(open(ATLAS + 'meso_nf2_control.json'))
meso_cn = [m for m in meso['meso_lines'] if m in cn.index]
midx = np.array([common.index(m) for m in meso_cn])
print('meso: NF2-del lines:', [meso_cn[i] for i in np.where(nf2_del[midx])[0]])
print('meso: NF2-HIGH lines:', [meso_cn[i] for i in np.where(nf2_hi[midx])[0]])
print('meso: NF2-loss (either):', int(nf2_loss[midx].sum()), 'of', len(midx))
rows = [test_on(midx, nf2_loss[midx], b, 'NF2-loss (del OR HIGH) mesothelioma')
        for b in TEAD]
df = pd.DataFrame(rows); df['q'] = bh(df['p'].values)
df['pass'] = ((df['dep_alt'] >= 5) & (df['mean_diff'] <= -0.20) &
              (df['OR'] >= 2.0) & (df['q'] < 0.05))
df.to_csv(ATLAS + 'deletion_T2_nf2_combined_mesothelioma.csv', index=False)
print(df.to_string(index=False))

# --- 3. CDKN2A definitions ---
cdkn2a_del = cn_sub['CDKN2A'].values.astype(float) <= DEL
cdkn2a_hi = high_mat[cidx, high_genes.index('CDKN2A')]
print(f'\n--- CDKN2A del ({int(cdkn2a_del.sum())}) vs HIGH '
      f'({int(cdkn2a_hi.sum())}) overlap: {int((cdkn2a_del & cdkn2a_hi).sum())} ---')
print(f'  del-only: {int((cdkn2a_del & ~cdkn2a_hi).sum())}; '
      f'HIGH-only: {int((~cdkn2a_del & cdkn2a_hi).sum())}; '
      f'neither: {int((~cdkn2a_del & ~cdkn2a_hi).sum())}')
hnsc = dis_sub == 'Head and Neck Squamous Cell Carcinoma'
print(f'  within HNSC (n={int(hnsc.sum())}): del {int((cdkn2a_del & hnsc).sum())}, '
      f'HIGH {int((cdkn2a_hi & hnsc).sum())}, overlap '
      f'{int((cdkn2a_del & cdkn2a_hi & hnsc).sum())}')
hidx = np.where(hnsc)[0]
# reproduce the atlas's within-HNSC CDKN2A-HIGH -> EGFR (atlas: mean diff -0.238, p=0.038)
r = test_on(hidx, cdkn2a_hi[hidx], 'EGFR',
            'CDKN2A-HIGH within HNSC (atlas reproduction)')
print('ATLAS REPRODUCTION within-HNSC CDKN2A-HIGH -> EGFR:', r)
cdkn2a_loss = cdkn2a_del | cdkn2a_hi
print('CDKN2A any-loss (del OR HIGH):', int(cdkn2a_loss.sum()))
rows = [test_on(allidx, cdkn2a_loss, b, 'CDKN2A-loss (del OR HIGH) pan-cancer')
        for b in ['CDK4', 'CDK6', 'EGFR']]
rows.append(test_on(hidx, cdkn2a_loss[hidx], 'EGFR',
                    'CDKN2A-loss (del OR HIGH) within HNSC'))
df = pd.DataFrame(rows); df['q'] = bh(df['p'].values)
df['pass'] = ((df['dep_alt'] >= 5) & (df['mean_diff'] <= -0.20) &
              (df['OR'] >= 2.0) & (df['q'] < 0.05))
df.to_csv(ATLAS + 'deletion_T3_cdkn2a_anyloss.csv', index=False)
print(df.to_string(index=False))

# --- 4. ERBB2-amp passing pairs: lineage + within-breast + co-amp ---
erbb2_amp = cn_sub['ERBB2'].values.astype(float) >= AMP
print('\n--- ERBB2-amp lines by disease (n =', int(erbb2_amp.sum()), ') ---')
print(pd.Series(dis_sub[erbb2_amp]).value_counts().to_string())
breast = dis_sub == 'Invasive Breast Carcinoma'
bidx = np.where(breast)[0]
print('breast lines with CN data:', int(breast.sum()),
      '| ERBB2-amp within breast:', int((erbb2_amp & breast).sum()))
passing_B = ['ERBB2', 'ERBB3', 'STXBP3', 'STX4', 'GRHL2', 'KLF5']
rows = [test_on(bidx, erbb2_amp[bidx], b, 'ERBB2-amp>=2 within breast')
        for b in passing_B]
df = pd.DataFrame(rows); df['q'] = bh(df['p'].values)
df['pass'] = ((df['dep_alt'] >= 5) & (df['mean_diff'] <= -0.20) &
              (df['OR'] >= 2.0) & (df['q'] < 0.05))
df.to_csv(ATLAS + 'deletion_T6_erbb2_amp_within_breast.csv', index=False)
print(df.to_string(index=False))
print('\n--- co-amplification: CN>=2 fraction of each passing B gene, '
      'ERBB2-amp lines vs rest ---')
for b in passing_B + ['EGFR']:
    v = cn_sub[b].values.astype(float)
    print(f'  {b:7s} CN>=2 in ERBB2-amp: {int(((v >= 2) & erbb2_amp).sum())}/'
          f'{int(erbb2_amp.sum())} ({((v >= 2) & erbb2_amp).sum()/erbb2_amp.sum()*100:.1f}%)'
          f' | in rest: {int(((v >= 2) & ~erbb2_amp).sum())}/'
          f'{int((~erbb2_amp).sum())} ({((v >= 2) & ~erbb2_amp).sum()/(~erbb2_amp).sum()*100:.1f}%)'
          f' | median CN in amp lines: {np.nanmedian(v[erbb2_amp]):.2f}')
# ERBB2-amp at the stricter >=4 cut (n=25): do the 6 still pass?
erbb2_amp4 = cn_sub['ERBB2'].values.astype(float) >= 4.0
rows = [test_on(allidx, erbb2_amp4, b, 'ERBB2-amp>=4 pan-cancer')
        for b in passing_B]
df = pd.DataFrame(rows); df['q'] = bh(df['p'].values)
df['pass'] = ((df['dep_alt'] >= 5) & (df['mean_diff'] <= -0.20) &
              (df['OR'] >= 2.0) & (df['q'] < 0.05))
df.to_csv(ATLAS + 'deletion_T6_erbb2_amp_ge4.csv', index=False)
print(df.to_string(index=False))

# --- 5. PTEN strict-cut sensitivity ---
pten_strict = cn_sub['PTEN'].values.astype(float) <= 0.25
print('\n--- PTEN-del<=0.25 lines:', int(pten_strict.sum()), '---')
rows = [test_on(allidx, pten_strict, b, 'PTEN-del<=0.25 (strict)')
        for b in ['EGLN1', 'DUSP4', 'FERMT2', 'ITGAV']]
df = pd.DataFrame(rows); df['q'] = bh(df['p'].values)
df['pass'] = ((df['dep_alt'] >= 5) & (df['mean_diff'] <= -0.20) &
              (df['OR'] >= 2.0) & (df['q'] < 0.05))
df.to_csv(ATLAS + 'deletion_T4_pten_strict.csv', index=False)
print(df.to_string(index=False))

# --- 6. MYC -> MYC row ---
t6m = pd.read_csv(ATLAS + 'deletion_T6_myc_amp_bset.csv')
print('\n--- MYC-amp -> MYC (self) ---')
print(t6m[t6m['B'] == 'MYC'].to_string(index=False))
t6e = pd.read_csv(ATLAS + 'deletion_T6_erbb2_amp_bset.csv')
print('--- ERBB2-amp -> EGFR (near-miss, fails mean-diff cut) ---')
print(t6e[t6e['B'] == 'EGFR'].to_string(index=False))
print('\nDONE 6b.')
