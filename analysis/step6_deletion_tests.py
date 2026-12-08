#!/usr/bin/env python3
"""Step 6 — Deletion / amplification tests for the synthetic-lethality atlas
(29 Nov 2026). Unblocks the atlas's "copy-number failure" gap.

Release / definition / denominator (same as the atlas):
  DepMap Public 24Q4, CRISPR Chronos gene effect, dependent = Chronos < -0.5.
  Copy number: DepMap 24Q4 OmicsCNGene.csv (Figshare file 51065324).
  CN denominator n = 1,174 (lines with CN data among the atlas's 1,178);
  every test below is computed on the CN-overlap lines only, and the
  denominator is stated per test. "WT" for a CN test = lines with CN data
  that are NOT in the altered class (deep-deleted / amplified) — i.e. WT
  includes shallow loss / neutral / gain lines unless stated otherwise.

Scale (verified from the data in this script, NOT assumed):
  OmicsCNGene values are LINEAR relative copy number (diploid ~1.0), not
  log2. Evidence: no negative values; per-gene medians ~1.0; homozygous
  CDKN2A-deleted lines sit near 0. Thresholds are therefore stated in
  linear units with their log2 equivalents:
    deep deletion  CN <= 0.5   (log2 relative CN <= -1)
    amplification  CN >= 2.0   (log2 relative CN >= +1)
  A stricter homozygous-depth cut CN <= 0.25 (log2 <= -2) is reported as a
  sensitivity check for the two headline tests (MTAP, CDKN2A->EGFR).

Statistics per (A,B) — same discipline as the atlas:
  two-sided Fisher exact on B-dependent (Chronos < -0.5) in A-altered vs
  A-WT lines; mean Chronos difference (alt minus WT); OR = (a*d)/(b*c)
  (inf if b*c == 0 and a*d > 0; 1.0 if a*d == 0 too — the atlas convention).
  Pass filter: dep_alt >= 5, mean diff <= -0.20, OR >= 2, BH FDR < 0.05.
  BH is over the pairs tested in each test family (family sizes stated
  per test). Small pre-specified families: Fisher computed for every pair.
  Large families (PTEN, ERBB2, MYC vs the 281-gene B set): Fisher computed
  only for directionally prefiltered pairs (OR >= 1.5, dep_alt >= 3,
  mean diff <= -0.15), untested pairs assigned p = 1, BH over m = 281 —
  the atlas's conservative convention.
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

DEL = 0.5    # deep deletion, linear relative CN (log2 <= -1)
DEL_STRICT = 0.25  # homozygous-depth sensitivity cut (log2 <= -2)
AMP = 2.0    # amplification, linear relative CN (log2 >= +1)

# ---------------------------------------------------------------- loads
chronos = np.load(ATLAS + 'chronos.npy').astype(np.float64)  # 1178 x 17916
cgenes = json.load(open(ATLAS + 'chronos_genes.json'))
gidx = {g: i for i, g in enumerate(cgenes)}
model_ids = json.load(open(ATLAS + 'model_ids.json'))
model = pd.read_csv(ATLAS + 'model_1178.csv', index_col=0).loc[model_ids]
disease = model['OncotreePrimaryDisease'].values
bset = json.load(open(ATLAS + 'screen_sets.json'))['Bset']  # 281 genes
print('Chronos:', chronos.shape, '| B set:', len(bset),
      '| B genes missing from Chronos matrix:',
      [b for b in bset if b not in gidx])

CN_GENES = ['MTAP', 'CDKN2A', 'CDKN2B', 'NF2', 'PTEN', 'BRCA1', 'BRCA2',
            'ERBB2', 'MYC']
hdr = pd.read_csv(CNF, nrows=0)
colmap = {c.split(' (')[0]: c for c in hdr.columns if ' (' in c}
missing_cn = [g for g in CN_GENES if g not in colmap]
print('CN file columns:', len(hdr.columns), '| CN genes missing:', missing_cn)
assert not missing_cn
cn = pd.read_csv(CNF, usecols=['Unnamed: 0'] +
                 [colmap[g] for g in CN_GENES])
cn = cn.rename(columns={'Unnamed: 0': 'ModelID'})
print('CN rows read:', len(cn), '| dup ModelIDs:',
      int(cn['ModelID'].duplicated().sum()), '| NaNs total:',
      int(cn.isna().sum().sum()))
print('CN last row ModelID:', cn['ModelID'].iloc[-1],
      '| last-row NaNs:', int(cn.iloc[-1].isna().sum()),
      '| last-row MTAP/CDKN2A:', cn.iloc[-1]['MTAP (4507)'],
      cn.iloc[-1]['CDKN2A (1029)'])
cn = cn.set_index('ModelID')
cn.columns = [c.split(' (')[0] for c in cn.columns]

# ---- scale diagnostics: per-gene + a 60-column evenly spaced sample ----
print('\n--- CN scale diagnostics (linear relative CN claimed) ---')
sample_cols = list(hdr.columns[1::len(hdr.columns) // 60][:60])
sdf = pd.read_csv(CNF, usecols=['Unnamed: 0'] + sample_cols)
svals = sdf.iloc[:, 1:].to_numpy(dtype=float)
print(f'sample: {svals.shape[1]} evenly spaced gene columns x {svals.shape[0]} lines; '
      f'global min={np.nanmin(svals):.4f} median={np.nanmedian(svals):.4f} '
      f'max={np.nanmax(svals):.2f} n_negative={int((svals < 0).sum())} '
      f'n_NaN={int(np.isnan(svals).sum())}')
for g in CN_GENES:
    v = cn[g].dropna()
    print(f'  {g:7s} n={len(v)} min={v.min():.3f} q01={v.quantile(.01):.3f} '
          f'median={v.median():.3f} q99={v.quantile(.99):.3f} max={v.max():.2f} '
          f'neg={(v < 0).sum()} <=0.25={(v <= 0.25).sum()} <=0.5={(v <= 0.5).sum()} '
          f'>=2={(v >= 2).sum()}')

# ---- overlap with the atlas's 1,178 lines ----
common = [m for m in model_ids if m in cn.index]
missing_lines = sorted(set(model_ids) - set(cn.index))
print('\nCN overlap with 1,178 atlas lines:', len(common),
      '| missing:', missing_lines)
cidx = np.array([model_ids.index(m) for m in common])
cn_sub = cn.loc[common]  # 1174 x genes, in atlas order
dis_sub = disease[cidx]
N = len(common)
assert N == 1174, N

# ---- per-gene class counts (bins) ----
bins = [(-np.inf, 0.25, '<=0.25 homozygous-depth'),
        ((0.25, 0.5), None, None)]
def class_counts(g):
    v = cn_sub[g].values.astype(float)
    return {
        '<=0.25 (hom-depth)': int((v <= 0.25).sum()),
        '0.25-0.5 (deep del)': int(((v > 0.25) & (v <= 0.5)).sum()),
        'deep del <=0.5': int((v <= 0.5).sum()),
        '0.5-0.8 (shallow loss)': int(((v > 0.5) & (v <= 0.8)).sum()),
        '0.8-1.25 (neutral)': int(((v > 0.8) & (v <= 1.25)).sum()),
        '1.25-2 (gain)': int(((v > 1.25) & (v < 2)).sum()),
        '>=2 (amplified)': int((v >= 2).sum()),
        '>=4 (high amp)': int((v >= 4).sum()),
    }
cc = pd.DataFrame({g: class_counts(g) for g in CN_GENES}).T
cc.index.name = 'gene'
cc.to_csv(ATLAS + 'deletion_cn_class_counts.csv')
print('\n--- CN class counts (n = 1,174) ---')
print(cc.to_string())

# genome-wide dependency fractions on both denominators (atlas comparison)
for b in ['PRMT5', 'MAT2A']:
    d_all = (chronos[:, gidx[b]] < -0.5)
    d_cn = d_all[cidx]
    print(f'{b}: dependent {int(d_all.sum())}/1178 = {d_all.mean()*100:.1f}% '
          f'(atlas: PRMT5 94.1% / MAT2A 98.7%) | on CN-overlap '
          f'{int(d_cn.sum())}/1174 = {d_cn.mean()*100:.1f}%')

# ---------------------------------------------------------------- helpers
def bh(pvals):
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * m / (np.arange(m) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(q, 1.0)
    return out

def one_test(alt, b, label=''):
    """alt: bool mask over the CN-overlap lines. Returns dict of stats."""
    bv = chronos[cidx, gidx[b]]
    dep = bv < -0.5
    a = int((dep & alt).sum()); bb = int(((~dep) & alt).sum())
    c = int((dep & ~alt).sum()); d = int(((~dep) & ~alt).sum())
    n_alt = a + bb; n_wt = c + d
    assert n_alt + n_wt == N
    orr = (a * d) / (bb * c) if bb * c else (float('inf') if a * d else 1.0)
    _, p = fisher_exact([[a, bb], [c, d]])
    ma = float(bv[alt].mean()) if n_alt else float('nan')
    mw = float(bv[~alt].mean()) if n_wt else float('nan')
    return dict(A=label, B=b, n_alt=n_alt, dep_alt=a,
                dep_frac_alt=round(a / n_alt, 4) if n_alt else np.nan,
                n_wt=n_wt, dep_wt=c,
                dep_frac_wt=round(c / n_wt, 4) if n_wt else np.nan,
                mean_alt=round(ma, 3), mean_wt=round(mw, 3),
                mean_diff=round(ma - mw, 3),
                OR=(round(float(orr), 2) if np.isfinite(orr) else float('inf')),
                p=float(p))

def finish(rows, family_m, fname, bh_idx=None):
    """BH over bh_idx rows (the pre-specified family); other rows are
    supplementary and get q = NaN. bh_idx=None means BH over all rows."""
    df = pd.DataFrame(rows)
    df['q'] = np.nan
    idx = list(range(len(df))) if bh_idx is None else list(bh_idx)
    if idx:
        df.loc[idx, 'q'] = bh(df.loc[idx, 'p'].values)
    df['pass'] = ((df['dep_alt'] >= 5) & (df['mean_diff'] <= -0.20) &
                  (df['OR'] >= 2.0) & (df['q'] < 0.05))
    df = df.sort_values('p').reset_index(drop=True)
    df.to_csv(ATLAS + fname, index=False)
    print(f'\n--- {fname} (BH family m = {family_m}) ---')
    print(df.to_string(index=False))
    print('PASSING:', int(df['pass'].sum()))
    return df

def cn_mask(gene, kind):
    v = cn_sub[gene].values.astype(float)
    if kind == 'del':
        return v <= DEL
    if kind == 'del_strict':
        return v <= DEL_STRICT
    if kind == 'amp':
        return v >= AMP
    raise ValueError(kind)

# ================================================================ T1 MTAP
print('\n================ T1: MTAP deletion -> PRMT5 / MAT2A ================')
mtap_del = cn_mask('MTAP', 'del')
cdkn2a_del = cn_mask('CDKN2A', 'del')
print('MTAP-del lines:', int(mtap_del.sum()), '| CDKN2A-del lines:',
      int(cdkn2a_del.sum()))
print('9p21 cross-tab (rows MTAP-del?, cols CDKN2A-del?):')
ct = pd.crosstab(mtap_del, cdkn2a_del)
print(ct.to_string())
print(f'  MTAP-del & CDKN2A-del: {int((mtap_del & cdkn2a_del).sum())} / '
      f'{int(mtap_del.sum())} MTAP-del lines '
      f'({(mtap_del & cdkn2a_del).sum()/max(mtap_del.sum(),1)*100:.1f}% co-deleted)')
print(f'  CDKN2A-del & MTAP-del: {int((mtap_del & cdkn2a_del).sum())} / '
      f'{int(cdkn2a_del.sum())} CDKN2A-del lines')
print(f'  MTAP-del only (CDKN2A not del): {int((mtap_del & ~cdkn2a_del).sum())}')
print(f'  CDKN2A-del only (MTAP not del): {int((~mtap_del & cdkn2a_del).sum())}')
cdkn2b_del = cn_mask('CDKN2B', 'del')
print(f'  CDKN2B-del lines: {int(cdkn2b_del.sum())}; MTAP-del & CDKN2B-del: '
      f'{int((mtap_del & cdkn2b_del).sum())}')
rows = [one_test(mtap_del, b, 'MTAP-del<=0.5') for b in ['PRMT5', 'MAT2A']]
# CDKN2A-del as comparator (is any effect MTAP-specific or a 9p21 block?)
rows += [one_test(cdkn2a_del, b, 'CDKN2A-del<=0.5 (comparator)')
         for b in ['PRMT5', 'MAT2A']]
# MTAP effect with CDKN2A held constant: stratify
for strat_name, strat in [('CDKN2A-del stratum', cdkn2a_del),
                          ('CDKN2A-not-del stratum', ~cdkn2a_del)]:
    sub_alt = mtap_del & strat
    # test within stratum: restrict lines to the stratum
    idx = np.where(strat)[0]
    for b in ['PRMT5', 'MAT2A']:
        bv = chronos[cidx[idx], gidx[b]]
        dep = bv < -0.5
        alt_s = mtap_del[idx]
        a = int((dep & alt_s).sum()); bb = int(((~dep) & alt_s).sum())
        c = int((dep & ~alt_s).sum()); d = int(((~dep) & ~alt_s).sum())
        n_alt, n_wt = a + bb, c + d
        orr = (a * d) / (bb * c) if bb * c else (float('inf') if a * d else 1.0)
        _, p = fisher_exact([[a, bb], [c, d]])
        ma = float(bv[alt_s].mean()) if n_alt else float('nan')
        mw = float(bv[~alt_s].mean()) if n_wt else float('nan')
        rows.append(dict(A=f'MTAP-del within {strat_name}', B=b, n_alt=n_alt,
                         dep_alt=a, dep_frac_alt=round(a / n_alt, 4) if n_alt else np.nan,
                         n_wt=n_wt, dep_wt=c,
                         dep_frac_wt=round(c / n_wt, 4) if n_wt else np.nan,
                         mean_alt=round(ma, 3), mean_wt=round(mw, 3),
                         mean_diff=round(ma - mw, 3),
                         OR=(round(float(orr), 2) if np.isfinite(orr) else float('inf')),
                         p=float(p)))
# strict homozygous-depth sensitivity for the headline pair
rows += [one_test(cn_mask('MTAP', 'del_strict'), b,
                  'MTAP-del<=0.25 (strict)') for b in ['PRMT5', 'MAT2A']]
t1 = finish(rows, family_m=2, fname='deletion_T1_mtap.csv', bh_idx=[0, 1])
print('NOTE: T1 BH family is the 2 pre-specified MTAP tests (rows 0-1); '
      'stratified, comparator and strict-cut rows are supplementary '
      '(q = NaN, raw p only).')

# ================================================================ T2 NF2
print('\n================ T2: NF2 deletion -> TEAD axis ================')
nf2_del = cn_mask('NF2', 'del')
print('NF2-del lines (CN<=0.5):', int(nf2_del.sum()),
      '| NF2-del<=0.25:', int(cn_mask("NF2", "del_strict").sum()))
TEAD = ['TEAD1', 'TEAD2', 'TEAD3', 'TEAD4', 'YAP1', 'WWTR1']
rows = [one_test(nf2_del, b, 'NF2-del<=0.5 pan-cancer') for b in TEAD]
t2_pan = finish(rows, family_m=6, fname='deletion_T2_nf2_pancancer.csv')
# mesothelioma subset (exact 21-line set from the atlas)
meso = json.load(open(ATLAS + 'meso_nf2_control.json'))['meso_lines']
meso_cn = [m for m in meso if m in cn.index]
print('Mesothelioma lines with CN data:', len(meso_cn), 'of 21;',
      'missing:', sorted(set(meso) - set(cn.index)))
midx = np.array([common.index(m) for m in meso_cn])
rows_m = []
for b in TEAD:
    bv = chronos[cidx[midx], gidx[b]]
    dep = bv < -0.5
    alt_s = nf2_del[midx]
    a = int((dep & alt_s).sum()); bb = int(((~dep) & alt_s).sum())
    c = int((dep & ~alt_s).sum()); d = int(((~dep) & ~alt_s).sum())
    n_alt, n_wt = a + bb, c + d
    orr = (a * d) / (bb * c) if bb * c else (float('inf') if a * d else 1.0)
    _, p = fisher_exact([[a, bb], [c, d]])
    ma = float(bv[alt_s].mean()) if n_alt else float('nan')
    mw = float(bv[~alt_s].mean()) if n_wt else float('nan')
    rows_m.append(dict(A='NF2-del<=0.5 mesothelioma', B=b, n_alt=n_alt,
                       dep_alt=a, dep_frac_alt=round(a / n_alt, 4) if n_alt else np.nan,
                       n_wt=n_wt, dep_wt=c,
                       dep_frac_wt=round(c / n_wt, 4) if n_wt else np.nan,
                       mean_alt=round(ma, 3), mean_wt=round(mw, 3),
                       mean_diff=round(ma - mw, 3),
                       OR=(round(float(orr), 2) if np.isfinite(orr) else float('inf')),
                       p=float(p)))
t2_meso = finish(rows_m, family_m=6, fname='deletion_T2_nf2_mesothelioma.csv')
# NF2-del lines: how many are also NF2 sequence-LoF (mutation file)?
zh = np.load(ATLAS + 'mutation_high_matrix.npz')
high_genes = list(zh['genes']); high_mat = zh['mat'].astype(bool)
nf2_hi = high_mat[cidx, high_genes.index('NF2')]
print(f'NF2-del lines with a truncating NF2 sequence variant: '
      f'{int((nf2_del & nf2_hi).sum())}/{int(nf2_del.sum())}; '
      f'NF2-HIGH lines that are NF2-del: {int((nf2_del & nf2_hi).sum())}/'
      f'{int(nf2_hi.sum())}')

# ================================================================ T3 CDKN2A
print('\n================ T3: CDKN2A deletion -> CDK4 / CDK6 / EGFR ================')
rows = [one_test(cdkn2a_del, b, 'CDKN2A-del<=0.5 pan-cancer')
        for b in ['CDK4', 'CDK6', 'EGFR']]
hnsc = dis_sub == 'Head and Neck Squamous Cell Carcinoma'
print('HNSC lines with CN data:', int(hnsc.sum()), '| CDKN2A-del within HNSC:',
      int((cdkn2a_del & hnsc).sum()))
for b in ['EGFR', 'CDK4', 'CDK6']:
    idx = np.where(hnsc)[0]
    bv = chronos[cidx[idx], gidx[b]]
    dep = bv < -0.5
    alt_s = cdkn2a_del[idx]
    a = int((dep & alt_s).sum()); bb = int(((~dep) & alt_s).sum())
    c = int((dep & ~alt_s).sum()); d = int(((~dep) & ~alt_s).sum())
    n_alt, n_wt = a + bb, c + d
    orr = (a * d) / (bb * c) if bb * c else (float('inf') if a * d else 1.0)
    _, p = fisher_exact([[a, bb], [c, d]])
    ma = float(bv[alt_s].mean()) if n_alt else float('nan')
    mw = float(bv[~alt_s].mean()) if n_wt else float('nan')
    rows.append(dict(A='CDKN2A-del<=0.5 within HNSC', B=b, n_alt=n_alt,
                     dep_alt=a, dep_frac_alt=round(a / n_alt, 4) if n_alt else np.nan,
                     n_wt=n_wt, dep_wt=c,
                     dep_frac_wt=round(c / n_wt, 4) if n_wt else np.nan,
                     mean_alt=round(ma, 3), mean_wt=round(mw, 3),
                     mean_diff=round(ma - mw, 3),
                     OR=(round(float(orr), 2) if np.isfinite(orr) else float('inf')),
                     p=float(p)))
t3 = finish(rows, family_m=4, fname='deletion_T3_cdkn2a.csv', bh_idx=[0, 1, 2, 3])
print('NOTE: T3 BH family m=4 = 3 pan-cancer tests + within-HNSC EGFR '
      '(rows 0-3, the pre-specified tests); within-HNSC CDK4/CDK6 are extra '
      'rows (q = NaN, raw p only).')
# strict-cut sensitivity for the D1 candidate
rows_s = [one_test(cn_mask('CDKN2A', 'del_strict'), b,
                   'CDKN2A-del<=0.25 (strict) pan-cancer')
          for b in ['CDK4', 'CDK6', 'EGFR']]
df_s = pd.DataFrame(rows_s)
df_s['q'] = bh(df_s['p'].values)
df_s['pass'] = ((df_s['dep_alt'] >= 5) & (df_s['mean_diff'] <= -0.20) &
                (df_s['OR'] >= 2.0) & (df_s['q'] < 0.05))
df_s.to_csv(ATLAS + 'deletion_T3_cdkn2a_strict.csv', index=False)
print(df_s.to_string(index=False))

# ================================================================ T4 PTEN
print('\n================ T4: PTEN deletion -> B set (281 genes) ================')
pten_del = cn_mask('PTEN', 'del')
print('PTEN-del lines:', int(pten_del.sum()))
Bmat = chronos[cidx][:, [gidx[b] for b in bset]]
D = (Bmat < -0.5)
n_alt = int(pten_del.sum())
a_dep = (D & pten_del[:, None]).sum(axis=0)
n_dep = D.sum(axis=0)
a = a_dep; b_ = n_alt - a_dep; c_ = n_dep - a_dep
d_ = N - n_alt - n_dep + a_dep
with np.errstate(divide='ignore', invalid='ignore'):
    OR = (a * d_) / np.maximum(b_ * c_, 1)
    OR[(b_ * c_) == 0] = np.where((a * d_)[(b_ * c_) == 0] > 0, np.inf, 1.0)
alt_mean = Bmat[pten_del].mean(axis=0)
wt_mean = Bmat[~pten_del].mean(axis=0)
meandiff = alt_mean - wt_mean
pre = (OR >= 1.5) & (a >= 3) & (meandiff <= -0.15)
print('prefiltered for Fisher:', int(pre.sum()), 'of 281')
pvals = np.ones(len(bset))
for j in np.where(pre)[0]:
    _, pvals[j] = fisher_exact([[int(a[j]), int(b_[j])],
                                [int(c_[j]), int(d_[j])]])
qvals = bh(pvals)
t4 = pd.DataFrame(dict(A='PTEN-del<=0.5', B=bset, n_alt=n_alt, dep_alt=a.astype(int),
                       dep_frac_alt=np.round(a / n_alt, 4),
                       n_wt=N - n_alt, dep_wt=c_.astype(int),
                       dep_frac_wt=np.round(c_ / (N - n_alt), 4),
                       mean_alt=np.round(alt_mean, 3), mean_wt=np.round(wt_mean, 3),
                       mean_diff=np.round(meandiff, 3),
                       OR=np.where(np.isfinite(OR), np.round(OR, 2), np.inf),
                       p=pvals, q=qvals))
t4['pass'] = ((t4['dep_alt'] >= 5) & (t4['mean_diff'] <= -0.20) &
              (t4['OR'] >= 2.0) & (t4['q'] < 0.05))
t4 = t4.sort_values('p').reset_index(drop=True)
t4.to_csv(ATLAS + 'deletion_T4_pten_bset.csv', index=False)
print('nominal p<0.05:', int((t4['p'] < 0.05).sum()), '| PASSING:',
      int(t4['pass'].sum()))
print(t4.head(15).to_string(index=False))

# ================================================================ T5 BRCA
print('\n================ T5: BRCA1/2 deep deletion -> PARP1 / PARP2 ================')
rows = []
for g in ['BRCA1', 'BRCA2']:
    alt = cn_mask(g, 'del')
    print(f'{g}-del lines: {int(alt.sum())} | {g}-del<=0.25: '
          f'{int(cn_mask(g, "del_strict").sum())}')
    for b in ['PARP1', 'PARP2']:
        rows.append(one_test(alt, b, f'{g}-del<=0.5'))
t5 = finish(rows, family_m=4, fname='deletion_T5_brca.csv')
# combined BRCA1-or-BRCA2 deletion (supplementary)
alt_both = cn_mask('BRCA1', 'del') | cn_mask('BRCA2', 'del')
print('BRCA1-or-BRCA2-del lines:', int(alt_both.sum()))
rows_b = [one_test(alt_both, b, 'BRCA1/2-del<=0.5 (either)') for b in ['PARP1', 'PARP2']]
df_b = pd.DataFrame(rows_b)
df_b['q'] = bh(df_b['p'].values)
df_b['pass'] = ((df_b['dep_alt'] >= 5) & (df_b['mean_diff'] <= -0.20) &
                (df_b['OR'] >= 2.0) & (df_b['q'] < 0.05))
df_b.to_csv(ATLAS + 'deletion_T5_brca_combined.csv', index=False)
print(df_b.to_string(index=False))

# ================================================================ T6 amplifications
print('\n================ T6: ERBB2 / MYC amplification -> B set ================')
def run_amp(gene, fname):
    alt = cn_mask(gene, 'amp')
    print(f'{gene}-amp lines (>=2.0): {int(alt.sum())} | >=4: '
          f'{int((cn_sub[gene].values >= 4).sum())}')
    n_alt = int(alt.sum())
    a_dep = (D & alt[:, None]).sum(axis=0)
    n_dep = D.sum(axis=0)
    a = a_dep; b_ = n_alt - a_dep; c_ = n_dep - a_dep
    d_ = N - n_alt - n_dep + a_dep
    with np.errstate(divide='ignore', invalid='ignore'):
        OR = (a * d_) / np.maximum(b_ * c_, 1)
        OR[(b_ * c_) == 0] = np.where((a * d_)[(b_ * c_) == 0] > 0, np.inf, 1.0)
    alt_mean = Bmat[alt].mean(axis=0)
    wt_mean = Bmat[~alt].mean(axis=0)
    meandiff = alt_mean - wt_mean
    pre = (OR >= 1.5) & (a >= 3) & (meandiff <= -0.15)
    print(f'  prefiltered for Fisher: {int(pre.sum())} of 281')
    pvals = np.ones(len(bset))
    for j in np.where(pre)[0]:
        _, pvals[j] = fisher_exact([[int(a[j]), int(b_[j])],
                                    [int(c_[j]), int(d_[j])]])
    qvals = bh(pvals)
    df = pd.DataFrame(dict(A=f'{gene}-amp>=2.0', B=bset, n_alt=n_alt,
                           dep_alt=a.astype(int),
                           dep_frac_alt=np.round(a / n_alt, 4),
                           n_wt=N - n_alt, dep_wt=c_.astype(int),
                           dep_frac_wt=np.round(c_ / (N - n_alt), 4),
                           mean_alt=np.round(alt_mean, 3),
                           mean_wt=np.round(wt_mean, 3),
                           mean_diff=np.round(meandiff, 3),
                           OR=np.where(np.isfinite(OR), np.round(OR, 2), np.inf),
                           p=pvals, q=qvals))
    df['pass'] = ((df['dep_alt'] >= 5) & (df['mean_diff'] <= -0.20) &
                  (df['OR'] >= 2.0) & (df['q'] < 0.05))
    df = df.sort_values('p').reset_index(drop=True)
    df.to_csv(ATLAS + fname, index=False)
    print(f'  nominal p<0.05: {int((df["p"] < 0.05).sum())} | PASSING: '
          f'{int(df["pass"].sum())}')
    print(df.head(12).to_string(index=False))
    return df

t6_e = run_amp('ERBB2', 'deletion_T6_erbb2_amp_bset.csv')
t6_m = run_amp('MYC', 'deletion_T6_myc_amp_bset.csv')

print('\nDONE. Files written to', ATLAS)
