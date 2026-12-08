#!/usr/bin/env python3
"""Step 6c — PTEN strict-cut full B-set screen + MYC self-test (29 Nov 2026).

The strict PTEN cut (CN <= 0.25, n = 17) strengthened EGLN1/FERMT2 when
only 4 near-miss genes were re-tested in step 6b. That is selective
re-testing: the honest check is the FULL 281-gene screen at the strict
cut, with the same prefilter and BH-over-281 discipline as T4. If EGLN1
passes there, it is a genuine (small-n) passing pair at the strict
definition; if not, the 6b result was a multiple-testing artefact of
re-testing only the winners.

Also: MYC is not in the 281-gene B set, so MYC-amp -> MYC self-dependency
was never tested in T6. Test it directly (expectation: MYC is 94.8%
dependent genome-wide, so the test is likely uninformative — state it).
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

chronos = np.load(ATLAS + 'chronos.npy').astype(np.float64)
cgenes = json.load(open(ATLAS + 'chronos_genes.json'))
gidx = {g: i for i, g in enumerate(cgenes)}
model_ids = json.load(open(ATLAS + 'model_ids.json'))
bset = json.load(open(ATLAS + 'screen_sets.json'))['Bset']

hdr = pd.read_csv(CNF, nrows=0)
colmap = {c.split(' (')[0]: c for c in hdr.columns if ' (' in c}
cn = pd.read_csv(CNF, usecols=['Unnamed: 0', colmap['PTEN'], colmap['MYC']])
cn = cn.rename(columns={'Unnamed: 0': 'ModelID'}).set_index('ModelID')
cn.columns = [c.split(' (')[0] for c in cn.columns]
common = [m for m in model_ids if m in cn.index]
cidx = np.array([model_ids.index(m) for m in common])
N = len(common)
print('overlap n =', N)

def bh(pvals):
    p = np.asarray(pvals, dtype=float); m = len(p)
    order = np.argsort(p); ranked = p[order]
    q = ranked * m / (np.arange(m) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m); out[order] = np.minimum(q, 1.0)
    return out

# --- PTEN strict (<=0.25) full B-set screen, T4 discipline ---
pten_strict = cn.loc[common, 'PTEN'].values.astype(float) <= 0.25
print('PTEN-del<=0.25 lines:', int(pten_strict.sum()))
Bmat = chronos[cidx][:, [gidx[b] for b in bset]]
D = (Bmat < -0.5)
n_alt = int(pten_strict.sum())
a_dep = (D & pten_strict[:, None]).sum(axis=0)
n_dep = D.sum(axis=0)
a = a_dep; b_ = n_alt - a_dep; c_ = n_dep - a_dep
d_ = N - n_alt - n_dep + a_dep
with np.errstate(divide='ignore', invalid='ignore'):
    OR = (a * d_) / np.maximum(b_ * c_, 1)
    OR[(b_ * c_) == 0] = np.where((a * d_)[(b_ * c_) == 0] > 0, np.inf, 1.0)
alt_mean = np.nanmean(np.where(pten_strict[:, None], Bmat, np.nan), axis=0)
wt_mean = np.nanmean(np.where((~pten_strict)[:, None], Bmat, np.nan), axis=0)
meandiff = alt_mean - wt_mean
pre = (OR >= 1.5) & (a >= 3) & (meandiff <= -0.15)
print('prefiltered for Fisher:', int(pre.sum()), 'of 281')
pvals = np.ones(len(bset))
for j in np.where(pre)[0]:
    _, pvals[j] = fisher_exact([[int(a[j]), int(b_[j])],
                                [int(c_[j]), int(d_[j])]])
qvals = bh(pvals)
df = pd.DataFrame(dict(A='PTEN-del<=0.25 (strict)', B=bset, n_alt=n_alt,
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
df.to_csv(ATLAS + 'deletion_T4_pten_strict_bset.csv', index=False)
print('nominal p<0.05:', int((df['p'] < 0.05).sum()),
      '| PASSING (full-281 BH):', int(df['pass'].sum()))
print(df.head(12).to_string(index=False))

# --- MYC-amp -> MYC self ---
myc_amp = cn.loc[common, 'MYC'].values.astype(float) >= 2.0
bv = chronos[cidx, gidx['MYC']]
dep = bv < -0.5
a = int((dep & myc_amp).sum()); bb = int(((~dep) & myc_amp).sum())
c = int((dep & ~myc_amp).sum()); d = int(((~dep) & ~myc_amp).sum())
orr = (a * d) / (bb * c) if bb * c else (float('inf') if a * d else 1.0)
_, p = fisher_exact([[a, bb], [c, d]])
print(f'\nMYC-amp>=2 -> MYC self: n_alt={a + bb} dep {a}/{a + bb} '
      f'({a / (a + bb) * 100:.1f}%) vs WT {c}/{c + d} ({c / (c + d) * 100:.1f}%) | '
      f'mean {bv[myc_amp].mean():.3f} vs {bv[~myc_amp].mean():.3f} '
      f'(diff {bv[myc_amp].mean() - bv[~myc_amp].mean():.3f}) | OR {orr:.2f} | p {p:.4g}')
print(f'MYC genome-wide dependency: {int(dep.sum())}/{N} = {dep.mean() * 100:.1f}%')
pd.DataFrame([dict(A='MYC-amp>=2.0', B='MYC (self; not in B set)', n_alt=a + bb,
                   dep_alt=a, dep_frac_alt=round(a / (a + bb), 4), n_wt=c + d,
                   dep_wt=c, dep_frac_wt=round(c / (c + d), 4),
                   mean_alt=round(float(bv[myc_amp].mean()), 3),
                   mean_wt=round(float(bv[~myc_amp].mean()), 3),
                   mean_diff=round(float(bv[myc_amp].mean() - bv[~myc_amp].mean()), 3),
                   OR=round(float(orr), 2), p=float(p), q=np.nan, **{'pass': False})]
             ).to_csv(ATLAS + 'deletion_T6_myc_self.csv', index=False)
print('DONE 6c.')
