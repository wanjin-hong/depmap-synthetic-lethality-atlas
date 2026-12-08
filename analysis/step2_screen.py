"""Step 2 — Synthetic lethality screen (DepMap 24Q4, Chronos < -0.5, n = 1,178 lines).

Screens:
  S1 any-variant: A = genes mutated (any variant) in >=50/1,178 lines (2,062 genes)
  S2 truncating:  A = genes with VEP HIGH-impact variant in >=10/1,178 lines (2,216 genes)
  B (both): 269 recurrent dependency genes (union of the twenty top-20 lists,
            Ewing symbols normalised from "GENE (ENTREZ)") + 15 canonical SL
            effectors (PARP1, PARP2, ATR, PRMT5, MAT2A, ARID1B, SMARCA2, STAG1,
            POLQ, WRN, CHEK1, WEE1, CDK4, USP1, DNA2).
Test per (A,B): two-sided Fisher exact on B-dependent (Chronos < -0.5) in
A-altered vs A-WT lines; mean Chronos difference (alt minus WT).
Fisher computed only for directionally prefiltered pairs (OR>=1.5, dep_alt>=3,
mean_diff<=-0.15); BH FDR over m = ALL pairs in the screen, untested pairs p=1
(conservative). Pass: dep_alt>=5, mean_diff<=-0.25, OR>=2.0, FDR<0.05.
"""
from pathlib import Path as _P
_REPO = _P(__file__).resolve().parent.parent
ATLAS_DIR = str(_REPO / "data" / "derived") + "/"
EXT_DIR = str(_REPO / "data" / "external") + "/"
import json, re
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
import glob

BASE = ATLAS_DIR
chronos = np.load(BASE + 'chronos.npy').astype(np.float64)   # 1178 x 17916
genes = json.load(open(BASE + 'chronos_genes.json'))
model_ids = json.load(open(BASE + 'model_ids.json'))
gidx = {g: i for i, g in enumerate(genes)}
model = pd.read_csv(BASE + 'model_1178.csv', index_col=0).loc[model_ids]
lineage = model['OncotreePrimaryDisease'].values

# ---- B set ----
base = EXT_DIR + 'multi-cancer-selective-targets-20261120'
files = glob.glob(base + '/*/top20.csv') + [EXT_DIR + 'depmap-tnbc-top20.csv']
b269 = set()
for f in files:
    df = pd.read_csv(f)
    symcol = 'Symbol' if 'Symbol' in df.columns else 'Gene'
    for s in df[symcol].astype(str):
        b269.add(re.sub(r'\s*\(\d+\)$', '', s))
assert len(b269) == 269, len(b269)
EXTRA = ['PARP1', 'PARP2', 'ATR', 'PRMT5', 'MAT2A', 'ARID1B', 'SMARCA2', 'STAG1',
         'POLQ', 'WRN', 'CHEK1', 'WEE1', 'CDK4', 'USP1', 'DNA2']
bset = sorted(b269 | set(EXTRA))
missing_b = [b for b in bset if b not in gidx]
print('B set:', len(bset), '| in 269:', len(b269 & set(bset)), '| extra:', len(EXTRA),
      '| extra already in 269:', len(set(EXTRA) & b269), '| B missing from Chronos matrix:', missing_b)
bset = [b for b in bset if b in gidx]
B = chronos[:, [gidx[b] for b in bset]]            # 1178 x nB
D = (B < -0.5)                                     # dependency indicator
print('B in matrix:', len(bset), '| B-dependent fractions range:',
      round(float(D.mean(axis=0).min()), 3), '-', round(float(D.mean(axis=0).max()), 3))

# ---- A sets ----
z = np.load(BASE + 'mutation_matrices.npz')
any_genes = list(z['genes_any']); any_mat = z['any_mat'].astype(bool)   # 1178 x genes>=5
zh = np.load(BASE + 'mutation_high_matrix.npz')
high_genes = list(zh['genes']); high_mat = zh['mat'].astype(bool)
any_counts = pd.read_csv(BASE + 'mutation_anyvariant_counts.csv', index_col=0)['n_lines']
high_counts = pd.read_csv(BASE + 'mutation_high_counts.csv', index_col=0)['n_lines']
a1 = [g for g in any_genes if any_counts.get(g, 0) >= 50]
a2 = [g for g in high_genes if high_counts.get(g, 0) >= 10]
print('Screen1 A genes (>=50 any-variant):', len(a1))
print('Screen2 A genes (>=10 HIGH):', len(a2))
A1 = any_mat[:, [any_genes.index(g) for g in a1]]
A2 = high_mat[:, [high_genes.index(g) for g in a2]]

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

def run_screen(A, a_genes, label):
    nA = A.shape[1]
    n_alt = A.sum(axis=0).astype(int)                       # (nA,)
    a_dep = A.T @ D.astype(np.int64)                        # (nA, nB) dep & alt
    n_dep = D.sum(axis=0)                                   # (nB,)
    N = len(model_ids)
    # 2x2: a=a_dep, b=n_alt-a_dep, c=n_dep-a_dep, d=N-n_alt-n_dep+a_dep
    a = a_dep
    b = n_alt[:, None] - a_dep
    c = n_dep[None, :] - a_dep
    d = N - n_alt[:, None] - n_dep[None, :] + a_dep
    with np.errstate(divide='ignore', invalid='ignore'):
        OR = (a * d) / np.maximum(b * c, 1)
        OR[(b * c) == 0] = np.where((a * d)[(b * c) == 0] > 0, np.inf, 1.0)
    # mean Chronos difference: alt mean - WT mean per B
    alt_sum = A.T @ B                                       # (nA, nB)
    tot_sum = B.sum(axis=0)
    alt_mean = alt_sum / n_alt[:, None]
    wt_mean = (tot_sum[None, :] - alt_sum) / (N - n_alt)[:, None]
    meandiff = alt_mean - wt_mean
    dep_frac_alt = a / np.maximum(n_alt[:, None], 1)
    dep_frac_wt = c / np.maximum((N - n_alt)[:, None], 1)
    # prefilter for Fisher
    pre = (OR >= 1.5) & (a >= 3) & (meandiff <= -0.15)
    print(f'{label}: pairs={nA * len(bset):,} prefiltered for Fisher={int(pre.sum())}')
    pvals = np.ones((nA, len(bset)))
    ii, jj = np.where(pre)
    for i, j in zip(ii, jj):
        _, p = fisher_exact([[int(a[i, j]), int(b[i, j])], [int(c[i, j]), int(d[i, j])]])
        pvals[i, j] = p
    qvals = bh(pvals.ravel()).reshape(pvals.shape)
    rows = []
    for i, j in zip(ii, jj):
        rows.append(dict(A=a_genes[i], B=bset[j], n_alt=int(n_alt[i]),
                         dep_alt=int(a[i, j]), dep_frac_alt=round(float(dep_frac_alt[i, j]), 3),
                         dep_wt=int(c[i, j]), n_wt=int(N - n_alt[i]),
                         dep_frac_wt=round(float(dep_frac_wt[i, j]), 3),
                         mean_alt=round(float(alt_mean[i, j]), 3),
                         mean_wt=round(float(wt_mean[i, j]), 3),
                         mean_diff=round(float(meandiff[i, j]), 3),
                         OR=round(float(OR[i, j]), 2) if np.isfinite(OR[i, j]) else float('inf'),
                         p=float(pvals[i, j]), q=float(qvals[i, j])))
    df = pd.DataFrame(rows).sort_values('q').reset_index(drop=True)
    df.to_csv(BASE + f'screen_{label}_prefiltered.csv', index=False)
    np.savez_compressed(BASE + f'screen_{label}_full.npz', A=np.array(a_genes), B=np.array(bset),
                        n_alt=n_alt, a_dep=a_dep, OR=OR, meandiff=meandiff,
                        pvals=pvals, qvals=qvals)
    passed = df[(df['dep_alt'] >= 5) & (df['mean_diff'] <= -0.25) & (df['OR'] >= 2.0) & (df['q'] < 0.05)]
    print(f'{label}: nominal p<0.05: {int((df["p"] < 0.05).sum())} | PASSING (dep>=5, diff<=-0.25, OR>=2, FDR<0.05): {len(passed)}')
    return df, passed

df1, pass1 = run_screen(A1, a1, 'S1_anyvariant')
df2, pass2 = run_screen(A2, a2, 'S2_truncating')
print('\n--- S1 top 15 by q ---')
print(df1.head(15).to_string(index=False))
print('\n--- S2 top 15 by q ---')
print(df2.head(15).to_string(index=False))
pass1.to_csv(BASE + 'screen_S1_passing.csv', index=False)
pass2.to_csv(BASE + 'screen_S2_passing.csv', index=False)
json.dump({'B269': sorted(b269), 'Bset': bset, 'EXTRA': EXTRA,
           'S1_A': a1, 'S2_A': a2}, open(BASE + 'screen_sets.json', 'w'))
