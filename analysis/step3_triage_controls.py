"""Step 3 — Triage passing pairs: lineage confounding, MSI-proxy collapse,
pan-essential B exclusion, same-gene addiction exclusion; pre-specified
controls; MSI -> WRN single test; per-cancer recurrence for finalists."""
from pathlib import Path as _P
_REPO = _P(__file__).resolve().parent.parent
ATLAS_DIR = str(_REPO / "data" / "derived") + "/"
EXT_DIR = str(_REPO / "data" / "external") + "/"
import json
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

BASE = ATLAS_DIR
chronos = np.load(BASE + 'chronos.npy').astype(np.float64)
genes = json.load(open(BASE + 'chronos_genes.json'))
model_ids = json.load(open(BASE + 'model_ids.json'))
gidx = {g: i for i, g in enumerate(genes)}
model = pd.read_csv(BASE + 'model_1178.csv', index_col=0).loc[model_ids]
lineage = model['OncotreePrimaryDisease'].values
N = len(model_ids)

z = np.load(BASE + 'mutation_matrices.npz')
any_genes = list(z['genes_any']); any_mat = z['any_mat'].astype(bool)
zh = np.load(BASE + 'mutation_high_matrix.npz')
high_genes = list(zh['genes']); high_mat = zh['mat'].astype(bool)
any_idx = {g: i for i, g in enumerate(any_genes)}
high_idx = {g: i for i, g in enumerate(high_genes)}

def alt_vec(gene, kind):
    """kind: 'any' or 'high'"""
    if kind == 'any':
        return any_mat[:, any_idx[gene]] if gene in any_idx else np.zeros(N, bool)
    return high_mat[:, high_idx[gene]] if gene in high_idx else np.zeros(N, bool)

def pair_stats(alt, b_gene):
    bv = chronos[:, gidx[b_gene]]
    dep = bv < -0.5
    a = int((alt & dep).sum()); b = int((alt & ~dep).sum())
    c = int(((~alt) & dep).sum()); d = int(((~alt) & ~dep).sum())
    or_, p = fisher_exact([[a, b], [c, d]])
    return dict(n_alt=int(alt.sum()), dep_alt=a, dep_frac_alt=round(a / max(alt.sum(), 1), 3),
                dep_wt=c, n_wt=int((~alt).sum()), dep_frac_wt=round(c / max((~alt).sum(), 1), 3),
                mean_alt=round(float(bv[alt].mean()), 3) if alt.sum() else None,
                mean_wt=round(float(bv[~alt].mean()), 3),
                mean_diff=round(float(bv[alt].mean() - bv[~alt].mean()), 3) if alt.sum() else None,
                OR=round(float(or_), 2), p=float(p))

# ---- load passing pairs ----
p1 = pd.read_csv(BASE + 'screen_S1_passing.csv')
p2 = pd.read_csv(BASE + 'screen_S2_passing.csv')
print('S1 passing:', len(p1), 'S2 passing:', len(p2))
print('B dep frac >0.9 (pan-essential B):')
for b in sorted(set(p1['B']) | set(p2['B'])):
    f = float((chronos[:, gidx[b]] < -0.5).mean())
    if f > 0.9:
        print('  ', b, round(f, 3))
print('A==B pairs S1:', sorted(p1[p1['A'] == p1['B']]['A'].tolist()))
print('A==B pairs S2:', sorted(p2[p2['A'] == p2['B']]['A'].tolist()))

# ---- lineage concentration for every passing pair ----
def lineage_profile(alt, b_gene):
    bv = chronos[:, gidx[b_gene]]
    dep = bv < -0.5
    # top lineage by count of alt lines
    labs, counts = np.unique(lineage[alt], return_counts=True)
    top = labs[np.argmax(counts)]
    top_share = counts.max() / alt.sum()
    in_top = lineage == top
    # within top lineage: alt vs wt
    a2 = alt & in_top
    if a2.sum() >= 3 and ((~alt) & in_top).sum() >= 3:
        aa = int((a2 & dep).sum()); bb = int((a2 & ~dep).sum())
        cc = int((((~alt) & in_top) & dep).sum()); dd = int((((~alt) & in_top) & ~dep).sum())
        _, p_top = fisher_exact([[aa, bb], [cc, dd]])
        md_top = round(float(bv[a2].mean() - bv[(~alt) & in_top].mean()), 3)
    else:
        p_top, md_top = None, None
    return top, round(float(top_share), 3), int(a2.sum()), p_top, md_top

rows = []
for _, r in pd.concat([p1.assign(screen='S1'), p2.assign(screen='S2')]).iterrows():
    kind = 'any' if r['screen'] == 'S1' else 'high'
    alt = alt_vec(r['A'], kind)
    top, share, n_top, p_top, md_top = lineage_profile(alt, r['B'])
    rows.append(dict(screen=r['screen'], A=r['A'], B=r['B'], n_alt=r['n_alt'],
                     dep_alt=r['dep_alt'], mean_diff=r['mean_diff'], OR=r['OR'],
                     p=r['p'], q=r['q'], top_lineage=top, top_share=share,
                     n_alt_in_top=n_top, p_within_top=p_top, meandiff_within_top=md_top))
prof = pd.DataFrame(rows)
prof.to_csv(BASE + 'passing_pairs_lineage_profile.csv', index=False)
print('\nPassing pairs with top-lineage share >= 0.5:',
      int((prof['top_share'] >= 0.5).sum()), 'of', len(prof))
print('Passing pairs where within-top-lineage effect keeps mean_diff <= -0.25:',
      int((prof['meandiff_within_top'] <= -0.25).sum()), 'of', len(prof))
print('WRN pairs among passing: S1', int(((p1['B'] == 'WRN')).sum()),
      'S2', int(((p2['B'] == 'WRN')).sum()))

# ---- MSI -> WRN single test ----
mmr = ['MLH1', 'MSH2', 'MSH6', 'PMS2']
msi_high = np.zeros(N, bool)
for g in mmr:
    msi_high |= alt_vec(g, 'high')
msi_any = np.zeros(N, bool)
for g in mmr:
    msi_any |= alt_vec(g, 'any')
print('\nMSI proxy (HIGH in >=1 MMR gene): n =', int(msi_high.sum()))
print('MSI proxy (any-variant in >=1 MMR gene): n =', int(msi_any.sum()))
for label, alt in [('MSI-HIGH', msi_high), ('MSI-any', msi_any)]:
    print(label, '-> WRN:', pair_stats(alt, 'WRN'))
    print(label, '-> PARP1:', pair_stats(alt, 'PARP1'))
# does each WRN A-gene survive after excluding MSI lines?
print('\nWRN pairs re-tested after excluding MSI-HIGH lines (S2, top 12 by q):')
wrn2 = p2[p2['B'] == 'WRN'].head(12)
for _, r in wrn2.iterrows():
    alt = alt_vec(r['A'], 'high') & ~msi_high
    s = pair_stats(alt, 'WRN') if alt.sum() >= 5 else {'n_alt': int(alt.sum()), 'note': 'too few left'}
    print(f"  {r['A']}: n_alt_exMSI={s['n_alt']} dep_alt={s.get('dep_alt')} "
          f"frac_alt={s.get('dep_frac_alt')} vs WT {s.get('dep_frac_wt')} "
          f"mean_diff={s.get('mean_diff')} p={s.get('p') and round(s['p'], 4)}")

# ---- pre-specified controls ----
print('\n--- Pre-specified control pairs (both A definitions) ---')
controls = [('BRCA1', 'PARP1'), ('BRCA1', 'PARP2'), ('BRCA2', 'PARP1'), ('BRCA2', 'PARP2'),
            ('ATM', 'ATR'), ('ARID1A', 'ARID1B'), ('SMARCA4', 'SMARCA2'),
            ('STAG2', 'STAG1'), ('CDKN2A', 'CDK4'), ('CDKN2A', 'CDK6'),
            ('TP53', 'WEE1'), ('TP53', 'CHEK1'), ('BRCA1', 'POLQ'), ('ATM', 'CHEK1'),
            ('NF2', 'TEAD1'), ('NF2', 'TEAD2'), ('NF2', 'TEAD3'), ('NF2', 'TEAD4'),
            ('NF2', 'YAP1'), ('NF2', 'WWTR1'), ('KRAS', 'KRAS'), ('BRAF', 'DUSP4')]
ctrl_rows = []
for a_gene, b_gene in controls:
    for kind in ['any', 'high']:
        alt = alt_vec(a_gene, kind)
        if alt.sum() < 3:
            continue
        s = pair_stats(alt, b_gene)
        s.update(A=a_gene, B=b_gene, kind=kind)
        ctrl_rows.append(s)
        print(f"{a_gene}({kind}, n={s['n_alt']}) -> {b_gene}: dep {s['dep_alt']}/{s['n_alt']} "
              f"({s['dep_frac_alt']}) vs WT {s['dep_frac_wt']} | mean_diff {s['mean_diff']} "
              f"| OR {s['OR']} | p {s['p']:.4g}")
pd.DataFrame(ctrl_rows).to_csv(BASE + 'control_pairs.csv', index=False)

# ---- NF2 LikelyLoF control (matches 14 Nov definition) ----
print('\n--- NF2 LikelyLoF control (14 Nov definition, LikelyLoF flag) ---')
import pandas as pd
MUT = EXT_DIR + 'OmicsSomaticMutations.csv'
keep = set(model_ids)
nf2_lof = set()
for ch in pd.read_csv(MUT, usecols=['ModelID', 'HugoSymbol', 'LikelyLoF'], chunksize=500000):
    sub = ch[(ch['HugoSymbol'] == 'NF2') & (ch['LikelyLoF'] == True) & (ch['ModelID'].isin(keep))]
    nf2_lof |= set(sub['ModelID'])
alt = np.array([m in nf2_lof for m in model_ids])
print('NF2 LikelyLoF lines:', int(alt.sum()))
for b_gene in ['TEAD1', 'TEAD2', 'TEAD3', 'TEAD4', 'YAP1', 'WWTR1']:
    print(' NF2-LikelyLoF ->', b_gene, pair_stats(alt, b_gene))

# ---- mesothelioma NF2 control (exact 21-line set) ----
meso = ['ACH-000086', 'ACH-000092', 'ACH-000153', 'ACH-000319', 'ACH-000331', 'ACH-000335',
        'ACH-000367', 'ACH-000569', 'ACH-000645', 'ACH-000648', 'ACH-001547', 'ACH-001555',
        'ACH-001556', 'ACH-001557', 'ACH-001558', 'ACH-001559', 'ACH-001560', 'ACH-001562',
        'ACH-001977', 'ACH-001992', 'ACH-002033']
midx = [model_ids.index(m) for m in meso]
print('\nMesothelioma lines with CRISPR data:', len(midx))
tead1 = chronos[midx, gidx['TEAD1']]
print('TEAD1-dependent in meso:', int((tead1 < -0.5).sum()), '/', len(midx))
alt_m = np.array([m in nf2_lof for m in meso])
print('NF2-LikelyLoF in meso:', int(alt_m.sum()), '| dep among LoF:',
      int(((tead1 < -0.5) & alt_m).sum()), '| dep among WT:',
      int(((tead1 < -0.5) & ~alt_m).sum()))
a = int(((tead1 < -0.5) & alt_m).sum()); b = int(((tead1 >= -0.5) & alt_m).sum())
c = int(((tead1 < -0.5) & ~alt_m).sum()); d = int(((tead1 >= -0.5) & ~alt_m).sum())
print('2x2:', [[a, b], [c, d]], 'Fisher p =', fisher_exact([[a, b], [c, d]])[1])
# same with HIGH definition (should be identical: NF2 HIGH == LikelyLoF lines)
alt_mh = high_mat[[model_ids.index(m) for m in meso], high_idx['NF2']]
print('NF2-HIGH in meso:', int(alt_mh.sum()), '| identical to LikelyLoF set:',
      bool(np.array_equal(alt_m, alt_mh)))
json.dump({'meso_lines': meso, 'meso_nf2_lof': [m for m, x in zip(meso, alt_m) if x]},
          open(BASE + 'meso_nf2_control.json', 'w'))
