"""Step 4 — Resolve the two big blocks (WRN, RPL22L1) against the MSI state;
lineage profiles and per-cancer recurrence for the finalists."""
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

def alt_vec(gene, kind='high'):
    if kind == 'any':
        return any_mat[:, any_idx[gene]] if gene in any_idx else np.zeros(N, bool)
    return high_mat[:, high_idx[gene]] if gene in high_idx else np.zeros(N, bool)

def ps(alt, b_gene):
    bv = chronos[:, gidx[b_gene]]; dep = bv < -0.5
    a = int((alt & dep).sum()); b = int((alt & ~dep).sum())
    c = int(((~alt) & dep).sum()); d = int(((~alt) & ~dep).sum())
    or_, p = fisher_exact([[a, b], [c, d]])
    return dict(n_alt=int(alt.sum()), dep_alt=a, frac_alt=round(a / max(alt.sum(), 1), 3),
                dep_wt=c, frac_wt=round(c / max((~alt).sum(), 1), 3),
                mean_diff=round(float(bv[alt].mean() - bv[~alt].mean()), 3) if alt.sum() else None,
                OR=round(float(or_), 2), p=float(p))

mmr = ['MLH1', 'MSH2', 'MSH6', 'PMS2']
msi_high = np.zeros(N, bool)
for g in mmr:
    msi_high |= alt_vec(g, 'high')
print('MSI-HIGH lines:', int(msi_high.sum()))
print('MSI-HIGH -> RPL22L1:', ps(msi_high, 'RPL22L1'))
print('MSI-HIGH -> WRN:', ps(msi_high, 'WRN'))

# Is RPL22L1 dependency driven by RPL22 loss specifically, or by MSI state?
rpl22 = alt_vec('RPL22', 'high')
print('\nRPL22-HIGH -> RPL22L1:', ps(rpl22, 'RPL22L1'))
print('RPL22-HIGH ex-MSI -> RPL22L1:', ps(rpl22 & ~msi_high, 'RPL22L1'))
print('RPL22-HIGH ex-MSI -> WRN:', ps(rpl22 & ~msi_high, 'WRN'))
print('Within MSI-HIGH lines: RPL22-HIGH vs RPL22-WT, RPL22L1 dep:')
sub = msi_high
print('  RPL22-HIGH & MSI:', ps(rpl22 & sub, 'RPL22L1'), '(computed vs all WT; see below for within-MSI)')
in_msi = np.where(sub)[0]
r22 = rpl22[sub]
dep = chronos[sub, gidx['RPL22L1']] < -0.5
print('  within MSI (n=%d): RPL22-HIGH %d/%d dep vs RPL22-WT %d/%d dep' % (
    len(in_msi), int((r22 & dep).sum()), int(r22.sum()),
    int(((~r22) & dep).sum()), int((~r22).sum())))
print('  Fisher within MSI:', fisher_exact([[int((r22 & dep).sum()), int((r22 & ~dep).sum())],
                                            [int(((~r22) & dep).sum()), int(((~r22) & ~dep).sum())]])[1])
print('Within MSI lines: RPL22-HIGH vs RPL22-WT, WRN dep:')
depw = chronos[sub, gidx['WRN']] < -0.5
print('  within MSI (n=%d): RPL22-HIGH %d/%d dep vs RPL22-WT %d/%d dep' % (
    len(in_msi), int((r22 & depw).sum()), int(r22.sum()),
    int(((~r22) & depw).sum()), int((~r22).sum())))

# Lineage of the RPL22-HIGH ex-MSI lines (are they MSI-prone cancers?)
ex = rpl22 & ~msi_high
print('\nRPL22-HIGH ex-MSI lines:', int(ex.sum()))
print(pd.Series(lineage[ex]).value_counts().to_string())
print('RPL22-HIGH all lines lineage:')
print(pd.Series(lineage[rpl22]).value_counts().head(8).to_string())
print('MSI-HIGH lines lineage:')
print(pd.Series(lineage[msi_high]).value_counts().head(8).to_string())

# How many WRN-passing A genes are MSI markers? overlap of WRN-passing A (S2) with
# genes whose HIGH mutations concentrate in MSI-HIGH lines
p2 = pd.read_csv(BASE + 'screen_S2_passing.csv')
wrn_a = sorted(p2[p2['B'] == 'WRN']['A'].unique())
print('\nS2 WRN-passing A genes:', len(wrn_a))
overlap = []
for g in wrn_a:
    a = alt_vec(g, 'high')
    if a.sum() == 0:
        continue
    frac_in_msi = float((a & msi_high).sum() / a.sum())
    overlap.append((g, int(a.sum()), round(frac_in_msi, 2)))
ov = pd.DataFrame(overlap, columns=['A', 'n_alt', 'frac_in_MSI_HIGH'])
print('WRN A-genes with >=50% of alt lines inside MSI-HIGH:', int((ov['frac_in_MSI_HIGH'] >= 0.5).sum()),
      'of', len(ov))
print('median frac_in_MSI:', ov['frac_in_MSI_HIGH'].median())
ov.to_csv(BASE + 'wrn_a_genes_msi_overlap.csv', index=False)

# RPL22L1-passing A genes: same check
r22l1_a = sorted(p2[p2['B'] == 'RPL22L1']['A'].unique())
print('\nS2 RPL22L1-passing A genes:', len(r22l1_a))
ov2 = []
for g in r22l1_a:
    a = alt_vec(g, 'high')
    if a.sum() == 0:
        continue
    ov2.append((g, int(a.sum()), round(float((a & msi_high).sum() / a.sum()), 2),
                round(float((a & rpl22).sum() / a.sum()), 2)))
ov2 = pd.DataFrame(ov2, columns=['A', 'n_alt', 'frac_in_MSI_HIGH', 'frac_in_RPL22_HIGH'])
print('RPL22L1 A-genes with >=50% alt lines in MSI-HIGH:', int((ov2['frac_in_MSI_HIGH'] >= 0.5).sum()),
      'of', len(ov2))
print('RPL22L1 A-genes with >=50% alt lines in RPL22-HIGH:', int((ov2['frac_in_RPL22_HIGH'] >= 0.5).sum()))
ov2.to_csv(BASE + 'rpl22l1_a_genes_overlap.csv', index=False)

# ---- lineage profiles + per-cancer recurrence for finalists ----
prof = pd.read_csv(BASE + 'passing_pairs_lineage_profile.csv')
finalists = [('ARID1A', 'ARID1B', 'high'), ('SMARCA4', 'SMARCA2', 'high'),
             ('STAG2', 'STAG1', 'high'), ('RPL22', 'RPL22L1', 'high'),
             ('APC', 'CTNNB1', 'high'), ('APC', 'TCF7L2', 'high'),
             ('RB1', 'E2F3', 'high'), ('RB1', 'SKP2', 'high'),
             ('VHL', 'PAX8', 'high'), ('SMAD4', 'KLF5', 'any'),
             ('BRAF', 'MDM2', 'any'), ('KRAS', 'CFLAR', 'any'),
             ('PHRF1', 'UMPS', 'any'), ('BRAF', 'DUSP4', 'any'),
             ('BRAF', 'SOX10', 'any')]
print('\n--- Finalist lineage profiles ---')
for a_gene, b_gene, kind in finalists:
    row = prof[(prof['A'] == a_gene) & (prof['B'] == b_gene)]
    if len(row):
        r = row.iloc[0]
        print(f"{a_gene}({kind}) -> {b_gene}: top lineage {r['top_lineage']} "
              f"share {r['top_share']} | within-top mean_diff {r['meandiff_within_top']} p {r['p_within_top']}")

print('\n--- Per-cancer recurrence (cancers with >=5 A-alt lines) ---')
rec_rows = []
for a_gene, b_gene, kind in finalists:
    alt = alt_vec(a_gene, kind)
    bv = chronos[:, gidx[b_gene]]; dep = bv < -0.5
    for cancer in sorted(set(lineage)):
        m = lineage == cancer
        n_alt = int((alt & m).sum())
        if n_alt < 5:
            continue
        n_wt = int(((~alt) & m).sum())
        da = int((alt & m & dep).sum()); dw = int(((~alt) & m & dep).sum())
        rec_rows.append(dict(A=a_gene, B=b_gene, kind=kind, cancer=cancer, n_alt=n_alt,
                             dep_alt=da, frac_alt=round(da / n_alt, 2),
                             n_wt=n_wt, dep_wt=dw, frac_wt=round(dw / max(n_wt, 1), 2)))
rec = pd.DataFrame(rec_rows)
rec.to_csv(BASE + 'finalist_per_cancer_recurrence.csv', index=False)
for (a_gene, b_gene), sub in rec.groupby(['A', 'B']):
    print(f"\n{a_gene} -> {b_gene}:")
    print(sub[['cancer', 'n_alt', 'dep_alt', 'frac_alt', 'n_wt', 'frac_wt']].to_string(index=False))

# MSI -> WRN per-cancer
print('\n--- MSI-HIGH -> WRN per cancer ---')
for cancer in sorted(set(lineage)):
    m = lineage == cancer
    n_alt = int((msi_high & m).sum())
    if n_alt < 3:
        continue
    dep = chronos[:, gidx['WRN']] < -0.5
    da = int((msi_high & m & dep).sum()); dw = int(((~msi_high) & m & dep).sum())
    nw = int(((~msi_high) & m).sum())
    print(f"  {cancer}: MSI {da}/{n_alt} WRN-dep ({da / n_alt:.2f}) vs MSS {dw}/{nw} ({dw / max(nw,1):.2f})")
