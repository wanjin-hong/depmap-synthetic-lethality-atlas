"""Step 5 — INDEPENDENT verification: recompute every headline number from the
raw CSVs with fresh code (no shared matrices, no reuse of screen outputs).
Any mismatch > rounding is reported, not hidden.
"""
from pathlib import Path as _P
_REPO = _P(__file__).resolve().parent.parent
ATLAS_DIR = str(_REPO / "data" / "derived") + "/"
EXT_DIR = str(_REPO / "data" / "external") + "/"
import json
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

GE = EXT_DIR + 'CRISPRGeneEffect.csv'
MODEL = EXT_DIR + 'Model.csv'
MUT = EXT_DIR + 'OmicsSomaticMutations.csv'
BASE = ATLAS_DIR

# fresh load of gene-effect matrix
ge = pd.read_csv(GE, index_col=0)
print('rows:', len(ge), 'cols:', len(ge.columns))
assert len(ge) == 1178
import re
ge.columns = [re.match(r'^(.*?) \(\d+\)$', c).group(1) for c in ge.columns]
print('TEAD1 dep:', int((ge['TEAD1'] < -0.5).sum()))
model_ids = list(ge.index)
midx = {m: i for i, m in enumerate(model_ids)}

# fresh mutation sets for the genes we need (any-variant + VEP HIGH + LikelyLoF)
need = {'NF2', 'ARID1A', 'SMARCA4', 'STAG2', 'RPL22', 'APC', 'RB1', 'BRCA2',
        'VHL', 'MSH3', 'MLH1', 'MSH2', 'MSH6', 'PMS2', 'CDKN2A', 'KRAS',
        'BRAF', 'TERT', 'PTEN'}
anyv = {g: set() for g in need}
high = {g: set() for g in need}
lofl = {g: set() for g in need}
nrows = 0
for ch in pd.read_csv(MUT, usecols=['ModelID', 'HugoSymbol', 'VepImpact', 'LikelyLoF'],
                      chunksize=500000):
    nrows += len(ch)
    ch = ch[ch['HugoSymbol'].isin(need) & ch['ModelID'].isin(set(model_ids))]
    for g, sub in ch.groupby('HugoSymbol'):
        anyv[g] |= set(sub['ModelID'])
        high[g] |= set(sub.loc[sub['VepImpact'] == 'HIGH', 'ModelID'])
        lofl[g] |= set(sub.loc[sub['LikelyLoF'] == True, 'ModelID'])
print('mutation rows streamed:', nrows)

def check(a_gene, b_gene, kind, exp):
    altset = {'any': anyv, 'high': high, 'lof': lofl}[kind][a_gene]
    alt = np.array([m in altset for m in model_ids])
    bv = ge[b_gene].values
    dep = bv < -0.5
    a = int((alt & dep).sum()); b = int((alt & ~dep).sum())
    c = int(((~alt) & dep).sum()); d = int(((~alt) & ~dep).sum())
    or_, p = fisher_exact([[a, b], [c, d]])
    md = float(bv[alt].mean() - bv[~alt].mean())
    got = (int(alt.sum()), a, round(a / max(alt.sum(), 1), 3), round(c / max((~alt).sum(), 1), 3),
           round(md, 3), round(float(or_), 2))
    ok = got == exp
    print(('OK  ' if ok else 'MISMATCH'), f"{a_gene}({kind})->{b_gene}: got {got} expected {exp}")
    return ok

# expected tuples: (n_alt, dep_alt, frac_alt, frac_wt, mean_diff, OR) from screen outputs
results = []
results.append(check('ARID1A', 'ARID1B', 'high', (127, 26, 0.205, 0.007, -0.224, 38.39)))
results.append(check('SMARCA4', 'SMARCA2', 'high', (53, 19, 0.358, 0.022, -0.345, 24.59)))
results.append(check('STAG2', 'STAG1', 'high', (40, 20, 0.5, 0.04, -0.531, 23.74)))
results.append(check('RPL22', 'RPL22L1', 'high', (49, 30, 0.612, 0.051, -0.453, 29.16)))
results.append(check('RPL22', 'WRN', 'high', (49, 26, 0.531, 0.023, -0.755, 47.96)))
results.append(check('APC', 'CTNNB1', 'high', (78, 53, 0.679, 0.063, -0.765, 31.68)))
results.append(check('RB1', 'E2F3', 'high', (74, 42, 0.568, 0.096, -0.462, 12.36)))
results.append(check('BRCA2', 'PARP1', 'high', (42, 4, 0.095, 0.023, -0.061, 4.49)))
results.append(check('VHL', 'PAX8', 'high', (18, 13, 0.722, 0.062, -0.702, 39.29)))
results.append(check('NF2', 'TEAD1', 'any', (44, 14, 0.318, 0.161, -0.146, 2.43)))
results.append(check('NF2', 'TEAD1', 'high', (33, 12, 0.364, 0.162, -0.175, 2.97)))
results.append(check('NF2', 'TEAD1', 'lof', (33, 12, 0.364, 0.162, -0.175, 2.97)))
results.append(check('MSH3', 'MDM2', 'high', (41, 28, 0.683, 0.313, -0.274, 4.73)))

# MSI-HIGH -> WRN (fresh)
msi = set()
for g in ['MLH1', 'MSH2', 'MSH6', 'PMS2']:
    msi |= high[g]
alt = np.array([m in msi for m in model_ids])
bv = ge['WRN'].values; dep = bv < -0.5
a = int((alt & dep).sum()); b = int((alt & ~dep).sum())
c = int(((~alt) & dep).sum()); d = int(((~alt) & ~dep).sum())
or_, p = fisher_exact([[a, b], [c, d]])
print('MSI-HIGH->WRN fresh:', 'n_alt', int(alt.sum()), 'dep', a, 'frac_alt', round(a / alt.sum(), 3),
      'frac_wt', round(c / (~alt).sum(), 3), 'OR', round(float(or_), 2), 'p', f'{p:.3g}',
      '| expected (77, 23, 0.299, 0.026, 15.74)')

# mesothelioma NF2 control (fresh)
meso = ['ACH-000086', 'ACH-000092', 'ACH-000153', 'ACH-000319', 'ACH-000331', 'ACH-000335',
        'ACH-000367', 'ACH-000569', 'ACH-000645', 'ACH-000648', 'ACH-001547', 'ACH-001555',
        'ACH-001556', 'ACH-001557', 'ACH-001558', 'ACH-001559', 'ACH-001560', 'ACH-001562',
        'ACH-001977', 'ACH-001992', 'ACH-002033']
tead1 = ge.loc[meso, 'TEAD1']
alt_m = np.array([m in lofl['NF2'] for m in meso])
dep_m = (tead1.values < -0.5)
a = int((dep_m & alt_m).sum()); b = int(((~dep_m) & alt_m).sum())
c = int((dep_m & ~alt_m).sum()); d = int(((~dep_m) & ~alt_m).sum())
print('meso NF2-LoF 2x2:', [[a, b], [c, d]], 'Fisher p =', fisher_exact([[a, b], [c, d]])[1],
      '| expected [[2,1],[8,10]] p=0.5865')

# lineage profiles for revised-only additions (fresh)
model = pd.read_csv(MODEL).set_index('ModelID').loc[model_ids]
lineage = model['OncotreePrimaryDisease'].values
for a_gene, b_gene, kind in [('CDKN2A', 'EGFR', 'high'), ('KRAS', 'DOCK5', 'any'),
                             ('BRAF', 'PEA15', 'any'), ('BRAF', 'SOX9', 'any'),
                             ('KRAS', 'CTNNB1', 'any'), ('TERT', 'SOX10', 'any'),
                             ('VHL', 'EPAS1', 'high'), ('RB1', 'TFDP1', 'high'),
                             ('PTEN', 'WRN', 'high')]:
    altset = {'any': anyv, 'high': high}[kind][a_gene]
    alt = np.array([m in altset for m in model_ids])
    bv = ge[b_gene].values; dep = bv < -0.5
    labs, counts = np.unique(lineage[alt], return_counts=True)
    top = labs[np.argmax(counts)]
    in_top = lineage == top
    a2 = alt & in_top
    aa = int((a2 & dep).sum()); bb = int((a2 & ~dep).sum())
    cc = int((((~alt) & in_top) & dep).sum()); dd = int((((~alt) & in_top) & ~dep).sum())
    _, p_top = fisher_exact([[aa, bb], [cc, dd]])
    md_top = float(bv[a2].mean() - bv[(~alt) & in_top].mean())
    print(f"{a_gene}({kind})->{b_gene}: n_alt={int(alt.sum())} top={top} "
          f"share={counts.max() / alt.sum():.3f} within-top md={md_top:.3f} p={p_top:.4g}")

print('\nVerification:', 'ALL OK' if all(results) else 'MISMATCHES PRESENT — see above')
