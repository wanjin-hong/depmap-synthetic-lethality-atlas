"""Step 1 — Synthetic lethality atlas: load DepMap 24Q4 dependency + mutation data,
verify denominators, build per-line alteration matrices, reproduce NF2 control counts.

Sources (all counted from the files, never from the portal screen):
- Dependency: ~/workspace/research_notes/vrk1-codependency-20261108/CRISPRGeneEffect.csv
  + Model.csv (DepMap Public 24Q4; Chronos gene effect)
- Mutations: ~/workspace/browser_downloads/sess-1145554613/browser-download-20261108T082841.719973602Z-1-OmicsSomaticMutations.csv
  (26Q3-era file; joined to 24Q4 dependency by ModelID; cross-release -> directional)
- Copy number: NOT AVAILABLE (no OmicsCNGene file on disk; Figshare ndownloader
  WAF-challenged and depmap.org behind Cloudflare Turnstile on 2026-11-29).
  Deletion/amplification tests are therefore INCOMPLETE and are not run.
"""
from pathlib import Path as _P
_REPO = _P(__file__).resolve().parent.parent
ATLAS_DIR = str(_REPO / "data" / "derived") + "/"
EXT_DIR = str(_REPO / "data" / "external") + "/"
import re, json
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

BASE = ATLAS_DIR
GE = EXT_DIR + 'CRISPRGeneEffect.csv'
MODEL = EXT_DIR + 'Model.csv'
MUT = EXT_DIR + 'OmicsSomaticMutations.csv'

# ---- dependency matrix ----
ge = pd.read_csv(GE, index_col=0)
print('CRISPRGeneEffect shape:', ge.shape)
assert ge.shape[0] == 1178, ge.shape
# columns are "GENE (ENTREZ)"; map to symbol
colmap = {}
for c in ge.columns:
    m = re.match(r'^(.*?) \(\d+\)$', c)
    colmap[c] = m.group(1) if m else c
ge.columns = [colmap[c] for c in ge.columns]
assert ge.columns.is_unique, 'duplicate symbols in gene-effect columns'
model_ids = list(ge.index)
print('TEAD1 dep (Chronos<-0.5):', int((ge['TEAD1'] < -0.5).sum()))

model = pd.read_csv(MODEL)
model = model.set_index('ModelID').loc[model_ids]
print('Model rows matched:', len(model), '| missing:', model['OncotreePrimaryDisease'].isna().sum())
model.to_csv(BASE + 'model_1178.csv')

# ---- mutation file: stream, keep only the 1,178 lines ----
keep = set(model_ids)
n_rows = 0
n_models_seen = set()
anyvar = {}   # gene -> set of ModelIDs with >=1 variant
lof = {}      # gene -> set of ModelIDs with >=1 LikelyLoF variant
chunks = pd.read_csv(MUT, usecols=['ModelID', 'HugoSymbol', 'LikelyLoF'], chunksize=500000)
for ch in chunks:
    n_rows += len(ch)
    ch = ch[ch['ModelID'].isin(keep)]
    n_models_seen |= set(ch['ModelID'].unique())
    for gene, sub in ch.groupby('HugoSymbol'):
        s = anyvar.setdefault(gene, set())
        s |= set(sub['ModelID'])
        lof_ids = sub.loc[sub['LikelyLoF'] == True, 'ModelID']
        if len(lof_ids):
            t = lof.setdefault(gene, set())
            t |= set(lof_ids)
print('mutation rows (whole file):', n_rows)
print('mutation rows restricted to 1,178 lines: models covered:', len(n_models_seen))
print('distinct genes with >=1 variant in 1,178 lines:', len(anyvar))
print('distinct genes with >=1 LoF variant:', len(lof))

# save per-gene counts
any_counts = pd.Series({g: len(v) for g, v in anyvar.items()}).sort_values(ascending=False)
lof_counts = pd.Series({g: len(v) for g, v in lof.items()}).sort_values(ascending=False)
any_counts.to_csv(BASE + 'mutation_anyvariant_counts.csv', header=['n_lines'])
lof_counts.to_csv(BASE + 'mutation_lof_counts.csv', header=['n_lines'])
print('genes mutated in >=20 lines (any-variant):', int((any_counts >= 20).sum()))
print('genes mutated in >=10 lines (any-variant):', int((any_counts >= 10).sum()))
print('genes LoF in >=10 lines:', int((lof_counts >= 10).sum()))
print('genes LoF in >=5 lines:', int((lof_counts >= 5).sum()))

# ---- NF2 verification (pan-cancer, TEAD1) ----
tead1_dep = (ge['TEAD1'] < -0.5).values
line_idx = {m: i for i, m in enumerate(model_ids)}
def fisher_for(gene, alt_set):
    alt = np.array([m in alt_set for m in model_ids])
    a = int((alt & tead1_dep).sum()); b = int((alt & ~tead1_dep).sum())
    c = int(((~alt) & tead1_dep).sum()); d = int(((~alt) & ~tead1_dep).sum())
    or_, p = fisher_exact([[a, b], [c, d]])
    return dict(n_alt=a + b, dep_alt=a, dep_wt=c, n_wt=c + d,
                mean_alt=float(ge['TEAD1'].values[alt].mean()),
                mean_wt=float(ge['TEAD1'].values[~alt].mean()), OR=float(or_), p=float(p))
for label, s in [('NF2 any-variant', anyvar.get('NF2', set())),
                 ('NF2 LoF-only', lof.get('NF2', set()))]:
    print(label, fisher_for('NF2', s))

# save binary matrices (sparse) for the screen
from scipy import sparse
genes_any = sorted([g for g, v in anyvar.items() if len(v) >= 5])
genes_lof = sorted([g for g, v in lof.items() if len(v) >= 5])
def build_matrix(genes, d):
    idx = {m: i for i, m in enumerate(model_ids)}
    rows, cols = [], []
    for j, g in enumerate(genes):
        for m in d[g]:
            rows.append(idx[m]); cols.append(j)
    return sparse.csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)),
                             shape=(len(model_ids), len(genes)))
np.savez_compressed(BASE + 'mutation_matrices.npz',
                    genes_any=np.array(genes_any), genes_lof=np.array(genes_lof),
                    any_mat=build_matrix(genes_any, anyvar).toarray().astype(np.int8),
                    lof_mat=build_matrix(genes_lof, lof).toarray().astype(np.int8))
print('saved mutation_matrices.npz; any genes>=5:', len(genes_any), 'lof genes>=5:', len(genes_lof))

# save gene-effect as float32 npy + gene list
np.save(BASE + 'chronos.npy', ge.values.astype(np.float32))
json.dump(list(ge.columns), open(BASE + 'chronos_genes.json', 'w'))
json.dump(model_ids, open(BASE + 'model_ids.json', 'w'))
print('saved chronos.npy', ge.values.shape)
