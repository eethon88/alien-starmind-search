"""Build light-curve target lists. round1 = top 15 warm-excess + top 10 grey-dimming candidates (from ../data/ranked_candidates.csv, needs branch/pmra/pmdec);
dr4_dimmer = secular_dimmers.csv (05); irx_slowvar = slow variables with W3 excess (05 output dr4_merged.pkl: secular & irx).
Writes targets_round1.csv (kept as is if present) and targets_round2.csv. Original round-2 run used 33 irx_slowvar; this rule gives 34."""
import pandas as pd, os
m = pd.read_pickle('../data/merged.pkl')[['source_id', 'pmra', 'pmdec']]
if not os.path.exists('targets_round1.csv'):
    r = pd.read_csv('../data/ranked_candidates.csv')
    a = r[r.branch.str.startswith('A')].head(15); b = r[r.branch.str.startswith('B')].head(10)
    pd.concat([a, b])[['source_id', 'ra', 'dec', 'branch', 'pmra', 'pmdec']].assign(set='round1').to_csv('targets_round1.csv', index=False)
d = pd.read_pickle('dr4_merged.pkl')
dim = pd.read_csv('secular_dimmers.csv').merge(m, on='source_id').assign(set='dr4_dimmer')
irx = d[d.secular & d.irx][['source_id', 'ra', 'dec', 'pmra', 'pmdec']].assign(set='irx_slowvar')
t = pd.concat([dim[['source_id', 'set', 'ra', 'dec', 'pmra', 'pmdec']], irx[['source_id', 'set', 'ra', 'dec', 'pmra', 'pmdec']]]).drop_duplicates('source_id')
if not os.path.exists('targets_round2.csv'): t.to_csv('targets_round2.csv', index=False)
print(len(t), t.set.value_counts().to_dict())
