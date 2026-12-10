"""Step 4c: for the grey-dimming shortlist, test whether BP-RP agrees with G-Ks (a wrong/blended BP-RP colour
mimics under-luminosity; a true grey screen leaves both colours on the normal stellar locus)."""
import pandas as pd, numpy as np
df = pd.read_pickle('data/merged.pkl'); df['GKs'] = df.phot_g_mean_mag - df.ks_m
ok = df.good_phot & df.good_astr & (df.tm_qual.astype(str).str[2]=='A') & (df.dMG.abs() < 0.5)
bins = np.arange(0, 5, 0.1); med = df[ok].groupby(pd.cut(df[ok].bp_rp, bins)).GKs.median()
cen = bins[:-1]+0.05; m = ~np.isnan(med.values)
df['GKs_resid'] = df.GKs - np.interp(df.bp_rp, cen[m], med.values[m])
v = pd.read_csv('data/ranked_candidates.csv').merge(df[['source_id','GKs_resid','pmra','pmdec','parallax','parallax_error']], on='source_id', how='left')
v.to_csv('data/ranked_candidates.csv', index=False)
print(v[v.branch=='B grey dimming'].head(12)[['source_id','bp_rp','dMG','GKs_resid','parallax','parallax_error','pmra','pmdec']].round(3).to_string())
d = df[df.dim]; print('all dim: median |GKs_resid|', d.GKs_resid.abs().median().round(3), ' clean MS:', df[ok].GKs_resid.abs().median().round(3))
