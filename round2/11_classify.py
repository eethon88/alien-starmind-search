"""Classify light-curve results: saturated (W1<8) / IR quiet / IR-variable (chi2>2 in W1 or W2) with optical correlation sign. -> lc_classified.csv"""
import pandas as pd
m = pd.read_csv('lc_metrics.csv'); t = pd.read_csv('targets_vetted.csv')
d = m.merge(t[['source_id','set','main_id','otypes','vclass','var4','gaia_nb_nearest']], on='source_id', how='left')
d['sat'] = d.w1_mean < 8; d['irvar'] = (~d.sat) & ((d.w1_chi2 > 2) | (d.w2_chi2 > 2))
def cls(r):
    if r.sat: return 'saturated (W1<8)'
    if not r.irvar: return 'IR quiet'
    if pd.isna(r.r_opt_w2): return 'IR-variable, no optical match'
    if r.r_opt_w2 < -0.3: return 'anti-correlated'
    if r.r_opt_w2 > 0.3: return 'positively correlated'
    return 'IR-variable, optical flat'
d['class'] = d.apply(cls, axis=1); d.to_csv('lc_classified.csv', index=False)
print(len(d), d['class'].value_counts().to_dict(), d.groupby('set').size().to_dict(), 'ztf>=4 matches:', int((d.n_match >= 4).sum()))
pd.set_option('display.width', 250)
print(d[d.irvar | (d.r_opt_w2 < -0.5) | (d.r_opt_w1 < -0.5)][['source_id','set','main_id','otypes','vclass','w1_mean','w1_chi2','w2_chi2','w2_amp','w2_slope_corr','opt_std','n_match','r_opt_w1','r_opt_w2','gaia_nb_nearest','class']].round(2).to_string())
