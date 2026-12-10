"""Round 2, step 5: secular-dimming search in Gaia DR4 summary photometry (66 months, 2014-2019).
Metrics per star (no per-epoch data needed):
  var_x   = relative G flux scatter / median scatter of stars at the same G (excess variability)
  g_abbe  = Abbe value of the G time series: ~1 for white noise, -> 0 for slow, smooth changes (trends)
  dG      = G(DR4) - G(DR3) minus the median offset at that magnitude, in units of the local robust scatter.
            DR4 adds 2017-2019 data, so a star that kept fading has dG > 0.
Secular-dimmer cut: var_x > 3, g_abbe < 0.2 (BP/RP Abbe values are ~1 for nearly all stars, so unusable),
dG significance > 3, good astrometry and photometry from round 1."""
import pandas as pd, numpy as np
d4 = pd.read_csv('dr4_phot.csv.gz'); m = pd.read_pickle('../data/merged.pkl')
df = m.merge(d4, on='source_id', how='inner')
df = df[df.g_nobs > 50 & df.g_flux.notna()].copy() if False else df[(df.g_nobs > 50) & df.g_flux.notna() & (df.unreliable_g != True)].copy()
df['rel_sd'] = df.g_fsd/df.g_flux
gb = pd.cut(df.g4, np.arange(2, 21.5, 0.25))
df['rel_sd_med'] = df.groupby(gb, observed=True).rel_sd.transform('median')
df['var_x'] = df.rel_sd/df.rel_sd_med
df['dG_raw'] = df.g4 - df.phot_g_mean_mag
off = df.groupby(gb, observed=True).dG_raw.transform('median')
sc = df.groupby(gb, observed=True).dG_raw.transform(lambda v: 1.4826*np.median(np.abs(v-np.median(v))))
df['dG'] = df.dG_raw - off; df['dG_sig'] = df.dG/np.maximum(sc, 0.005)   # 5 mmag floor on the scatter
base = df.good_astr & df.good_phot
sec = base & (df.var_x > 3) & (df.g_abbe < 0.2)   # BP/RP Abbe values sit near 1 for almost all stars (noise-dominated), so not used
dim = sec & (df.dG_sig > 3)
bri = sec & (df.dG_sig < -3)
df['secular'] = sec; df['sec_dimmer'] = dim
print('stars with DR4 summary photometry:', len(df), '| clean:', int(base.sum()))
print('slow, smooth, achromatic variables (abbe cut, var_x>3):', int(sec.sum()), '| fading DR3->DR4 at >3 sigma:', int(dim.sum()), '| brightening:', int(bri.sum()))
df.to_pickle('dr4_merged.pkl')
cols = ['source_id','ra','dec','b','dist_pc','phot_g_mean_mag','bp_rp','dMG','var_x','g_abbe','bp_abbe','rp_abbe','dG','dG_sig','rel_sd','irx','dim','ex3','chi3']
out = df[dim].sort_values('dG_sig', ascending=False)[cols]
out.to_csv('secular_dimmers.csv', index=False)
pd.set_option('display.width', 250); print(out.head(30).round(3).to_string())
print('round-1 warm-excess stars among slow variables:', int((sec & df.irx).sum()), '| round-1 dim stars among them:', int((sec & df.dim).sum()))
