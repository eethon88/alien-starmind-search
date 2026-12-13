"""Step 2b: missing light for APOKASC-3 evolved stars (Pinsonneault et al. 2025, J/ApJS/276/69 table 4).
APOKASC-3 gives Mosser asteroseismic radii R_seis (no parallax used) and 'Gaia radii' R_G = 1/InvRGaia, which they infer
from Gaia parallax, photometry, a MIST K-band bolometric correction, an extinction map and APOGEE Teff (their Sect. 3.2).
At fixed Teff, L_obs/L_pred = (R_G/R_seis)^2, so f_miss = 1 - (R_G/R_seis)^2.
Caveat: APOKASC-3 calibrated the absolute seismic radius scale against Gaia radii (an fnumax(numax) correction), so the
sample median is tied to zero by construction; only star-by-star departures are informative.
Output: tables/bench_apokasc3.csv"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
a = read_viz(D('apokasc3_t4.tsv'))
for c in ['Radius', 'e_Radius', 'InvRGaia', 'e_InvRGaia', 'Teff', 'Numax', '[Fe/H]', 'loggSeis', 'loggSpec']: a[c] = num(a[c])
a['dlogg'] = a.loggSpec - a.loggSeis      # APOGEE spectrum of the target vs the oscillation signal: a large gap means a blend
a = a[a.Radius.notna() & a.InvRGaia.notna() & (a.InvRGaia > 0)].copy()
RG = 1/a.InvRGaia; eRG = a.e_InvRGaia/a.InvRGaia**2
q = RG/a.Radius
a['f_miss'] = 1 - q**2
a['sigma'] = 2*q**2*np.sqrt((eRG/RG)**2 + (a.e_Radius/a.Radius)**2)
a['R_gaia'] = RG
a['z'] = a.f_miss/a.sigma
print('APOKASC-3 stars with seismic and Gaia radii:', len(a), '| by CatTab:', a.CatTab.value_counts().to_dict())
for lab, s in [('all', a), ('Gold', a[a.CatTab.str.startswith('Gold')])]:
    print(f'{lab}: N={len(s)} median f={s.f_miss.median():+.3f} robust sd={1.4826*np.median(np.abs(s.f_miss-s.f_miss.median())):.3f} '
          f'median sigma={s.sigma.median():.3f} N(z>3)={int((s.z>3).sum())} N(z<-3)={int((s.z<-3).sum())}')
print(a.sort_values('z', ascending=False).head(10)[['KIC', 'GaiaDR3', 'EvolSt', 'CatTab', 'Teff', 'Radius', 'R_gaia', 'f_miss', 'sigma', 'z']].round(3).to_string())
a[['KIC', 'GaiaDR3', 'EvolSt', 'CatTab', 'Teff', '[Fe/H]', 'Numax', 'loggSeis', 'loggSpec', 'dlogg', 'Radius', 'e_Radius', 'R_gaia', 'f_miss', 'sigma', 'z']].to_csv(T_('bench_apokasc3.csv'), index=False)

# --- vet the z > 3 stars: Gaia astrometric quality and neighbours inside a Kepler pixel (3.98") and aperture scale (12")
c = a[a.z > 3].copy(); c['GaiaDR3'] = c.GaiaDR3.astype('int64')
ids = ','.join(str(i) for i in c.GaiaDR3)
g = remote(f'apokasc_z3_gaia_{len(c)}', lambda: gaia_sync(f"""SELECT source_id, ra, dec, parallax, parallax_over_error, ruwe,
       ipd_frac_multi_peak, phot_g_mean_mag, bp_rp, non_single_star FROM gaiadr3.gaia_source WHERE source_id IN ({ids})""", retries=1))
if g is not None:
    g['source_id'] = g.source_id.astype('int64')
    c = c.merge(g, left_on='GaiaDR3', right_on='source_id', how='left')
    nb = viz_multi('I/355/gaiadr3', ['Source', 'Gmag'], c.ra.values, c.dec.values, 12, tag='apokasc_nb')
    nb = nb.merge(c[['phot_g_mean_mag']].reset_index().rename(columns={'index': 'k'}), on='k')
    nb = nb[(nb.Gmag.astype(float) > nb.phot_g_mean_mag + 0.01) | (nb.Gmag.astype(float) < nb.phot_g_mean_mag - 0.01)]
    nb['dG'] = nb.Gmag.astype(float) - nb.phot_g_mean_mag
    c['n_nb12_dG3'] = nb[nb.dG < 3].groupby('k').size().reindex(range(len(c))).fillna(0).values
    c['bad_astr'] = (c.ruwe > 1.4) | (c.parallax_over_error < 10) | (c.ipd_frac_multi_peak > 2)
    c['blend'] = c.n_nb12_dG3 > 0
    c['logg_mismatch'] = c.dlogg.abs() > 0.3
    c['lum_giant'] = c.Radius > 30          # scaling relations and fnumax calibration least secure for luminous giants (APOKASC-3 Sect. 3)
    c['survivor'] = ~c.bad_astr & ~c.blend & ~c.logg_mismatch & ~c.lum_giant & c.CatTab.str.startswith('Gold')
    print('z>3: APOGEE logg differs from seismic logg by >0.3 dex:', int(c.logg_mismatch.sum()), '| R_seis > 30 Rsun:', int(c.lum_giant.sum()),
          '| Silver:', int((~c.CatTab.str.startswith('Gold')).sum()), '| survivors (Gold, clean astrometry, no bright neighbour, logg agree, R<30):', int(c.survivor.sum()))
    print(c[c.survivor].sort_values('z', ascending=False).head(10)[['KIC', 'GaiaDR3', 'EvolSt', 'Teff', 'loggSeis', 'loggSpec', 'Radius', 'R_gaia', 'f_miss', 'sigma', 'z', 'ruwe']].round(3).to_string())
    print(f'z>3 stars: {len(c)} | RUWE>1.4 or plx/err<10 or multi-peak: {int(c.bad_astr.sum())} | Gaia neighbour within 12" and <3 mag fainter: {int(c.blend.sum())}'
          f' | neither: {int((~c.bad_astr & ~c.blend).sum())}')
    print(c[~c.bad_astr & ~c.blend].sort_values('z', ascending=False).head(12)[['KIC', 'GaiaDR3', 'EvolSt', 'CatTab', 'Teff', 'Radius', 'R_gaia', 'f_miss', 'z', 'ruwe', 'parallax_over_error']].round(3).to_string())
    c.to_csv(T_('bench_apokasc3_z3_vetted.csv'), index=False)
else:
    print('Gaia archive unavailable: z>3 APOKASC-3 stars not vetted')
