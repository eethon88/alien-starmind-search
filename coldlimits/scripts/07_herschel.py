"""Step 7: per-star depth for the Herschel/PACS-pointed subsamples.
  * DEBRIS + DUNES FGK stars within 20 pc (Moro-Martin et al. 2015, ApJ 801, 143; VizieR J/ApJ/801/143):
    observed PACS 100 um flux F100o +- e_F100o and predicted photosphere F100s +- e_F100s.
  * DEBRIS M dwarfs (Lestrade et al. 2025, A&A 694, A123; VizieR J/A+A/694/A123): PACS 100 and 160 um fluxes
    F +- e and photospheric predictions P +- e.
For each star and radiator temperature T, the largest covering fraction gamma allowed is set by
   E_allow = max(F_obs - F_phot, 0) + 3*sqrt(e_obs^2 + e_phot^2)
   gamma/(1-gamma) * Fbol_obs * pi B_nu(T)/(sigma T^4) * K(T) <= E_allow,
using the tightest band. A detected (debris-disc) excess is thus *allowed* to be hiding a swarm: conservative.
Fbol_obs: FGK from the tabulated Lbol and distance; M dwarfs from the Gaia DR3 analysis (perstar_all) by position."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
from scipy.stats import chi2
np.seterr(all='ignore')
Lsun_W, pcm = 3.828e26, 3.0856776e16
fgk = read_viz(D('herschel_debris_dunes_fgk.tsv')); md = read_viz(D('herschel_debris_mdwarfs.tsv'))
g = pd.read_parquet(W('perstar_all.parquet'))
def gaia_match(ra, de, rad=10.):
    # propagate Gaia (epoch 2016.0) back to 2000.0 and match
    dt = -16.0; cosd = np.cos(np.radians(g.dec.values))
    gra = g.ra.values + g.pmra.fillna(0).values/3.6e6*dt/cosd; gde = g.dec.values + g.pmdec.fillna(0).values/3.6e6*dt
    out = []
    for a, d in zip(ra, de):
        sep = 3600*np.hypot((gra - a)*np.cos(np.radians(d)), gde - d); i = np.nanargmin(sep)
        out.append((i, sep[i]) if sep[i] < rad else (-1, np.nan))
    return out
rows = []
for _, r in fgk.iterrows():
    Fo, eo, Fs, es = num(r.F100o), num(r.e_F100o), num(r.F100s), num(r.e_F100s)
    L, dpc = num(r.Lbol), num(r.Dist)
    rows.append(dict(sample='DEBRIS+DUNES FGK (Moro-Martin+2015)', name=(f'HIP {r.HIP}' if r.HIP else r.SimbadName), simbad=r.SimbadName,
                     SpT=r.SpT, dist_pc=dpc, Fbol=L*Lsun_W/(4*np.pi*(dpc*pcm)**2), Fbol_src='Lbol (table)',
                     bands={'P100': (Fo, eo, Fs, es)}, disc_flag=r.D, ra=num(r._RA), dec=num(r._DE)))
mm = gaia_match(num(md._RA).values, num(md._DE).values)
for (_, r), (i, sep) in zip(md.iterrows(), mm):
    b = {}
    for bd, (F, e, P, ep) in {'P100': ('F100','e_F100','P100','e_P100'), 'P160': ('F160','e_F160','P160','e_P160')}.items():
        if np.isfinite(num(r[F])): b[bd] = (num(r[F]), num(r[e]), num(r[P]), num(r[ep]))
    rows.append(dict(sample='DEBRIS M dwarfs (Lestrade+2025)', name=r.GJName or r.Name, simbad=r.SimbadName, SpT=r.SpType,
                     dist_pc=num(r.Dist), Fbol=(g.Fbol_obs.values[i] if i >= 0 else np.nan),
                     Fbol_src=(f'Gaia DR3 {g.source_id.values[i]} ({sep:.1f}")' if i >= 0 else 'no Gaia match'),
                     bands=b, disc_flag=('Y' if any((v[0]-v[2])/np.hypot(v[1], v[3]) > 3 for v in b.values()) else ''),
                     ra=num(r._RA), dec=num(r._DE)))
out = []
for r in rows:
    o = {k: v for k, v in r.items() if k != 'bands'}
    for bd, (F, e, P, ep) in r['bands'].items():
        o[f'{bd}_obs_mJy'], o[f'{bd}_err_mJy'], o[f'{bd}_phot_mJy'] = F, e, P
    for T in TGRID:
        best = np.inf
        for bd, (F, e, P, ep) in r['bands'].items():
            if not (np.isfinite(F) and np.isfinite(e) and np.isfinite(P)): continue
            Eall = (max(F - P, 0) + 3*np.hypot(e, ep if np.isfinite(ep) else 0))*1e-29   # mJy -> W m^-2 Hz^-1
            per = r['Fbol']*bb_fraction_per_Hz(LAMC[bd], T)*Kband(bd, T)[0]
            x = Eall/per; best = min(best, x/(1 + x))
        o[f'gmax_{int(T)}'] = best if np.isfinite(best) else np.nan
    out.append(o)
h_ = pd.DataFrame(out)
h_.to_csv(T_('herschel_perstar_limits.csv'), index=False, float_format='%.4g')
print('stars:', h_['sample'].value_counts().to_dict(), ' no Fbol:', h_.Fbol.isna().sum(), ' excess flagged:', (h_.disc_flag == 'Y').sum())
# depth summary and population limit (k=0 Poisson / binomial; all stars that exclude gamma0 count as tested)
summ = []
for smp, grp in list(h_.groupby('sample')) + [('all Herschel', h_)]:
    for T in TGRID:
        gm = grp[f'gmax_{int(T)}'].dropna()
        for g0 in [1e-4, 1e-3, 1e-2, 0.1, 0.9]:
            n = int((gm < g0).sum())
            summ.append(dict(sample=smp, T_K=T, gamma0=g0, N=len(grp), N_excluding=n,
                             f95=(1 - 0.05**(1/n)) if n else np.nan,
                             median_gmax=gm.median(), p10_gmax=gm.quantile(0.1), p90_gmax=gm.quantile(0.9)))
S = pd.DataFrame(summ); S.to_csv(T_('herschel_population_limits.csv'), index=False, float_format='%.4g')
pd.set_option('display.width', 200)
print(S[S.gamma0.isin([1e-3, 1e-2, 0.9])].query('T_K in [10,20,50,100,150]').to_string(index=False))
