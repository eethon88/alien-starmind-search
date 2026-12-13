"""Step 2: missing-light test on stars whose luminosity is fixed by interior physics, independent of their flux.
  (a) Gaia DR3 binary_masses with BOTH masses dynamical (Orbital+SB2, Eclipsing+SB2) within 100 pc, vs mass-luminosity
      relations (Mann et al. 2019 M_Ks-mass for M < 0.75 Msun; Eker et al. 2018 Table 4 MLR above).
  (b) Detached eclipsing binaries with measured M, R, Teff (Eker et al. 2018 catalogue, J/MNRAS/479/5491):
      L_pred = sum 4 pi R^2 sigma Teff^4, compared in Ks with Gaia DR3 parallax and 2MASS.
  (c) Asteroseismic radii (Huber et al. 2017 scaling-relation radii with Dnu correction, J/ApJ/844/102):
      L_pred = R_seis^2 (Teff/Tsun)^4, compared in Ks with Gaia DR3 parallax, 2MASS and Huber's A_V.
f_miss = 1 - L_obs/L_pred, in the Ks band (grey hiding dims every band equally). Monte Carlo uncertainties.
Outputs: tables/bench_dynamical.csv, tables/bench_debs.csv, tables/bench_seismic.csv, work/02.log"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
from astroquery.vizier import Vizier
GV = ['Source', 'RA_ICRS', 'DE_ICRS', 'Plx', 'e_Plx', 'pmRA', 'pmDE', 'Gmag', 'BP-RP', 'RUWE', 'NSS', 'VarFlag', '_q']
def gaia_viz(ra, dec, radius_arcsec, gmax, cache=None):
    """Gaia DR3 (VizieR I/355/gaiadr3); the Gaia archive's upload cross-match timed out on 13 Dec 2026."""
    if cache and os.path.exists(W(cache)): t = pd.read_parquet(W(cache))
    else: t = viz_multi('I/355/gaiadr3', GV[:-1], ra, dec, radius_arcsec, {'Gmag': f'<{gmax}'})
    return t.rename(columns={'Source': 'source_id', 'RA_ICRS': 'ra', 'DE_ICRS': 'dec', 'Plx': 'parallax', 'e_Plx': 'parallax_error',
                             'pmRA': 'pmra', 'pmDE': 'pmdec', 'Gmag': 'phot_g_mean_mag', 'BP-RP': 'bp_rp', 'RUWE': 'ruwe',
                             'NSS': 'non_single_star', 'VarFlag': 'phot_variable_flag'})
from astropy.coordinates import SkyCoord
import astropy.units as u
rng = np.random.default_rng(42); NMC = 4000
AKS_AV = 0.114                          # Cardelli, Clayton & Mathis 1989 A_K/A_V (R_V = 3.1)
SYS_BC = 0.03                           # adopted systematic on BC_Ks differences (mag)

TMJOIN = ""   # the archive-side 2MASS join timed out; 2MASS comes from round 1 (100 pc) or VizieR II/246 (CfA mirror)
GCOLS = """gs.source_id, gs.ra, gs.dec, gs.pmra, gs.pmdec, gs.parallax, gs.parallax_error, gs.phot_g_mean_mag, gs.bp_rp,
           gs.ruwe, gs.non_single_star, gs.phot_variable_flag"""

def summarise(name, f, s, extra=''):
    z = f/s
    print(f'{name}: N={len(f)}  median f_miss={np.nanmedian(f):+.3f}  robust sd={1.4826*np.nanmedian(np.abs(f-np.nanmedian(f))):.3f}'
          f'  median sigma={np.nanmedian(s):.3f}  N(z>3)={int(np.sum(z>3))}  N(z<-3)={int(np.sum(z<-3))} {extra}')

def fmiss_from_dm(dm):            # dm = M_obs - M_pred (mag), + means fainter than predicted
    return 1 - 10**(-0.4*dm)

out = {}
# ------------------------------------------------------------------------------------------- (a) dynamical masses
bm = pd.read_parquet(D('binary_masses.parquet'))
print('binary_masses within 100 pc:', len(bm), bm.combination_method.value_counts().to_dict())
dyn = bm[bm.combination_method.isin(['Orbital+SB2', 'Eclipsing+SB2'])].copy()
ids = ','.join(str(i) for i in dyn.source_id)
tm = remote("gaia_dyn15", lambda: gaia_sync(f"SELECT {GCOLS} FROM gaiadr3.gaia_source AS gs WHERE gs.source_id IN ({ids})", retries=1))
tmr = pd.read_csv(SM('data', 'tmass.csv.gz'))[['source_id', 'ks_m', 'ks_msigcom', 'tm_qual']].rename(columns={'tm_qual': 'ph_qual'})
tm = tm.merge(tmr, on='source_id', how='left')
dyn = dyn.drop(columns=['parallax', 'parallax_error', 'phot_g_mean_mag', 'bp_rp', 'ruwe']).merge(tm, on='source_id')
rows = []
for _, r in dyn.iterrows():
    # mass posteriors: binary_masses gives value and lower/upper; treat as asymmetric 1-sigma split normal
    def draw(v, lo, hi):
        z = rng.standard_normal(NMC); return np.where(z < 0, v + z*(v-lo), v + z*(hi-v))
    m1 = np.clip(draw(r.m1, r.m1_lower, r.m1_upper), 0.05, None); m2 = np.clip(draw(r.m2, r.m2_lower, r.m2_upper), 0.05, None)
    plx = r.parallax + r.parallax_error*rng.standard_normal(NMC)
    ks = r.ks_m + (r.ks_msigcom if np.isfinite(r.ks_msigcom) else 0.03)*rng.standard_normal(NMC)
    MKs_obs = ks + 5*np.log10(plx/100)
    if r.m1 < 0.75 and r.m2 < 0.75 and np.isfinite(r.ks_m):
        # Mann+2019: scatter 2.0% in mass at fixed M_Ks -> perturb mass before inverting
        mk1 = mann19_mass_to_MKs(m1*(1+0.02*rng.standard_normal(NMC))); mk2 = mann19_mass_to_MKs(m2*(1+0.02*rng.standard_normal(NMC)))
        MKs_pred = -2.5*np.log10(10**(-0.4*mk1) + 10**(-0.4*mk2)); dm = MKs_obs - MKs_pred; rel = 'Mann19 (Ks)'
    else:
        # Eker+2018 MLR with its rms; observed L from G with BC_G at the colour temperature of the system (Mamajek)
        l1, s1 = eker18_logL(m1); l2, s2 = eker18_logL(m2)
        l1 = l1 + np.nan_to_num(s1)*rng.standard_normal(NMC); l2 = l2 + np.nan_to_num(s2)*rng.standard_normal(NMC)
        Lp = 10**l1 + np.where(np.isfinite(l2), 10**l2, 0)
        mm = mamajek().dropna(subset=['Bp-Rp', 'Teff']).sort_values('Bp-Rp')
        T = np.interp(r.bp_rp, mm['Bp-Rp'], mm.Teff)
        Mbol = r.phot_g_mean_mag + 5*np.log10(plx/100) + BC_G(T)
        dm = Mbol - (MBOL_SUN - 2.5*np.log10(Lp)); rel = 'Eker18 (L)'
    f = fmiss_from_dm(dm)
    rows.append(dict(source_id=r.source_id, method=r.combination_method, m1=r.m1, m2=r.m2, relation=rel, G=r.phot_g_mean_mag,
                     bp_rp=r.bp_rp, dist_pc=1000/r.parallax, ruwe=r.ruwe, ks_m=r.ks_m, f_miss=np.nanmedian(f),
                     f_lo=np.nanpercentile(f, 16), f_hi=np.nanpercentile(f, 84), sigma=np.nanstd(f)))
A = pd.DataFrame(rows); A.to_csv(T_('bench_dynamical.csv'), index=False)
summarise('(a) dynamical', A.f_miss.values, A.sigma.values)
print(A[['source_id', 'method', 'm1', 'm2', 'relation', 'dist_pc', 'f_miss', 'sigma']].round(3).to_string())

# ------------------------------------------------------------------------------------------- (b) eclipsing binaries
e = read_viz(D('eker2018_debs.tsv'))
for c in ['Mass', 'e_Mass', 'Rad', 'e_Rad', 'Teff', 'e_Teff']: e[c] = num(e[c])
e['sys'] = e.Name.str.replace(r'\s+', ' ', regex=True)
sc = SkyCoord(e.RAJ2000, e.DEJ2000, unit=(u.hourangle, u.deg))
e['ra'], e['dec'] = sc.ra.deg, sc.dec.deg
sys_ = e.groupby('sys').agg(ra=('ra', 'first'), dec=('dec', 'first'), n=('Mass', 'size')).reset_index()
sys_ = sys_[sys_.n == 2].reset_index(drop=True); sys_['k'] = np.arange(len(sys_))
print('\nEker+2018 DEB systems with two components:', len(sys_))
up = sys_[['k', 'ra', 'dec']].copy()
gx = gaia_viz(up.ra.values, up.dec.values, 12, 14, cache='xm_debs_gaia.parquet')
# position at J2000 from Gaia (epoch 2016.0) using proper motion; keep the brightest source within 3" of the J2000 position
gx['ra2000'] = gx.ra - gx.pmra.fillna(0)/3.6e6*16/np.cos(np.radians(gx.dec)); gx['de2000'] = gx.dec - gx.pmdec.fillna(0)/3.6e6*16
gx = gx.merge(up, on='k', suffixes=('', '_up'))
gx['sep2000'] = 3600*np.hypot((gx.ra2000-gx.ra_up)*np.cos(np.radians(gx.dec)), gx.de2000-gx.dec_up)
gx = gx[gx.sep2000 < 3].sort_values('phot_g_mean_mag').drop_duplicates('k')
sysm = sys_.merge(gx.drop(columns=['ra', 'dec']), on='k')
# 2MASS Ks for each system: brightest II/246 source within 4" of the catalogue J2000 position (CfA VizieR mirror)
from astroquery.vizier import Vizier
tq = pd.read_parquet(W('xm_debs_2mass.parquet')) if os.path.exists(W('xm_debs_2mass.parquet')) else viz_multi('II/246/out', ['RAJ2000', 'DEJ2000', 'Kmag', 'e_Kmag', 'Qflg'], sysm.ra.values, sysm.dec.values, 4)
tq['k'] = sysm.k.values[tq['k'].values]
tq = tq.sort_values('Kmag').drop_duplicates('k')[['k', 'Kmag', 'e_Kmag', 'Qflg']].rename(columns={'Kmag': 'ks_m', 'e_Kmag': 'ks_msigcom', 'Qflg': 'ph_qual'})
sysm = sysm.merge(tq, on='k', how='left')
print('with 2MASS Ks:', int(sysm.ks_m.notna().sum()))
print('matched to Gaia DR3 (G<14, <3" at J2000):', len(sysm))
rows = []
for _, s in sysm.iterrows():
    comp = e[e.sys == s.sys]
    if comp[['Rad', 'Teff']].isna().any().any() or not np.isfinite(s.ks_m) or not np.isfinite(s.parallax): continue
    eT = comp.e_Teff.fillna(0.02*comp.Teff).values; eR = comp.e_Rad.values
    # e_Rad in this catalogue: absolute (Rsun) when < radius, as the published values show; e.g. V421 Peg 1.584 +- 0.028
    R = comp.Rad.values[:, None]*(1 + 0*rng.standard_normal((2, NMC))) + eR[:, None]*rng.standard_normal((2, NMC))
    T = comp.Teff.values[:, None] + eT[:, None]*rng.standard_normal((2, NMC))
    Mbol = MBOL_SUN - 2.5*np.log10(R**2*(T/TSUN)**4)
    MK = Mbol - BC_K(T)
    MKs_pred = -2.5*np.log10(np.nansum(10**(-0.4*MK), axis=0)) + SYS_BC*rng.standard_normal(NMC)
    plx = s.parallax + s.parallax_error*rng.standard_normal(NMC)
    ks = s.ks_m + (s.ks_msigcom if np.isfinite(s.ks_msigcom) else 0.03)*rng.standard_normal(NMC)
    dm = ks + 5*np.log10(np.clip(plx, 1e-3, None)/100) - MKs_pred
    f = fmiss_from_dm(dm)
    # same test in Gaia G: the DR3 mean G averages ~40 epochs, so it is far less sensitive to a single in-eclipse epoch
    MG = Mbol - BC_G(T)
    MG_pred = -2.5*np.log10(np.nansum(10**(-0.4*MG), axis=0)) + SYS_BC*rng.standard_normal(NMC)
    fG = fmiss_from_dm(s.phot_g_mean_mag + 0.003*rng.standard_normal(NMC) + 5*np.log10(np.clip(plx, 1e-3, None)/100) - MG_pred)
    rows.append(dict(f_miss_G=np.nanmedian(fG), sigma_G=np.nanstd(fG), system=s.sys, source_id=s.source_id, dist_pc=1000/s.parallax, plx_over_err=s.parallax/s.parallax_error,
                     G=s.phot_g_mean_mag, ks_m=s.ks_m, ph_qual=s.ph_qual, ruwe=s.ruwe, M1=comp.Mass.values[0], M2=comp.Mass.values[1],
                     R1=comp.Rad.values[0], R2=comp.Rad.values[1], T1=comp.Teff.values[0], T2=comp.Teff.values[1],
                     bc_ok=bool(np.all(np.isfinite(BC_K(comp.Teff.values)))), f_miss=np.nanmedian(f), f_lo=np.nanpercentile(f, 16),
                     f_hi=np.nanpercentile(f, 84), sigma=np.nanstd(f)))
B = pd.DataFrame(rows)
B['near'] = (B.dist_pc < 300) & (B.plx_over_err > 10) & B.bc_ok
B.to_csv(T_('bench_debs.csv'), index=False)
summarise('(b) DEBs, all with Ks and parallax', B.f_miss.values, B.sigma.values)
Bn = B[B.near]
summarise('(b) DEBs, d<300 pc, plx/err>10, Teff in BC range', Bn.f_miss.values, Bn.sigma.values)
summarise('(b) DEBs near sample, Gaia G', Bn.f_miss_G.values, Bn.sigma_G.values)
print(Bn.sort_values('f_miss', ascending=False).head(10)[['system', 'dist_pc', 'ks_m', 'ph_qual', 'ruwe', 'f_miss', 'sigma', 'f_miss_G', 'sigma_G']].round(3).to_string())
print(Bn.sort_values('f_miss_G', ascending=False).head(10)[['system', 'dist_pc', 'G', 'ruwe', 'f_miss', 'sigma', 'f_miss_G', 'sigma_G']].round(3).to_string())

# ------------------------------------------------------------------------------------------- (c) asteroseismology
h1 = read_viz(D('huber2017_t1.tsv')); h2 = read_viz(D('huber2017_t2.tsv'))
h = h1[['KIC', 'Ksmag', 'e_Ksmag', '_RA', '_DE']].merge(h2[['KIC', 'Teff', 'e_Teff', 'feh', 'r-dir-cor', 'E_r-dir-cor', 'e_r-dir-cor',
                                                               'av-grid', 'av-dir-cor', 'Ev', 'logg']], on='KIC')
for c in h.columns: h[c] = num(h[c])
h = h.rename(columns={'r-dir-cor': 'R', 'E_r-dir-cor': 'eRu', 'e_r-dir-cor': 'eRl', '_RA': 'ra', '_DE': 'dec'})
h['k'] = np.arange(len(h))
gx = gaia_viz(h.ra.values, h.dec.values, 4, 15, cache='xm_huber_gaia.parquet')
gx = gx.sort_values('phot_g_mean_mag').drop_duplicates('k')
hm = h.merge(gx.drop(columns=['ra', 'dec']), on='k')
print(f'\nHuber+2017 seismic stars: {len(h)}; matched to Gaia DR3 (brightest G<15 within 4"): {len(hm)}')
rows = []
for _, s in hm.iterrows():
    if not (np.isfinite(s.R) and np.isfinite(s.Teff) and np.isfinite(s.parallax) and np.isfinite(s.Ksmag)): continue
    zr = rng.standard_normal(NMC); R = np.where(zr < 0, s.R + zr*s.eRl, s.R + zr*s.eRu)
    T = s.Teff + s.e_Teff*rng.standard_normal(NMC)
    av = s['av-dir-cor'] if np.isfinite(s['av-dir-cor']) else s['av-grid']
    aks = AKS_AV*np.clip(av + 0.5*max(av, 0.02)*rng.standard_normal(NMC), 0, None)      # 50% error on A_V
    MK_pred = MBOL_SUN - 2.5*np.log10(R**2*(T/TSUN)**4) - BC_K(T) + SYS_BC*rng.standard_normal(NMC)
    plx = s.parallax + s.parallax_error*rng.standard_normal(NMC)
    ks = s.Ksmag + s.e_Ksmag*rng.standard_normal(NMC)
    dm = ks - aks + 5*np.log10(np.clip(plx, 1e-3, None)/100) - MK_pred
    f = fmiss_from_dm(dm)
    rows.append(dict(G=s.phot_g_mean_mag, KIC=int(s.KIC), source_id=s.source_id, dist_pc=1000/s.parallax, plx_over_err=s.parallax/s.parallax_error,
                     Teff=s.Teff, logg=s.logg, feh=s.feh, R_seis=s.R, Av=av, ks=s.Ksmag, ruwe=s.ruwe, Ev=s.Ev,
                     f_miss=np.nanmedian(f), f_lo=np.nanpercentile(f, 16), f_hi=np.nanpercentile(f, 84), sigma=np.nanstd(f)))
C = pd.DataFrame(rows)
# zero point: BC_Ks from the dwarf table is used for giants too, so recentre on the median of each evolutionary group
C['group'] = np.where(C.logg > 3.8, 'dwarf/subgiant', 'giant')
for gname, gg in C.groupby('group'):
    zp = np.nanmedian(gg.f_miss); C.loc[gg.index, 'zp'] = zp
    print(f'seismic {gname}: N={len(gg)}  raw median f_miss={zp:+.3f} (BC/Teff-scale zero point, removed)')
C['f_miss_raw'] = C.f_miss; C['f_miss'] = 1 - (1 - C.f_miss_raw)/(1 - C.zp)
C['good'] = (C.plx_over_err > 10) & (C.ruwe < 1.4) & np.isfinite(C.f_miss) & (C.G - C.ks).between(0.3, 4.5)   # G-Ks sanity: wrong Gaia match
C.to_csv(T_('bench_seismic.csv'), index=False)
summarise('(c) seismic, plx/err>10, RUWE<1.4', C[C.good].f_miss.values, C[C.good].sigma.values)
print(C[C.good].sort_values('f_miss', ascending=False).head(10)[['KIC', 'dist_pc', 'Teff', 'logg', 'R_seis', 'ruwe', 'f_miss', 'sigma']].round(3).to_string())
