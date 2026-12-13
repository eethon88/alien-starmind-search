"""Step 4: per-star constraints and the largest covering fraction gamma_max(T) allowed by AKARI FIS + IRAS.

Model: a swarm intercepting a fraction gamma of the intrinsic stellar luminosity re-emits it isotropically as a
blackbody of temperature T. The star is dimmed by the same fraction, so the luminosity we infer from Gaia is
L_obs = (1-gamma) L_int and the radiator luminosity is gamma/(1-gamma) * L_obs. Predicted catalogue flux in band b:
  S_b = K_b(T) F_rad(lambda_b) + K_b(T*) F_phot(lambda_b)
with K the catalogue colour corrections. For each band we take an allowed flux S_allow:
  - matched reliable detection (quality 3): S_obs * (1 + 2*err)         [observed flux + 2 sigma]
  - IRAS upper-limit flux (quality 1) at a matched IRAS source: the quoted upper limit
  - no source within the match radius: the local detection limit (peak of local log N - log S, never below the
    documented/global value)
  - unreliable flux or no coverage (e.g. IRAS FSC at |b| < 10 deg): no constraint
gamma_max(T) is the largest gamma with S_b <= S_allow in every band. With --shift dRA dDec (arcsec) all star
positions are offset to measure how many constraints come from chance alignments.
Output: work/perstar[_shift...].parquet"""
import sys, os, argparse; sys.path.insert(0, os.path.dirname(__file__))
from common import *
np.seterr(invalid="ignore", divide="ignore")
import healpy as hp
from astropy.coordinates import SkyCoord, match_coordinates_sky
import astropy.units as u
ap = argparse.ArgumentParser(); ap.add_argument('--shift', nargs=2, type=float, default=[0, 0]); ap.add_argument('--all', action='store_true')
a = ap.parse_args(); dra, ddec = a.shift
tag = '' if (dra, ddec) == (0, 0) else f'_shift{int(dra)}_{int(ddec)}'
s = pd.read_parquet(W('sample.parquet'))
s = s[s.analysis | (a.all & ~s.wd & (s.cls != 'none'))].reset_index(drop=True)
N = len(s); print('stars:', N, tag)
R_AK, R_IR_MIN = 20.0, 20.0   # AKARI match radius (arcsec); IRAS: max(error-ellipse major axis, 20")
ERR_AK = 0.20                 # AKARI total flux uncertainty (BSC release note, Table 7)
glob = pd.read_csv(W('limits_global.csv'), index_col=0).iloc[:, 0]
loc = pd.read_parquet(W('limits_healpix.parquet'))
FLOOR = {'akari_S90': 0.55,                                   # documented WIDE-S detection limit (release note Table 5)
         'iras_psc_Fnu_60': glob['iras_psc_Fnu_60_global'], 'iras_psc_Fnu_100': glob['iras_psc_Fnu_100_global'],
         'iras_fsc_Fnu_60': glob['iras_fsc_Fnu_60_global']}
pix = hp.ang2pix(8, s.ra.values, s.dec.values, lonlat=True)
def local_limit(key):
    v = loc[key].values[pix]
    return np.where(np.isfinite(v), np.maximum(v, FLOOR[key]), FLOOR[key])

def pos(ep):
    dt = ep - 2016.0
    dec = s.dec + s.pmdec.fillna(0)/3.6e6*dt + ddec/3600
    ra = s.ra + (s.pmra.fillna(0)/3.6e6*dt + dra/3600)/np.cos(np.deg2rad(s.dec))
    return SkyCoord(ra.values*u.deg, dec.values*u.deg)

LIMS = {}  # detection limits as if no source were present: key -> (limit, band, covered)
C = {}   # band -> dict(allow=array, det=bool array, lam, star K)
# ---------------- AKARI FIS BSC ----------------
ak = pd.read_parquet(W('akari.parquet'))
idx, sep, _ = match_coordinates_sky(pos(2007.0), SkyCoord(ak.ra.values*u.deg, ak.dec.values*u.deg))
m = sep.arcsec < R_AK; mk = ak.iloc[idx]
s['ak_sep'] = np.where(m, sep.arcsec, np.nan); s['ak_name'] = np.where(m, mk.objName.values, '')
for b in ['S65', 'S90', 'S140', 'S160']:
    q = mk['q_' + b].values; f = mk[b].values
    allow = np.full(N, np.inf); det = np.zeros(N, bool)
    good = m & (q == 3) & (f > 0)
    allow[good] = f[good]*(1 + 2*ERR_AK); det[good] = True
    if b == 'S90':                                            # detection is made in WIDE-S only
        LIMS['ak_S90'] = (local_limit('akari_S90'), 'S90', np.ones(N, bool))
        allow[~m] = LIMS['ak_S90'][0][~m]
    C['ak_' + b] = dict(allow=allow, det=det, band=b)
    s['ak_' + b] = np.where(good, f, np.nan)
# ---------------- IRAS PSC / FSC ----------------
for name, short in [('iras_psc', 'psc'), ('iras_fsc', 'fsc')]:
    ir = pd.read_parquet(W(name + '.parquet'))
    idx, sep, _ = match_coordinates_sky(pos(1983.5), SkyCoord(ir.ra.values*u.deg, ir.dec.values*u.deg))
    mi = ir.iloc[idx]; rad = np.maximum(mi.Major.fillna(0).values, R_IR_MIN)
    m = sep.arcsec < rad
    s[short + '_sep'] = np.where(m, sep.arcsec, np.nan); s[short + '_name'] = np.where(m, mi['name'].values, '')
    cover = np.ones(N, bool) if short == 'psc' else (np.abs(s.b.values) > 10)
    for b, lim_key in [('Fnu_60', f'{name}_Fnu_60'), ('Fnu_100', f'{name}_Fnu_100')]:
        if short == 'fsc' and b == 'Fnu_100': continue       # no quality-3 FSC 100 um fluxes in the VizieR table
        q = mi['q_' + b].values; f = mi[b].values; e = mi['e_' + b].values/100.
        allow = np.full(N, np.inf); det = np.zeros(N, bool)
        good = m & (q == 3) & (f > 0)
        allow[good] = f[good]*(1 + 2*np.sqrt(np.nan_to_num(e[good], nan=0.1)**2 + 0.10**2)); det[good] = True
        ul = m & (q == 1) & (f > 0); allow[ul] = f[ul]                     # quoted upper limit
        LIMS[f'{short}_{b}'] = (np.where(cover, local_limit(lim_key), np.inf), 'F60' if '60' in b else 'F100', cover)
        nd = ~m & cover; allow[nd] = local_limit(lim_key)[nd]
        key = f'{short}_{b}'; C[key] = dict(allow=allow, det=det, band='F60' if '60' in b else 'F100')
        s[key] = np.where(good, f, np.nan); s[key + '_ul'] = np.where(ul, f, np.nan)
# ---------------- photosphere and gamma_max(T) ----------------
def phot(lam):   # Jy at lam (um): RJ from Ks if available, else Teff blackbody scaled to Fbol_obs
    rj = s.Fks_Jy.values*(2.16/lam)**2
    bb = s.Fbol_obs.values*bb_fraction_per_Hz(lam, s.Teff.fillna(3500).values)/1e-26
    return np.where(np.isfinite(rj), rj, bb)
Tstar = s.Teff.fillna(3500).values
s['any_det'] = np.zeros(N, bool)
for key, cdat in C.items(): s['any_det'] |= cdat['det']
for T in TGRID:
    xmin = np.full(N, np.inf); xmin_nd = np.full(N, np.inf)
    for key, cdat in C.items():
        band = cdat['band']; lam = LAMC[band]
        P = phot(lam)*np.interp(np.log10(Tstar), np.log10(np.array([3000, 10000.])), Kband(band, [3000, 10000]))
        A = s.Fbol_obs.values*bb_fraction_per_Hz(lam, T)*Kband(band, T)[0]/1e-26       # Jy per unit gamma/(1-gamma)
        x = np.maximum(cdat['allow'] - P, 0)/A
        xmin = np.minimum(xmin, x)
        xmin_nd = np.minimum(xmin_nd, np.where(cdat['det'], np.inf, x))
    xdet = np.full(N, np.inf)        # testability threshold: the gamma at which the swarm would exceed the flux
    for key, cdat in C.items():      # limits that apply if no source were present (local limit, or IRAS upper limit)
        band = cdat['band']; lam = LAMC[band]
        lim = cdat['allow'].copy()
        lim[cdat['det']] = LIMS[key][0][cdat['det']] if key in LIMS else np.inf
        P = phot(lam)*np.interp(np.log10(Tstar), np.log10(np.array([3000, 10000.])), Kband(band, [3000, 10000]))
        A = s.Fbol_obs.values*bb_fraction_per_Hz(lam, T)*Kband(band, T)[0]/1e-26
        xdet = np.minimum(xdet, np.maximum(lim - P, 0)/A)
    s[f'gdet_{int(T)}'] = np.where(np.isfinite(xdet), xdet/(1 + xdet), 1.0)
    s[f'gmax_{int(T)}'] = np.where(np.isfinite(xmin), xmin/(1 + xmin), 1.0)
    s[f'gmax_nd_{int(T)}'] = np.where(np.isfinite(xmin_nd), xmin_nd/(1 + xmin_nd), 1.0)   # from limits only
s.to_parquet(W(f'perstar{"_all" if a.all else ""}{tag}.parquet'))
print('stars with any reliable far-IR detection matched:', int(s.any_det.sum()))
for T in [20, 50, 100, 150]:
    gm = s[f'gmax_{T}']; print(f'T={T:3d} K: median gamma_max {gm.median():.3g}; stars with gamma_max<0.9: {int((gm<0.9).sum())}; <0.1: {int((gm<0.1).sum())}; <0.01: {int((gm<0.01).sum())}')
