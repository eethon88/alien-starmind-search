"""Step 12: round-2 vetting of the 22 unexplained dark-forest candidates (and the top star in detail).
Per star: extra Gaia DR3 quality columns and astrophysical parameters (ESA TAP), Gaia neighbours within 10 arcsec,
XP-derived parameters from the GAVO mirrors of Zhang, Green & Rix 2023 (xpparams) and Zhang & Green 2025 (xpparams2),
SIMBAD within 6 arcsec, VizieR cone (6 arcsec), SDSS DR17 / LAMOST DR10, DR11 / DESI DR1 (Data Lab TAP) spectra.
Every remote call goes through common.remote (retry plus cache); sources that stay down are recorded as 'DOWN', never as 'none'.
Output: work/round2_raw.pkl (everything), tables/candidates_round2_raw.csv"""
import sys, os, io, json, pickle; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import requests, pyvo
from astropy.coordinates import SkyCoord
import astropy.units as u
u22 = pd.read_csv(T_('unexplained_22.csv'))
ids = [int(s) for s in u22.source_id]
ESA = 'https://gea.esac.esa.int/tap-server/tap'; GAVO = 'https://dc.g-vo.org/tap'; DL = 'https://datalab.noirlab.edu/tap'
def tap(url, q, maxrec=20000, uploads=None):
    t = pyvo.dal.TAPService(url).run_sync(q, maxrec=maxrec).to_table().to_pandas()
    for c in t.columns:
        if t[c].dtype == object: t[c] = t[c].apply(lambda v: v.decode() if isinstance(v, bytes) else v)
    return t
R = {}
def step(name, fn):
    print('==', name, flush=True)
    try: R[name] = fn()
    except Exception as e: print('  STEP FAILED', repr(e)[:200]); R[name] = None
    pickle.dump(R, open(W('round2_raw.pkl'), 'wb'))

IN = ','.join(str(i) for i in ids)
# ---------------------------------------------------------------- 1. Gaia DR3 extra quality + astrophysical parameters
gcols = ('g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.parallax, g.parallax_error, g.astrometric_params_solved, g.astrometric_excess_noise, '
 'g.astrometric_excess_noise_sig, g.astrometric_chi2_al, g.astrometric_n_good_obs_al, g.visibility_periods_used, g.ipd_gof_harmonic_amplitude, g.ipd_frac_odd_win, '
 'g.ipd_frac_multi_peak, g.duplicated_source, g.phot_bp_rp_excess_factor, g.phot_variable_flag, g.phot_g_n_obs, g.phot_bp_mean_flux_over_error, g.phot_rp_mean_flux_over_error, '
 'g.non_single_star, g.rv_nb_transits, g.rv_chisq_pvalue, g.rv_amplitude_robust, g.vbroad, g.has_xp_continuous, g.has_rvs, g.in_qso_candidates, g.in_galaxy_candidates, '
 'g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, '
 'a.classprob_dsc_combmod_star, a.classprob_dsc_combmod_binarystar, a.classprob_dsc_combmod_whitedwarf, a.classprob_dsc_specmod_binarystar, '
 'a.teff_gspphot, a.logg_gspphot, a.mh_gspphot, a.ew_espels_halpha, a.spectraltype_esphs, a.teff_esphs, a.mh_gspspec, a.teff_gspspec')
step('gaia', lambda: remote('r2_gaia_22', lambda: tap(ESA, f'SELECT {gcols} FROM gaiadr3.gaia_source AS g LEFT JOIN gaiadr3.astrophysical_parameters AS a USING (source_id) WHERE g.source_id IN ({IN})')))
G = R['gaia']
if G is None: sys.exit('Gaia ESA TAP down')
G = G.set_index('source_id')
# ---------------------------------------------------------------- 2. Gaia neighbours within 10 arcsec
def nbrs(sid):
    r = G.loc[sid]
    q = (f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error, pmra, pmdec, ruwe, "
         f"3600*DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {r.ra}, {r.dec})) AS sep_arcsec FROM gaiadr3.gaia_source "
         f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r.ra}, {r.dec}, {10/3600})) AND source_id <> {sid}")
    return remote(f'r2_nb_{sid}', lambda: tap(ESA, q))
step('nbrs', lambda: {s: nbrs(s) for s in ids})
# ---------------------------------------------------------------- 3. XP-derived parameters (GAVO mirrors)
def xpp(tab):
    return remote(f'r2_{tab.replace(".", "_")}_22', lambda: tap(GAVO, f'SELECT * FROM {tab} WHERE source_id IN ({IN})'))
step('xpparams', lambda: xpp('xpparams.main')); step('xpparams2', lambda: xpp('xpparams2.main'))
# ---------------------------------------------------------------- 4. positions: Gaia epoch 2016.0 and back-propagated to J2000
G['ra2000'] = G.ra - G.pmra/3.6e6*16/np.cos(np.radians(G.dec)); G['dec2000'] = G.dec - G.pmdec/3.6e6*16
# ---------------------------------------------------------------- 5. SIMBAD (CfA TAP mirror) within 6 arcsec of either position
SIM = 'https://simbad.cfa.harvard.edu/simbad/sim-tap/sync'
def simbad(sid):
    r = G.loc[sid]; out = []
    for ra, dec, tag in [(r.ra, r.dec, 'J2016'), (r.ra2000, r.dec2000, 'J2000')]:
        q = (f"SELECT main_id, otype, sp_type, nbref, ra, dec, 3600*DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) AS sep FROM basic "
             f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {6/3600}))")
        def f(q=q):
            rr = requests.post(SIM, data={'request': 'doQuery', 'lang': 'adql', 'format': 'csv', 'query': q}, timeout=120); rr.raise_for_status()
            return pd.read_csv(io.StringIO(rr.text))
        t = remote(f'r2_simbad_{sid}_{tag}', f)
        if t is not None and len(t): t['epoch'] = tag; out.append(t)
        elif t is None: return None
    return pd.concat(out).drop_duplicates('main_id') if out else pd.DataFrame()
step('simbad', lambda: {s: simbad(s) for s in ids})
# ---------------------------------------------------------------- 6. VizieR: curated spectroscopic / subdwarf catalogues within 6 arcsec (CfA mirror).
# (An all-catalogue cone around each star timed out with HTTP 504 on 13 Dec 2026, so only these catalogues are checked.)
from astroquery.vizier import Vizier
VCATS = ['III/286', 'V/164', 'III/283', 'J/AJ/142/138', 'V/149/sdss12']
def vizcone(sid):
    r = G.loc[sid]; out = {}
    for cat in VCATS:
        def q(cat=cat):
            v = Vizier(columns=['*'], row_limit=20, timeout=120); v.VIZIER_SERVER = 'vizier.cfa.harvard.edu'
            n = 0
            for ra, dec in [(r.ra, r.dec), (r.ra2000, r.dec2000)]:
                res = v.query_region(SkyCoord(ra, dec, unit='deg'), radius=6*u.arcsec, catalog=cat)
                n += sum(len(res[k]) for k in res.keys())
            return pd.DataFrame({'n': [n]})
        t = remote(f'r2_vizc_{cat.replace("/", "_")}_{sid}', q, tries=2, wait=5)
        out[cat] = None if t is None else int(t.n.iloc[0])
    return out
step('viz', lambda: {s: vizcone(s) for s in ids})
# ---------------------------------------------------------------- 7. spectra archives
def sdss(sid, dr):
    r = G.loc[sid]; out = []
    for ra, dec in [(r.ra, r.dec), (r.ra2000, r.dec2000)]:
        d = 12/3600; dd = d/np.cos(np.radians(dec))
        q = (f"SELECT s.specObjID, s.plate, s.mjd, s.fiberID, s.class, s.subClass, s.z, s.ra, s.dec FROM specObjAll s WHERE s.ra BETWEEN {ra-dd} AND {ra+dd} AND s.dec BETWEEN {dec-d} AND {dec+d}")
        def f(q=q):
            rr = requests.get(f'https://skyserver.sdss.org/{dr}/SkyServerWS/SearchTools/SqlSearch', params={'cmd': q, 'format': 'csv'}, timeout=120); rr.raise_for_status()
            txt = '\n'.join(l for l in rr.text.splitlines() if not l.startswith('#'))
            if txt.lower().startswith('error') or '<html' in txt[:200].lower(): raise RuntimeError(txt[:100])
            return pd.read_csv(io.StringIO(txt))
        t = remote(f'r2_sdss_{dr}_{sid}_{ra:.4f}', f, tries=3, wait=5)
        if t is None: return None
        out.append(t)
    return pd.concat(out).drop_duplicates() if out else pd.DataFrame()
step('sdss_dr17', lambda: {s: sdss(s, 'dr17') for s in ids})
def lamost(sid, rel):
    r = G.loc[sid]; out = []
    for ra, dec in [(r.ra, r.dec), (r.ra2000, r.dec2000)]:
        url = f'https://www.lamost.org/{rel}/voservice/conesearch'
        def f(url=url, ra=ra, dec=dec):
            rr = requests.get(url, params={'ra': ra, 'dec': dec, 'sr': 8/3600}, timeout=90); rr.raise_for_status()
            txt = rr.text
            if '<TR>' not in txt.upper(): return pd.DataFrame({'n': [0]})
            return pd.DataFrame({'n': [txt.upper().count('<TR>')], 'raw': [txt[:400]]})
        t = remote(f'r2_lamost_{rel.replace("/", "_")}_{sid}_{ra:.4f}', f, tries=3, wait=5)
        if t is None: return None
        out.append(t)
    return pd.concat(out)
step('lamost_dr10', lambda: {s: lamost(s, 'dr10/v2.0') for s in ids})
step('lamost_dr11', lambda: {s: lamost(s, 'dr11/v1.0') for s in ids})
def desi(sid):
    r = G.loc[sid]; out = {}
    for tag, ra, dec in [('J2016', r.ra, r.dec), ('J2000', r.ra2000, r.dec2000)]:
        q = f"SELECT targetid, mean_fiber_ra, mean_fiber_dec, spectype, z, zwarn, survey, program, coadd_exptime FROM desi_dr1.zpix WHERE 1=CONTAINS(POINT('ICRS', mean_fiber_ra, mean_fiber_dec), CIRCLE('ICRS', {ra}, {dec}, {10/3600}))"
        t = remote(f'r2_desi_zpix_{sid}_{tag}', lambda q=q: tap(DL, q), tries=4, wait=10)
        if t is None: return None
        out[tag] = t
    q = f"SELECT targetid, source_id, teff, logg, feh, feh_err, vrad, snr_med, rvs_warn, success FROM desi_dr1.mws WHERE source_id = {sid}"
    m = remote(f'r2_desi_mws_{sid}', lambda: tap(DL, q), tries=4, wait=10)
    q = f"SELECT tileid, tilera, tiledec, program, survey, obsstatus, 3600*DISTANCE(POINT('ICRS', tilera, tiledec), POINT('ICRS', {r.ra}, {r.dec})) AS sep FROM desi_dr1.tile WHERE 1=CONTAINS(POINT('ICRS', tilera, tiledec), CIRCLE('ICRS', {r.ra}, {r.dec}, 1.7))"
    tl = remote(f'r2_desi_tile_{sid}', lambda: tap(DL, q), tries=4, wait=10)
    out['mws'] = m; out['tiles'] = tl
    return out
step('desi', lambda: {s: desi(s) for s in ids})
G.to_pickle(W('round2_gaia.pkl'))
print('DONE')
