"""Step 12e: archival spectra for the 22 candidates (SDSS DR17, LAMOST DR10/DR11, DESI DR1); split from step 12 and run on its own."""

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
def step(name, fn):
    print('==', name, flush=True)
    try: R[name] = fn()
    except Exception as e: print('  STEP FAILED', repr(e)[:200]); R[name] = None
    pickle.dump(R, open(W('round2_raw.pkl'), 'wb'))


R = pickle.load(open(W('round2_raw.pkl'), 'rb'))
G = R['gaia'].set_index('source_id')
G['ra2000'] = G.ra - G.pmra/3.6e6*16/np.cos(np.radians(G.dec)); G['dec2000'] = G.dec - G.pmdec/3.6e6*16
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
print('DONE')
