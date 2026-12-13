"""Step 12f: DESI DR1 check for the 22 candidates (box queries on Data Lab)."""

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
def desi(sid):
    """DESI DR1 via plain RA/Dec box queries (Data Lab's spatial ADQL functions fail intermittently); trimmed to 10 arcsec here."""
    r = G.loc[sid]; out = {}
    for tag, ra, dec in [('J2016', r.ra, r.dec), ('J2000', r.ra2000, r.dec2000)]:
        d = 10/3600; dd = d/np.cos(np.radians(dec))
        q = f"SELECT targetid, mean_fiber_ra, mean_fiber_dec, spectype, z, zwarn, survey, program, coadd_exptime FROM desi_dr1.zpix WHERE mean_fiber_ra BETWEEN {ra-dd} AND {ra+dd} AND mean_fiber_dec BETWEEN {dec-d} AND {dec+d}"
        t = remote(f'r2_desibox_zpix_{sid}_{tag}', lambda q=q: tap(DL, q), tries=8, wait=15)
        if t is None: return None
        out[tag] = t
    q = f"SELECT targetid, source_id, teff, logg, feh, feh_err, vrad, snr_med, rvs_warn, success FROM desi_dr1.mws WHERE source_id = {sid}"
    out['mws'] = remote(f'r2_desi_mws_{sid}', lambda: tap(DL, q), tries=8, wait=15)
    q = f"SELECT tileid, tilera, tiledec, program, survey, obsstatus FROM desi_dr1.tile WHERE tilera BETWEEN {r.ra-3} AND {r.ra+3} AND tiledec BETWEEN {r.dec-1.8} AND {r.dec+1.8}"
    out['tiles'] = remote(f'r2_desibox_tile_{sid}', lambda: tap(DL, q), tries=8, wait=15)
    return out
step('desi', lambda: {s: desi(s) for s in ids})
print('DONE')
