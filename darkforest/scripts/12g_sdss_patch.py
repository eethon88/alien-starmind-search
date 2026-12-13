"""Step 12g: one more short SDSS DR17 retry for the two stars that failed in step 12e."""
import sys, os, io, pickle; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import requests
R = pickle.load(open(W('round2_raw.pkl'), 'rb')); G = R['gaia'].set_index('source_id')
G['ra2000'] = G.ra - G.pmra/3.6e6*16/np.cos(np.radians(G.dec)); G['dec2000'] = G.dec - G.pmdec/3.6e6*16
for sid in [s for s, v in R['sdss_dr17'].items() if v is None]:
    r = G.loc[sid]; out = []
    for ra, dec in [(r.ra, r.dec), (r.ra2000, r.dec2000)]:
        d = 12/3600; dd = d/np.cos(np.radians(dec))
        q = f"SELECT s.specObjID, s.plate, s.mjd, s.fiberID, s.class, s.subClass, s.z, s.ra, s.dec FROM specObjAll s WHERE s.ra BETWEEN {ra-dd} AND {ra+dd} AND s.dec BETWEEN {dec-d} AND {dec+d}"
        def f(q=q):
            rr = requests.get('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch', params={'cmd': q, 'format': 'csv'}, timeout=60); rr.raise_for_status()
            txt = '\n'.join(l for l in rr.text.splitlines() if not l.startswith('#'))
            if txt.lower().startswith('error') or '<html' in txt[:200].lower(): raise RuntimeError(txt[:100])
            return pd.read_csv(io.StringIO(txt))
        t = remote(f'r2_sdss_dr17_{sid}_{ra:.4f}', f, tries=6, wait=3)
        if t is None: out = None; break
        out.append(t)
    if out is not None: R['sdss_dr17'][sid] = pd.concat(out).drop_duplicates()
    print(sid, None if out is None else len(R['sdss_dr17'][sid]))
pickle.dump(R, open(W('round2_raw.pkl'), 'wb'))
