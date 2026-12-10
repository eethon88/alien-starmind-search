"""Round 2, step 3: fetch NEOWISE-R single-exposure photometry (IRSA TAP neowiser_p1bs_psd, 2013-2024)
and ZTF DR light curves (IRSA ZTF API, 2018-) for a target list. Positions propagated to ~2019 with Gaia PM.
Usage: python 03_lightcurves.py targets.csv   (columns: source_id, ra, dec, pmra, pmdec)"""
import pandas as pd, numpy as np, requests, io, os, sys, time
from concurrent.futures import ThreadPoolExecutor
TAP = 'https://irsa.ipac.caltech.edu/TAP/sync'
ZTF = 'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'
def pos(r, epoch):
    dt = epoch - 2016.0
    dec = r.dec + (0 if pd.isna(r.pmdec) else r.pmdec)/3.6e6*dt
    ra = r.ra + (0 if pd.isna(r.pmra) else r.pmra)/3.6e6*dt/np.cos(np.deg2rad(r.dec))
    return ra, dec
def neowise(r):
    fn = f'neowise/{r.source_id}.csv'
    if os.path.exists(fn): return
    ra, dec = pos(r, 2019.0); pm = np.hypot(r.pmra or 0, r.pmdec or 0)/1000
    rad = (3.0 + pm*5.5)/3600
    q = f"""SELECT ra, dec, mjd, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, cc_flags, nb, na, moon_masked, qi_fact, saa_sep
            FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra},{dec},{rad}))=1"""
    for a in range(3):
        try:
            t = requests.post(TAP, data={'QUERY': q, 'FORMAT': 'csv'}, timeout=600).text
            if t.startswith('ra,'): open(fn, 'w').write(t); print('neowise', r.source_id, t.count('\n')-1, flush=True); return
        except Exception as e: pass
        time.sleep(5)
    print('neowise FAIL', r.source_id, flush=True)
def ztf(r):
    fn = f'ztf/{r.source_id}.csv'
    if os.path.exists(fn) or r.dec < -30: return
    ra, dec = pos(r, 2020.5)
    try:
        t = requests.get(ZTF, params={'POS': f'CIRCLE {ra} {dec} 0.0014', 'FORMAT': 'csv'}, timeout=300).text
        if t.startswith('oid'): open(fn, 'w').write(t); print('ztf', r.source_id, t.count('\n')-1, flush=True)
    except Exception as e: print('ztf FAIL', r.source_id, e, flush=True)
if __name__ == '__main__':
    tg = pd.read_csv(sys.argv[1])
    rows = [r for _, r in tg.iterrows()]
    with ThreadPoolExecutor(4) as ex: list(ex.map(ztf, rows))
    with ThreadPoolExecutor(int(os.environ.get("NW",8))) as ex: list(ex.map(neowise, rows))
    print('DONE')
