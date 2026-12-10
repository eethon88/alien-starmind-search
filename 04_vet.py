"""Step 4: vet the top candidates.
 - SIMBAD (CfA mirror TAP; CDS Strasbourg was down on 2026-12-09): main id, object types, spectral type, nbref
 - radio counterparts within 15" (NVSS VIII/65, FIRST VIII/92) via the CfA VizieR mirror -- the Ren et al. 2024 test
 - Gaia DR3 neighbours within 10" (blends feeding the 6-12" WISE beam)
 - AllWISE neighbours within 15" (IRSA TAP)"""
import pandas as pd, numpy as np, requests, io, time, sys
from astroquery.gaia import Gaia
SIMBAD = 'https://simbad.cfa.harvard.edu/simbad/sim-tap/sync'
VIZ = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def simbad(ids):
    out = []
    for i in range(0, len(ids), 200):
        lst = ",".join(f"'Gaia DR3 {s}'" for s in ids[i:i+200])
        q = f"""SELECT i.id, b.main_id, b.otype, b.sp_type, b.nbref, a.otypes FROM ident AS i
                JOIN basic AS b ON b.oid = i.oidref LEFT JOIN alltypes AS a ON a.oidref = i.oidref WHERE i.id IN ({lst})"""
        r = requests.post(SIMBAD, data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q}, timeout=120)
        out.append(pd.read_csv(io.StringIO(r.text)))
    d = pd.concat(out); d['source_id'] = d['id'].str.replace('Gaia DR3 ','').astype('int64')
    return d.drop(columns='id')
def viz_cone(cat, ra, dec, r_arcsec):
    p = {'-source':cat, '-c':f'{ra} {dec:+}', '-c.rs':r_arcsec, '-out.add':'_r', '-out.max':50}
    t = requests.get(VIZ, params=p, timeout=60).text
    lines = [l for l in t.splitlines() if l and not l.startswith('#')]
    if len(lines) <= 3: return pd.DataFrame()
    hdr = lines[0].split('\t'); return pd.DataFrame([l.split('\t') for l in lines[3:]], columns=hdr)
from astropy.coordinates import SkyCoord
import astropy.units as u
def radio(ra, dec):
    """radio sources within 15 arcsec in NVSS and FIRST; separation computed from catalogue positions."""
    hits = []; c0 = SkyCoord(ra*u.deg, dec*u.deg)
    for name, cat, fcol in [('NVSS','VIII/65/nvss','S1.4'), ('FIRST','VIII/92/first14','Fint')]:
        d = viz_cone(cat, ra, dec, 15)
        for _, r in d.iterrows():
            c = SkyCoord(r['RAJ2000'], r['DEJ2000'], unit=(u.hourangle, u.deg))
            sep = c0.separation(c).arcsec
            if sep <= 15: hits.append(f"{name} {sep:.1f}\" {r.get(fcol,'').strip()} mJy")
    return '; '.join(hits)
def gaia_neigh(ra, dec, sid):
    q = f"""SELECT source_id, phot_g_mean_mag, DISTANCE(POINT({ra},{dec}), POINT(ra,dec))*3600 AS sep
            FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},{10/3600}))"""
    t = Gaia.launch_job(q).get_results().to_pandas(); t = t[t.source_id != sid]
    return len(t), (f"{t.sep.min():.1f}\" G={t.loc[t.sep.idxmin(),'phot_g_mean_mag']:.1f}" if len(t) else '')
if __name__ == '__main__':
    top = pd.read_csv('data/shortlist.csv')
    s = simbad(top.source_id.tolist())
    top = top.drop(columns=[c for c in ['main_id','otype','sp_type','nbref','otypes'] if c in top]).merge(s, on='source_id', how='left')
    rad, gn, gnd = [], [], []
    for _, r in top.iterrows():
        try: rad.append(radio(r.ra, r.dec))
        except Exception as e: rad.append(f'err {e}')
        try: n, d = gaia_neigh(r.ra, r.dec, r.source_id)
        except Exception as e: n, d = -1, str(e)
        gn.append(n); gnd.append(d); time.sleep(0.3)
    top['radio_15as'] = rad; top['gaia_nb_10as'] = gn; top['gaia_nb_nearest'] = gnd
    top.to_csv('data/shortlist_vetted.csv', index=False); print(top.head(40).to_string())
