"""Step 1: pull nearby Gaia DR3 stars (<100 pc, parallax/error > 10) plus their 2MASS + AllWISE photometry
via Gaia's precomputed best-neighbour cross-matches. Three separate queries merged locally (a combined
LEFT JOIN query timed out), each split into source_id chunks because the anonymous archive caps results
at 50,000 rows per job."""
from astroquery.gaia import Gaia
import time, sys, pandas as pd, numpy as np
W = "g.parallax > 10 AND g.parallax_over_error > 10"
Q = {
'gaia': """SELECT g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.pmra, g.pmdec,
 g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.bp_rp,
 g.phot_g_mean_flux_over_error, g.phot_bp_rp_excess_factor, g.ruwe, g.ipd_frac_multi_peak,
 g.ipd_gof_harmonic_amplitude, g.non_single_star, g.phot_variable_flag, g.teff_gspphot
 FROM gaiadr3.gaia_source AS g WHERE {W}""",
'allwise': """SELECT g.source_id, aw.w1mpro, aw.w1mpro_error, aw.w2mpro, aw.w2mpro_error, aw.w3mpro, aw.w3mpro_error,
 aw.w4mpro, aw.w4mpro_error, aw.cc_flags, aw.ext_flag, aw.ph_qual AS aw_qual, aw.designation AS allwise_name,
 awb.angular_distance AS aw_sep, awb.number_of_neighbours AS aw_nn, awb.number_of_mates AS aw_mates
 FROM gaiadr3.gaia_source AS g
 JOIN gaiadr3.allwise_best_neighbour AS awb ON awb.source_id = g.source_id
 JOIN gaiadr1.allwise_original_valid AS aw ON aw.allwise_oid = awb.allwise_oid WHERE {W}""",
'tmass': """SELECT g.source_id, tm.j_m, tm.j_msigcom, tm.h_m, tm.h_msigcom, tm.ks_m, tm.ks_msigcom, tm.ph_qual AS tm_qual
 FROM gaiadr3.gaia_source AS g
 JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tmb ON tmb.source_id = g.source_id
 JOIN gaiadr1.tmass_original_valid AS tm ON tm.designation = tmb.original_ext_source_id WHERE {W}""",
}
NCH = 24
k = sys.argv[1]
parts = []
import os
os.makedirs('data/chunks', exist_ok=True)
def run(lo, hi, depth=0):
    fn = f'data/chunks/{k}_{lo}_{hi}.csv.gz'
    if os.path.exists(fn):
        parts.append(pd.read_csv(fn)); return
    w = W + f" AND g.source_id >= {lo} AND g.source_id < {hi}"
    t = None
    for attempt in range(1):
        try:
            t = Gaia.launch_job_async(Q[k].format(W=w)).get_results().to_pandas(); break
        except Exception as e:
            print('retry', lo, hi, e, flush=True); time.sleep(10)
    if t is None or len(t) >= 50000:   # failed or hit the cap: split the range in two
        mid = (lo+hi)//2; run(lo, mid, depth+1); run(mid, hi, depth+1); return
    t.to_csv(fn, index=False); parts.append(t); print(k, lo, hi, len(t), flush=True)
edges = np.linspace(0, 6.92e18, NCH+1).astype(np.int64)
for i in range(NCH): run(int(edges[i]), int(edges[i+1]))
df = pd.concat(parts).drop_duplicates('source_id')
df.to_csv(f'data/{k}.csv.gz', index=False); print(k, 'TOTAL', len(df))
