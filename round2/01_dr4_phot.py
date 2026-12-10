"""Round 2, step 1: Gaia DR4 photometric summary statistics for the round-1 100 pc sample (DR3 source_ids;
~96% carry the same id in DR4). Pulls Abbe value (trend vs noise), scatter, Stetson index from
gaiadr4.all_source_photometry (flags for the shortlist are fetched separately: the join timed out). Chunks of 5000 ids, cached."""
import pandas as pd, numpy as np, time, os, sys
from astroquery.gaia import Gaia
from concurrent.futures import ThreadPoolExecutor
g = pd.read_csv('../data/gaia.csv.gz', usecols=['source_id'])
ids = g.source_id.values; CH = 5000
def run(i):
    fn = f'chunks/dr4_{i:03d}.csv.gz'
    if os.path.exists(fn): return
    sub = ids[i*CH:(i+1)*CH]
    q = f"""SELECT p.source_id, p.phot_g_mean_mag AS g4, p.bp_rp AS bprp4, p.phot_g_n_obs AS g_nobs, p.phot_g_abbe_value AS g_abbe,
      p.phot_g_stetson_index AS g_stetson, p.phot_g_const_prob AS g_constp, p.phot_g_flux_standard_deviation AS g_fsd,
      p.phot_g_mean_flux AS g_flux, p.phot_g_mean_flux_error AS g_ferr, p.phot_g_flux_skewness AS g_skew,
      p.phot_bp_abbe_value AS bp_abbe, p.phot_rp_abbe_value AS rp_abbe, p.phot_bp_flux_standard_deviation AS bp_fsd, p.phot_bp_mean_flux AS bp_flux,
      p.phot_rp_flux_standard_deviation AS rp_fsd, p.phot_rp_mean_flux AS rp_flux, p.unreliable_g
      FROM gaiadr4.all_source_photometry AS p
      WHERE p.source_id IN ({','.join(map(str, sub))})"""
    for a in range(3):
        try:
            r = Gaia.launch_job_async(q).get_results().to_pandas(); r.to_csv(fn, index=False); print(i, len(r), flush=True); return
        except Exception as e:
            print('retry', i, str(e)[:100], flush=True); time.sleep(10)
n = int(np.ceil(len(ids)/CH))
with ThreadPoolExecutor(3) as ex: list(ex.map(run, range(n)))
df = pd.concat([pd.read_csv(f'chunks/dr4_{i:03d}.csv.gz') for i in range(n) if os.path.exists(f'chunks/dr4_{i:03d}.csv.gz')])
df.to_csv('dr4_phot.csv.gz', index=False); print('TOTAL', len(df), 'of', len(ids))
