"""Step 12c: comparison samples for round-2 vetting.
(a) DR4 GSP-Phot [M/H], Teff and XP-based Zhang & Green 2025 [Fe/H] for all 1,648 vetted stars (explained subdwarf classes vs the 22);
(b) DR4 per-epoch G-flux scatter (all_source_photometry) for the 247 quiet K stars and 710 matched controls.
Output: work/round2_cmp.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import pyvo
ESA = 'https://gea.esac.esa.int/tap-server/tap'; GAVO = 'https://dc.g-vo.org/tap'
def tap(url, q, maxrec=50000):
    t = pyvo.dal.TAPService(url).run_sync(q, maxrec=maxrec).to_table().to_pandas()
    for c in t.columns:
        if t[c].dtype == object: t[c] = t[c].apply(lambda v: v.decode() if isinstance(v, bytes) else v)
    return t
def chunks(ids, n=250):
    for i in range(0, len(ids), n): yield i, ids[i:i+n]
def run(tag, ids, qfun, url=ESA):
    out = []
    for i, ch in chunks(ids):
        IN = ','.join(map(str, ch)); t = remote(f'r2c_{tag}_{len(ids)}_{i}', lambda: tap(url, qfun(IN)), tries=5, wait=15)
        if t is None: print(tag, 'chunk', i, 'DOWN'); continue
        out.append(t)
    return pd.concat(out) if out else None
R = {}
v = pd.read_csv(T_('candidates_vetted.csv')); vid = [int(s) for s in v.source_id]
qt = pd.read_csv(T_('too_quiet.csv')); ctl = pd.read_csv(W('quiet_controls.csv'))
qid = [int(s) for s in qt.source_id]; cid = [int(s) for s in ctl.source_id]
print('a: vetted', len(vid), flush=True)
R['v_nbhd'] = run('vnb', vid, lambda IN: f'SELECT source_id, dr3_source_id, probable_match FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({IN})')
if R['v_nbhd'] is not None:
    d4 = [int(s) for s in R['v_nbhd'].source_id.unique()]
    R['v_gs'] = run('vgs', d4, lambda IN: f'SELECT source_id, parallax, parallax_error, ruwe, phot_g_mean_mag, bp_rp, radial_velocity, radial_velocity_error, teff, mh, logg, distance_gspphot, ipd_frac_multi_peak, phot_variable_flag FROM gaiadr4.gaia_source WHERE source_id IN ({IN})')
R['v_xp2'] = run('vxp2', vid, lambda IN: f'SELECT source_id, teff, fe_h, logg, err_fe_h, mod_parallax, quality_flags, feh_confidence FROM xpparams2.main WHERE source_id IN ({IN})', GAVO)
pickle.dump(R, open(W('round2_cmp.pkl'), 'wb'))
print('b: quiet', len(qid), 'controls', len(cid), flush=True)
allq = qid + cid
R['q_nbhd'] = run('qnb', allq, lambda IN: f'SELECT source_id, dr3_source_id, probable_match FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({IN})')
if R['q_nbhd'] is not None:
    d4 = [int(s) for s in R['q_nbhd'].source_id.unique()]
    R['q_ph'] = run('qph', d4, lambda IN: f'SELECT source_id, phot_g_mean_flux, phot_g_flux_standard_deviation, phot_g_flux_mad, phot_g_n_obs, phot_g_const_prob, phot_g_mean_mag FROM gaiadr4.all_source_photometry WHERE source_id IN ({IN})')
pickle.dump(R, open(W('round2_cmp.pkl'), 'wb')); print('DONE')
