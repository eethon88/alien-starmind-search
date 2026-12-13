import sys, os, pickle; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import pyvo
ESA = 'https://gea.esac.esa.int/tap-server/tap'
def tap(q, maxrec=20000):
    t = pyvo.dal.TAPService(ESA).run_sync(q, maxrec=maxrec).to_table().to_pandas()
    for c in t.columns:
        if t[c].dtype == object: t[c] = t[c].apply(lambda v: v.decode() if isinstance(v, bytes) else v)
    return t
R = pickle.load(open(W('round2_dr4.pkl'), 'rb'))
d4 = [int(s) for s in R['nbhd'].source_id.unique()]; IN4 = ','.join(map(str, d4)); out = {}
cols = remote('r2d_gbms_cols', lambda: tap("SELECT column_name FROM tap_schema.columns WHERE table_name='gaiadr4.gbms'", 500))
out['gbms_cols'] = cols.column_name.tolist() if cols is not None else None; print(out['gbms_cols'])
want = [c for c in ['source_id','dr3_source_id','clean','abridged','radial_velocity','radial_velocity_uncertainty','nongaia_radial_velocity_origin','u_med','v_med','w_med','eccentricity','apocentric_distance','max_vertical_excursion','banyan_best_hyp','banyan_best_group_prob','mg_r_med_geo','r_med_geo','inconsistent_ap','astrometric_quality_index','from_nss','corrected_excess_flux','corrected_excess_flux_sigma'] if out['gbms_cols'] and c in out['gbms_cols']]
out['gbms'] = remote('r2d_gbms_rows', lambda: tap(f"SELECT {', '.join(want)} FROM gaiadr4.gbms WHERE source_id IN ({IN4})"))
out['optical_pair'] = remote('r2d_optpair', lambda: tap(f"SELECT * FROM gaiadr4.optical_pair WHERE source_id IN ({IN4})"))
out['nss_mult'] = remote('r2d_nssmult', lambda: tap(f"SELECT source_id, related_sources, number_of_pairs FROM gaiadr4.nss_multiplicity WHERE source_id IN ({IN4})"))
vs = [c for c in ['source_id','in_vari_flaring_star','in_vari_rotation_modulation','in_vari_eclipsing_binary','in_vari_short_timescale','in_vari_unsupervised','in_vari_long_period_variable','in_vari_yso','in_vari_pms_oscillator','in_vari_planetary_transit']]
out['vari'] = remote('r2d_vari', lambda: tap(f"SELECT {', '.join(vs)} FROM gaiadr4.vari_summary WHERE source_id IN ({IN4})"))
pickle.dump(out, open(W('round2_dr4_extra.pkl'), 'wb'))
for k, v in out.items():
    if k != 'gbms_cols': print('##', k); print(None if v is None else v.round(3).T.to_string()[:3500])
