"""Step 9: export the per-star limits for the analysis sample -> tables/perstar_limits.csv.gz
gmax_T: largest covering fraction allowed by the AKARI/IRAS data at radiator temperature T (1 = unconstrained);
gdet_T: testability threshold (smallest gamma that would have been detected with no source present)."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
s = pd.read_parquet(W('perstar.parquet'))
cols = ['source_id', 'ra', 'dec', 'l', 'b', 'dist_pc', 'phot_g_mean_mag', 'bp_rp', 'ks_m', 'MG', 'Teff', 'SpT_col', 'cls', 'L_obs',
        'ak_name', 'ak_sep', 'ak_S90', 'psc_name', 'psc_sep', 'psc_Fnu_60', 'psc_Fnu_100', 'fsc_name', 'fsc_sep', 'fsc_Fnu_60', 'any_det']
cols += [f'gmax_{int(T)}' for T in TGRID] + [f'gdet_{int(T)}' for T in TGRID]
o = s[cols].copy()
for T in TGRID: o[f'gmax_{int(T)}'] = o[f'gmax_{int(T)}'].clip(upper=1); o[f'gdet_{int(T)}'] = o[f'gdet_{int(T)}'].clip(upper=1)
o.to_csv(T_('perstar_limits.csv.gz'), index=False, float_format='%.4g', compression='gzip')
print(len(o), 'rows ->', T_('perstar_limits.csv.gz'), os.path.getsize(T_('perstar_limits.csv.gz'))//1024, 'kB')
