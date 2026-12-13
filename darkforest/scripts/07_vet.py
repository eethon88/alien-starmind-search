"""Step 7: vet the missing-light candidates and assign the most likely mundane explanation.
CMD candidates: clean sample (GCNS, plx/err > 20), z > 3 below the ridge, no IR excess. SIMBAD via the CfA TAP mirror.
Order of explanations: SIMBAD class -> halo-like kinematics (v_tan > 100 km/s: metal-poor subdwarf) -> low GSP-Spec/GSP-Phot [M/H]
-> close to the white-dwarf divider with a blue excess (WD+M pair) -> faint (G > 18.5: noisy BP/RP colour) -> not grey (Ks vs G) -> none.
Outputs: tables/candidates_vetted.csv, tables/top_candidates.csv, work/07.log"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import requests
df = pd.read_parquet(W('cmd.parquet'))
c = df[df.cand_clean & ~df.irx_any].copy()
g = pd.read_csv(T_('grey_test.csv'))[['source_id'] + [k for k in ['xp_slope', 'xp_slope_ctl_sd', 'xp_grey'] if k in pd.read_csv(T_('grey_test.csv'), nrows=1)]]
c = c.merge(g, on='source_id', how='left')
bb = pd.read_csv(T_('blackbody_like.csv'))
c['bb_like'] = c.source_id.isin(bb.source_id)
c['vtot'] = np.where(c.radial_velocity.notna(), np.hypot(c.vtan, c.radial_velocity), c.vtan)   # heliocentric; RV from Gaia DR3 where measured
c['grey_ok'] = (c.dKs - c.dMG).abs() < np.maximum(0.10, 0.10*c.dMG)
c = c.sort_values('z', ascending=False)
TAP = 'https://simbad.cfa.harvard.edu/simbad/sim-tap/sync'
def tap(q):
    r = requests.post(TAP, data={'request': 'doQuery', 'lang': 'adql', 'format': 'csv', 'query': q}, timeout=300); r.raise_for_status()
    import io; return pd.read_csv(io.StringIO(r.text))
sb = []
for i0 in range(0, len(c), 300):
    ids = "','".join(f'Gaia DR3 {s}' for s in c.source_id.iloc[i0:i0+300])
    t = remote(f'simbad_{len(c)}_{i0}', lambda: tap(f"SELECT i.id AS gaia, b.main_id, b.otype, b.sp_type, b.nbref FROM ident AS i JOIN basic AS b ON i.oidref = b.oid WHERE i.id IN ('{ids}')"))
    if t is not None: sb.append(t)
if sb:
    sb = pd.concat(sb); sb['source_id'] = sb.gaia.str.replace('Gaia DR3 ', '').astype('int64')
    c = c.merge(sb.drop(columns='gaia'), on='source_id', how='left')
else:
    print('SIMBAD unavailable'); c['main_id'] = c['otype'] = c['sp_type'] = ''; c['nbref'] = np.nan
def why(r):
    o = str(r.otype) if pd.notna(r.otype) else ''; sp = str(r.sp_type) if pd.notna(r.sp_type) else ''
    if o in ('WD*', 'WD?', 'CV*', 'CV?') or 'D' == sp[:1]: return 'white dwarf / CV (SIMBAD)'
    if sp.lower().startswith(('sd', 'esd', 'usd')) or 'sd' in sp[:3]: return 'known subdwarf (SIMBAD spectral type)'
    if o in ('SB*', 'EB*', '**', 'El*'): return f'known binary (SIMBAD {o}): blended colours'
    if r.vtan > 100: return 'halo-like kinematics: metal-poor subdwarf'
    if r.vtot > 100: return 'thick-disc/halo space velocity (with Gaia RV): metal-poor subdwarf'
    if (pd.notna(r.mh_gspspec) and r.mh_gspspec < -0.5) or (pd.notna(r.mh_gspphot) and r.mh_gspphot < -0.8): return 'low [M/H] (Gaia): subdwarf'
    if (r.wd_line - r.MG) < 1.0 and (r.dBP - r.dMG) < -0.2: return 'near WD divider with blue excess: WD+M pair'
    if r.phot_g_mean_mag > 18.5: return 'faint (G>18.5): noisy BP/RP colour'
    if not r.grey_ok: return 'not grey (Ks residual differs from G): colour/photometry problem or composite'
    return 'no obvious mundane cause yet: needs spectroscopic [Fe/H] and RV'
c['explanation'] = c.apply(why, axis=1)
print('CMD candidates (clean, no IR excess):', len(c)); print(c.explanation.value_counts().to_string())
cols = ['source_id', 'main_id', 'otype', 'sp_type', 'nbref', 'ra', 'dec', 'dist_pc', 'phot_g_mean_mag', 'bp_rp', 'MG', 'dMG', 'sigma', 'z', 'f_miss',
        'f_lo', 'f_hi', 'mh_gspspec', 'mh_gspphot', 'vtan', 'radial_velocity', 'vtot', 'ruwe', 'parallax_over_error', 'ipd_frac_multi_peak', 'dKs', 'grey_ok', 'xp_grey', 'bb_like', 'explanation']
c[cols].to_csv(T_('candidates_vetted.csv'), index=False)
top = c[c.explanation.str.startswith('no obvious')].head(15)
pd.set_option('display.width', 250)
print(top[['source_id', 'main_id', 'otype', 'dist_pc', 'phot_g_mean_mag', 'bp_rp', 'dMG', 'z', 'f_miss', 'mh_gspphot', 'vtan', 'radial_velocity', 'ruwe', 'ipd_frac_multi_peak']].round(2).to_string())
top[cols].to_csv(T_('top_candidates.csv'), index=False)
