"""Step 13: combine the round-2 vetting results for the 22 unexplained dark-forest candidates (DR3 and DR4 side by side) and classify them.
Inputs: work/round2_raw.pkl (step 12), work/round2_dr4.pkl (12b), work/round2_dr4_extra.pkl (12d), tables/unexplained_22.csv, tables/cmd_ridge.csv
Outputs: tables/candidates_round2.csv
Classification (applied in this order; the first rule that fires wins):
  A  likely mundane, kinematic: total space velocity > 100 km/s (tangential velocity with a Gaia RV of error <= 10 km/s; DR4 RV preferred, DR3 RV if DR4 has none and its error <= 15 km/s):
       thick-disc / halo, so a metal-poor subdwarf is expected (the same rule as step 7)
  B  likely mundane, weak (model only): DR4 or DR3 GSP-Phot [M/H] <= -0.8 (XP-based; model dependent, and GSP-Phot uses the parallax, so this is not independent of the dimming)
  C  still unexplained
Spectroscopy (none found for any star) and the XP-based Zhang & Green parameters (all fail the reliability cut) are reported but cannot move a star out of C."""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(__file__))
from common import *
u = pd.read_csv(T_('unexplained_22.csv')); raw = pickle.load(open(W('round2_raw.pkl'), 'rb'))
d4 = pickle.load(open(W('round2_dr4.pkl'), 'rb')); ex = pickle.load(open(W('round2_dr4_extra.pkl'), 'rb'))
G = raw['gaia'].set_index('source_id'); rid = pd.read_csv(T_('cmd_ridge.csv'))
ridge = lambda c: np.interp(c, rid.bp_rp, rid.ridge)
nbmap = d4['nbhd'].set_index('dr3_source_id').source_id
gs = d4['gs'].set_index('source_id'); ap = d4['apxp'].set_index('source_id'); fl = d4['flags'].set_index('source_id')
x2 = raw['xpparams2'].set_index('source_id') if raw.get('xpparams2') is not None else None
gb = ex['gbms'].set_index('source_id') if ex.get('gbms') is not None else None
vari = ex['vari'].set_index('source_id') if ex.get('vari') is not None else None
def cnt(d, s, key=None):
    v = d.get(s) if d else None
    if v is None: return 'DOWN'
    if isinstance(v, dict): return 'DOWN' if key is None or v.get(key) is None else len(v[key])
    return len(v)
def lcnt(d, s):
    v = d.get(s) if d else None
    return 'DOWN' if v is None else int(v['n'].sum())  # n = <TR> rows returned by the LAMOST cone search (0 = no spectrum)
rows = []
for _, r in u.iterrows():
    s = int(r.source_id); g3 = G.loc[s]; s4 = int(nbmap[s]); g4 = gs.loc[s4]; a4 = ap.loc[s4] if s4 in ap.index else None
    nbr = raw['nbrs'][s]; sim = raw['simbad'][s]
    o = dict(source_id=s, dr4_source_id=s4, main_id=r.main_id, ra=r.ra, dec=r.dec, dist_pc_dr3=r.dist_pc, G_dr3=g3.phot_g_mean_mag, bp_rp_dr3=r.bp_rp, dMG_dr3=r.dMG, z_dr3=r.z, f_miss_dr3=r.f_miss)
    o.update(parallax_dr3=g3.parallax, parallax_err_dr3=g3.parallax_error, ruwe_dr3=r.ruwe, ipd_frac_multi_peak_dr3=g3.ipd_frac_multi_peak, ipd_frac_odd_win_dr3=g3.ipd_frac_odd_win, astrometric_excess_noise_sig_dr3=g3.astrometric_excess_noise_sig,
             bp_rp_excess_factor_dr3=g3.phot_bp_rp_excess_factor, phot_variable_flag_dr3=g3.phot_variable_flag, rv_dr3=g3.get('radial_velocity', np.nan) if 'radial_velocity' in g3 else r.radial_velocity, rv_err_dr3=np.nan,
             mh_gspphot_dr3=g3.mh_gspphot, teff_gspphot_dr3=g3.teff_gspphot, ew_halpha_espels_dr3=g3.ew_espels_halpha)
    o['rv_dr3'] = r.radial_velocity; o['vtot_dr3'] = r.vtot
    o.update(parallax_dr4=g4.parallax, parallax_err_dr4=g4.parallax_error, ruwe_dr4=g4.ruwe, ipd_frac_multi_peak_dr4=g4.ipd_frac_multi_peak, ipd_frac_odd_win_dr4=g4.ipd_frac_odd_win, astrometric_excess_noise_dr4=g4.astrometric_excess_noise,
             visibility_periods_dr4=g4.visibility_periods_used, unreliable_astrometry_dr4=g4.unreliable_astrometry, G_dr4=g4.phot_g_mean_mag, bp_rp_dr4=g4.bp_rp, phot_variable_flag_dr4=g4.phot_variable_flag,
             rv_dr4=g4.radial_velocity, rv_err_dr4=g4.radial_velocity_error, mh_gspphot_dr4=g4.mh, teff_gspphot_dr4=g4.teff, logg_gspphot_dr4=g4.logg, has_xp_dr4=bool(fl.loc[s4].has_xp))
    o['dparallax_sigma'] = (g4.parallax - g3.parallax)/g4.parallax_error
    MG4 = g4.phot_g_mean_mag + 5*np.log10(g4.parallax) - 10; o['M_G_dr4'] = MG4; o['dMG_dr4'] = MG4 - ridge(g4.bp_rp); o['f_miss_dr4'] = 1 - 10**(-0.4*o['dMG_dr4'])
    o['absmag_g_gspphot_dr4'] = np.nan if a4 is None else a4.absmag_g_gspphot
    pm4 = np.hypot(g4.pmra, g4.pmdec); o['vtan_dr4'] = 4.74047*pm4/g4.parallax
    rv, rve, src = np.nan, np.nan, ''
    if pd.notna(g4.radial_velocity) and g4.radial_velocity_error <= 10: rv, rve, src = g4.radial_velocity, g4.radial_velocity_error, 'DR4'
    elif pd.notna(r.radial_velocity) and G.loc[s].get('rv_nb_transits', 0) > 0:
        rv, rve, src = r.radial_velocity, np.nan, 'DR3 (error 14 km/s or more)'
    o['rv_used'] = rv; o['rv_source'] = src; o['vtot_used'] = np.hypot(o['vtan_dr4'], rv) if pd.notna(rv) else np.nan
    if gb is not None and s4 in gb.index: o['dr4_bottom_of_ms_clean'] = bool(gb.loc[s4].clean)
    o['dr4_vari_rotation_modulation'] = None if vari is None or s4 not in vari.index else bool(vari.loc[s4].in_vari_rotation_modulation)
    o['dr4_in_vari_summary'] = None if vari is None else bool(s4 in vari.index)
    o['dr4_nss_acceleration_or_orbit'] = any(d4.get(k) is not None and s4 in d4[k].source_id.values for k in ['t_nss_acceleration_astro', 't_nss_two_body_orbit', 't_nss_non_linear_spectro', 't_nss_resolved_pair', 't_nss_multiple_orbits', 't_nss_masses', 't_bh_two_body_orbit'])
    o['dr4_chance_alignment_pair'] = bool(d4.get('t_optical_pair') is not None and s4 in d4['t_optical_pair'].source_id.values)
    # neighbours (Gaia DR3)
    if nbr is None: o['n_gaia_nbr_10as'] = 'DOWN'
    else:
        o['n_gaia_nbr_10as'] = len(nbr); o['n_gaia_nbr_5as'] = int((nbr.sep_arcsec < 5).sum())
        o['nearest_nbr_sep_as'] = nbr.sep_arcsec.min() if len(nbr) else np.nan; o['nearest_nbr_G'] = nbr.sort_values('sep_arcsec').phot_g_mean_mag.iloc[0] if len(nbr) else np.nan
    # SIMBAD
    if sim is None: o['simbad_6as'] = 'DOWN'
    elif not len(sim): o['simbad_6as'] = 'none'
    else: o['simbad_6as'] = '; '.join(f"{m} [{t}] sp={sp if isinstance(sp, str) else '-'} nbref={n}" for m, t, sp, n in zip(sim.main_id, sim.otype, sim.sp_type, sim.nbref))
    # XP-derived parameters (Zhang and Green 2025) and spectra archives
    if x2 is not None and s in x2.index:
        xr = x2.loc[s]; o.update(xp_feh_zg25=xr.fe_h, xp_teff_zg25=xr.teff, xp_flags_zg25=int(xr.quality_flags), xp_feh_conf_zg25=xr.feh_confidence, xp_modplx_zg25=xr.mod_parallax)
    else: o['xp_flags_zg25'] = 'none'
    o['sdss_dr17_specobj'] = cnt(raw.get('sdss_dr17'), s); o['lamost_dr10'] = lcnt(raw.get('lamost_dr10'), s); o['lamost_dr11'] = lcnt(raw.get('lamost_dr11'), s)
    dz = raw.get('desi', {}).get(s) if raw.get('desi') else None
    if dz is None: o['desi_dr1_zpix'] = o['desi_dr1_mws'] = o['desi_tiles_within_1p7deg'] = 'DOWN'
    else:
        o['desi_dr1_zpix'] = sum(len(dz[k]) for k in ['J2016', 'J2000']); o['desi_dr1_mws'] = len(dz['mws']) if dz['mws'] is not None else 'DOWN'
        o['desi_tiles_within_1p7deg'] = len(dz['tiles']) if dz['tiles'] is not None else 'DOWN'
    vz = raw.get('viz', {}).get(s) if raw.get('viz') else None
    o['vizier_curated_hits'] = 'DOWN' if vz is None else ','.join(f'{k}:{v}' for k, v in vz.items() if v)
    rows.append(o)
t = pd.DataFrame(rows)
# ---- classification
def cls(r):
    vt = r.vtot_used; mh = np.nanmin([r.mh_gspphot_dr4 if pd.notna(r.mh_gspphot_dr4) else np.nan, r.mh_gspphot_dr3 if pd.notna(r.mh_gspphot_dr3) else np.nan]) if (pd.notna(r.mh_gspphot_dr4) or pd.notna(r.mh_gspphot_dr3)) else np.nan
    if pd.notna(vt) and vt > 100: return 'A', f'likely mundane: space velocity {vt:.0f} km/s ({r.rv_source} RV {r.rv_used:.0f}, v_tan {r.vtan_dr4:.0f}): thick-disc/halo, metal-poor subdwarf expected'
    if pd.notna(mh) and mh <= -0.8: return 'B', f'weakly mundane: GSP-Phot [M/H] = {mh:.2f} (model-based); kinematics ' + ('disc-like' if pd.notna(vt) else 'unknown (no RV)')
    return 'C', 'still unexplained: ' + (f'disc-like velocity {vt:.0f} km/s' if pd.notna(vt) else f'no RV, v_tan {r.vtan_dr4:.0f} km/s only') + (f'; GSP-Phot [M/H] {mh:.2f}' if pd.notna(mh) else '; no GSP-Phot [M/H]')
c = t.apply(cls, axis=1, result_type='expand'); t['round2_class'] = c[0]; t['round2_reason'] = c[1]
t.to_csv(T_('candidates_round2.csv'), index=False)
print(t.round2_class.value_counts().to_string())
pd.set_option('display.width', 300); pd.set_option('display.max_colwidth', 150)
print(t[['source_id', 'round2_class', 'round2_reason']].to_string())
print(t[['source_id','n_gaia_nbr_5as','simbad_6as','sdss_dr17_specobj','lamost_dr10','lamost_dr11','desi_dr1_zpix','desi_dr1_mws','desi_tiles_within_1p7deg','vizier_curated_hits']].to_string())
