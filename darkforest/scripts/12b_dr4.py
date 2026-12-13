"""Step 12b: Gaia DR4 (ESA TAP, schema gaiadr4) values for the 22 unexplained candidates, to set beside DR3.
DR3 ids are mapped with gaiadr4.dr3_neighbourhood. Output: work/round2_dr4.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import pyvo
ESA = 'https://gea.esac.esa.int/tap-server/tap'
def tap(q, maxrec=20000):
    t = pyvo.dal.TAPService(ESA).run_sync(q, maxrec=maxrec).to_table().to_pandas()
    for c in t.columns:
        if t[c].dtype == object: t[c] = t[c].apply(lambda v: v.decode() if isinstance(v, bytes) else v)
    return t
ids = [int(s) for s in pd.read_csv(T_('unexplained_22.csv')).source_id]
IN = ','.join(map(str, ids)); R = {}
def step(name, q):
    print('==', name, flush=True)
    R[name] = remote('r2dr4_' + name, lambda: tap(q), tries=5, wait=15)
    print('   ', None if R[name] is None else len(R[name]), flush=True)
    pickle.dump(R, open(W('round2_dr4.pkl'), 'wb'))
step('nbhd', f'SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({IN})')
nb = R['nbhd']
if nb is None or not len(nb): sys.exit('no DR3->DR4 map')
d4 = [int(s) for s in nb.source_id.unique()]; IN4 = ','.join(map(str, d4))
step('gs', f'SELECT source_id, ra, dec, ref_epoch, parallax, parallax_error, parallax_over_error, pmra, pmdec, ruwe, astrometric_params, astrometric_excess_noise, astrometric_gof_al, visibility_periods_used, astrometric_n_good_obs_al, ipd_frac_multi_peak, ipd_frac_odd_win, ipd_frac_high_gof, ipd_gof_harmonic_amplitude, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, phot_variable_flag, phot_variable_score, blended, unreliable_astrometry, unreliable_g_photometry, tentative_parallax_bias, radial_velocity, radial_velocity_error, rv_nb_transits, vbroad, classprob_dsc_combmod_star, teff, mh, logg, distance_gspphot FROM gaiadr4.gaia_source WHERE source_id IN ({IN4})')
step('flags', f'SELECT source_id, has_xp, has_epoch_xp, has_rvs, in_ap_xp, in_ap_class, in_ap_chem, in_ap_emission, non_single_star, in_galaxy_candidates, in_qso_candidates FROM gaiadr4.all_source_flags WHERE source_id IN ({IN4})')
step('apxp', f'SELECT source_id, teff_gspphot, mh_gspphot, feh_gspphot, logg_gspphot, mass_gspphot, radius_gspphot, absmag_g_gspphot, absmag_ks_gspphot, distance_gspphot, av_gspphot, logposterior_gspphot, mass_flame, lum_flame, radius_flame, teff_flame_model, mh_flame_model, flags_espels_spectraltype, spectraltype_espels, ew_espels_halpha, teff_espucd, flags_flame FROM gaiadr4.ap_xp WHERE source_id IN ({IN4})')
step('xpsum', f'SELECT source_id, bp_n_transits, rp_n_transits, bp_chi_squared, rp_chi_squared, bp_standard_deviation, rp_standard_deviation, spec_proc_flag FROM gaiadr4.xp_summary WHERE source_id IN ({IN4})')
for tb in ['nss_acceleration_astro', 'nss_two_body_orbit', 'nss_multiplicity', 'nss_non_linear_spectro', 'nss_resolved_pair', 'nss_multiple_orbits', 'nss_masses', 'bh_two_body_orbit', 'optical_pair', 'gbms', 'vari_summary', 'vari_eclipsing_binary', 'spurious_signal']:
    step('t_' + tb, f'SELECT source_id FROM gaiadr4.{tb} WHERE source_id IN ({IN4})')
print('DONE')
