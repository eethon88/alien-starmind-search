"""Step 1: Gaia DR3 extras for the 100 pc sample via the ESA Gaia archive TAP (async).
  data/gaia_extra.parquet   per-star photometric counts/errors, XP flags, GSP-Spec and GSP-Phot parameters
  data/binary_masses.parquet  gaiadr3.binary_masses rows for parallax > 10 mas
  data/nss_orbits.parquet   gaiadr3.nss_two_body_orbit rows (parallax > 10 mas), for context
"""
import os, sys, time
import pyvo, pandas as pd
OUT = os.path.join(os.path.dirname(__file__), '..', 'data')
tap = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap')
Q = {
 'gaia_extra': """SELECT gs.source_id, gs.parallax_error, gs.phot_g_n_obs, gs.phot_bp_n_obs, gs.phot_rp_n_obs,
   gs.phot_g_mean_flux, gs.phot_g_mean_flux_error, gs.phot_bp_mean_flux_over_error, gs.phot_rp_mean_flux_over_error,
   gs.has_xp_continuous, gs.has_xp_sampled, gs.has_rvs, gs.radial_velocity, gs.radial_velocity_error, gs.rv_amplitude_robust,
   gs.rv_chisq_pvalue, gs.rv_renormalised_gof, gs.rv_nb_transits, gs.non_single_star, gs.phot_variable_flag,
   ap.mh_gspspec, ap.mh_gspspec_lower, ap.mh_gspspec_upper, ap.teff_gspspec, ap.logg_gspspec, ap.flags_gspspec,
   ap.mh_gspphot, ap.teff_gspphot, ap.logg_gspphot, ap.ag_gspphot, ap.radius_flame, ap.lum_flame, ap.mass_flame,
   ap.classprob_dsc_combmod_star, ap.classprob_dsc_combmod_whitedwarf, ap.classprob_dsc_combmod_binarystar
   FROM gaiadr3.gaia_source AS gs LEFT OUTER JOIN gaiadr3.astrophysical_parameters AS ap ON gs.source_id = ap.source_id
   WHERE gs.parallax > 10""",
 'binary_masses': """SELECT bm.*, gs.parallax, gs.parallax_error, gs.phot_g_mean_mag, gs.bp_rp, gs.ruwe
   FROM gaiadr3.binary_masses AS bm JOIN gaiadr3.gaia_source AS gs ON bm.source_id = gs.source_id WHERE gs.parallax > 10""",
 'nss_orbits': """SELECT n.source_id, n.nss_solution_type, n.period, n.period_error, n.eccentricity, n.inclination,
   n.semi_amplitude_primary, n.semi_amplitude_secondary, n.mass_ratio, n.goodness_of_fit, n.significance, n.parallax AS nss_parallax,
   n.parallax_error AS nss_parallax_error
   FROM gaiadr3.nss_two_body_orbit AS n JOIN gaiadr3.gaia_source AS gs ON n.source_id = gs.source_id WHERE gs.parallax > 10""",
}
for name in (sys.argv[1:] or Q):
    out = os.path.join(OUT, name + '.parquet')
    if os.path.exists(out): print('have', name); continue
    t0 = time.time()
    job = tap.submit_job(Q[name], maxrec=2000000); job.run()
    while job.phase not in ('COMPLETED', 'ERROR', 'ABORTED') and time.time() - t0 < 3000:
        time.sleep(10)
    if job.phase != 'COMPLETED': print(name, job.phase); job.raise_if_error()
    t = job.fetch_result().to_table().to_pandas()
    for c in t.columns:
        if t[c].dtype == object:
            t[c] = t[c].apply(lambda v: v.decode() if isinstance(v, bytes) else v).astype(str)
    t.to_parquet(out); print(name, len(t), 'rows', round(time.time()-t0), 's')
