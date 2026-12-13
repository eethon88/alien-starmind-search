# Archive search for an existing spectrum of 2MASS J17520480+5901114 (13 December 2026)

Result: no spectrum found. Searches used a cone around the Gaia 2016 position (propagated to each survey epoch where it mattered). All remote queries went through common.remote (retry plus cache).

| Archive | How | Result |
|---|---|---|
| SDSS DR17 and DR19 (SpecObj, SpecObjAll) | SkyServer SQL cone within about 36 arcsec; DR17 also within 0.05 deg | none |
| APOGEE (DR17 and DR19 apogeeStar; VizieR III/286) | SkyServer SQL and VizieR | none |
| LAMOST DR10 v2.0 and DR11 v1.0 | LAMOST cone-search VO services; VizieR V/164/dr5 within 5 arcsec | none |
| RAVE DR6 | VizieR III/283 | none |
| Gaia DR3 RVS | has_rvs = False | no RVS spectrum |
| Gaia DR3 XP (BP/RP) | has_xp_continuous = True; retrieval through DataLink/gaiaxpy failed repeatedly (HTTP 500: "Could not retrieve data from table dl_auxiliary_schema.join_tap_aux"). The archive announced maintenance on Mon 14 Dec 2026, 09:00 to 17:00 CET. | exists but NOT retrieved or analysed; retry loop in work/xp/fetch_xp.py writes work/xp/target_xp.pkl if it succeeds |
| GALAH, 6dF | southern surveys; the star at Dec +59 is outside their footprints (not checked against the footprint files) | not applicable |
| DESI | Data Lab TAP (JDBC errors) and SPARCL (KeyError) were both down. The sky position may be inside the DESI footprint (not verified) | UNCHECKED: a DESI spectrum cannot be ruled out |
| SIMBAD | CfA TAP mirror | no spectral type; otype "*"; one bibliographic reference (a catalogue) |

Because no spectrum exists, no spectral type, CaH/TiO indices or radial velocity could be measured. The only velocity is the noisy Gaia RV (-33.8 +- 14.4 km/s).
