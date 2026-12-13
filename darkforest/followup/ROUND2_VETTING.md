# Round 2 vetting of the unexplained candidates (13 December 2026)

Scripts: `12_vet_round2.py`, `12b_dr4.py`, `12c_comparators.py`, `12d_dr4_extra.py`, `12e_spectra.py`, `12f_desi.py`, `12g_sdss_patch.py`, `13_round2_classify.py`.
Table: `tables/candidates_round2.csv` (22 rows, DR3 and DR4 columns side by side, archive counts, class and reason). `tables/too_quiet_checked.csv` holds the quiet-star outliers.
Nothing was submitted, emailed or committed. The paper was not edited.

## 1. Top candidate: Gaia DR3 1422997676770676096 (2MASS J17520480+5901114)

| | DR3 | DR4 |
|---|---|---|
| Parallax (mas) | 12.63 | 12.58 |
| RUWE | 1.02 | 1.01 |
| ipd_frac_multi_peak | 2 | 0 |
| G, BP−RP | 15.37, 2.00 | within a few hundredths |
| Under-luminosity dM_G / missing fraction | 2.37 mag / 0.89 | 2.37 mag / 0.89 |
| Radial velocity | −33.8 ± 14 km/s | none |
| GSP-Phot Teff / [M/H] | 3622 K / −1.09 (DR4) | |
| Non-single-star solution | – | none |

- **DR4 confirms the under-luminosity.** It does not explain it away. The parallax, RUWE and photometry are essentially unchanged. There is no NSS solution, no chance-alignment pair and no variability flag. The star is flagged "bottom of the main sequence, clean" in DR4.
- **XP spectrum: not retrieved.** ESA DataLink returned HTTP 500 or dropped connections, and the Gaia@AIP mirror hung or returned 504. The background retry loop (`work/xp/retry_xp2.py`, log `work/xp/retry2.log`) is still running every 10 minutes for up to 60 hours. **No template comparison (TiO, CaH, blue excess) was possible.** The only XP-based numbers are catalogue values. The Zhang & Green (2025) XP parameters give Teff 3510 K and [Fe/H] −0.86, but their flags are 31 and the confidence is about 0, so they are unreliable. GSP-Phot gives [M/H] −1.09. GSP-Phot uses the parallax, so that value is not independent of the under-luminosity.
- **Kinematics are disc-like.** v_tot is about 36 km/s (v_tan 12 km/s, DR3 RV with a 14 km/s error). Known SIMBAD subdwarfs at the same colour span the same dM_G range, so only kinematics or a spectrum can discriminate. At the moment it is a *possible* metal-poor M dwarf but not a likely one.
- **SDSS DR17:** no spectrum within 12″ at either epoch. **LAMOST DR10 and DR11:** none. **DESI DR1:** *unchecked*. The Data Lab database pool timed out repeatedly. The only results are no zpix match in a 10″ box at the J2016 position and no row in desi_dr1.mws for this source_id. The J2000 position and the tile footprint were not checked.
- **SIMBAD within 6″:** only 2MASS J17520480+5901114, with no spectral type and one reference. No Gaia neighbour within 10″. The curated VizieR list returned nothing for it.
- Overall: **no mundane explanation found, and no spectrum yet.** B (weak) is the class given only because of the circular GSP-Phot metallicity. I would still treat it as the leading unexplained star.

## 2. The 22 stars

Classes: A = likely mundane (v_tot above 100 km/s, so thick disc or halo, so a subdwarf is expected). B = weakly mundane (only a model-based [M/H] of −0.8 or lower, with a disc-like velocity). C = still unexplained. The same 100 km/s rule was used as in the earlier analysis. DR4 radial velocities supplied the new A cases.

**A: 4 likely mundane.**
- 2011565220332867584 (MCC 869, K8): v_tot 286 km/s.
- 4245321253632179840 (LP 575-24): 322 km/s.
- 1272477730383842560 (LP 328-20, M2, SDSS M2V spectrum): 118 km/s.
- 5507514220970670080: 122 km/s.

**B: 2 weakly mundane.**
- 1422997676770676096 (the top star, above).
- 5286219879331112832: [M/H] −0.81, v_tot 95 km/s, so borderline.

**C: 16 still unexplained.**
- 6201498747510396160, 4179657392729744640, 803467267303368448, 2023265467174399360, 6275612462646556672, 603428856251332608, 5336563733671917184, 2970924952769347712, 5166727841840748032, 2231095601715939200, 3173599339864084096.
  - These have disc-like velocities of 17–90 km/s.
  - 5336563733671917184 has a DR4 chance-alignment flag, so its photometry may be contaminated.
  - 3173599339864084096 (K4, StKM 1-522) is only 0.66 mag under-luminous, with f_miss of 0.47.
- 5708245564860041472, 2685525647258682240, 6094595843284246400, 2101260866366552960, 2255222391522455168.
  - These have no radial velocity at all, so they cannot be classed on kinematics.
  - 2685525647258682240 (LP 637-25, M4, RUWE 1.2 in DR3 and 1.13 in DR4) is the weakest case. SDSS lists a galaxy within 12″ (z = 0.23), which is not a stellar spectrum.

**DR3 against DR4:**
- Parallaxes agree to under 0.1 mas for most stars. No star has an NSS solution, an acceleration or an orbit. RUWE does not change.
- Three faint red stars shrink in DR4. 6094595843284246400 goes from dM_G 0.89 to 0.77 mag. 2101260866366552960 goes from 0.94 to 0.59 mag (f_miss 0.58 to 0.42). 2255222391522455168 goes from 0.86 to 0.45 mag (f_miss 0.55 to 0.34). These are the faint (G about 18) ones, and DR4 parallaxes moved by 0.1–0.6 mas. They are now weak candidates, not strong ones.
- The other 19 keep their DR3 under-luminosity to within about 0.1 mag.

**Spectra archives:**
- SDSS DR17 gave hits for only 2 stars. LAMOST DR10 and DR11 gave raw cone-search rows for the same 2 stars (2 and 4 rows). I counted the rows but did not parse the spectra.
- LAMOST and SDSS are both flaky from this box. Intermittent SSL EOF errors needed retries.
- DESI was not checked for 21 of the 22 stars, because Data Lab was down.
- XP spectra were not retrieved for any of them. The same ESA and AIP outage affects all of them.

## 3. The 247 quiet K stars

The global scatter threshold was too small at G 9.5–12, so most of the 247 were just ordinary stars in a bin whose scatter is larger. With a local per-0.5-mag scatter, **244 of the 247 are explained and 3 remain**. In total 4 stars are local-scatter outliers, but one of them (Gaia DR3 6166184667404110464) was not among the 247, so it is not counted here. All are listed in `tables/too_quiet_checked.csv`. That is consistent with about 6.5 chance outliers expected from a Gaussian tail. So **none of the 247 remains genuinely interesting**, but the Limitations wording needs updating (see below). All checks used DR4 flux scatter for 710 matched control stars.

## 4. Does anything change the paper's conclusions?

No. DR4 confirms that the under-luminosity of the top candidate is not an artefact of DR3 astrometry. The conclusion that the search finds no clear sign of artificial dimming survives. The count of "unexplained" stars is softer than the paper says: 16 of 22 are still unexplained, 4 are likely mundane, and 2 are weakly mundane.

## 5. What the paper needs before 11 January 2027 (flag only; not edited)

1. **Gaia DR4 is out, so a referee will ask about DR3.** Add a short DR4 cross-check paragraph with the values from section 1. The release date and the fact that the DR3 and DR4 values agree are the two points to state.
2. **Update the "22 unexplained" count and the top-candidate wording** to the 4 / 2 / 16 split above, citing DR4 RVs for the A group. Keep "possible", not "likely".
3. **Limitations: the 247 "not examined star by star" sentence.** It is now examined. Say that with a local per-bin scatter 244 are explained and 3 are consistent with chance, and that the earlier global σ was too small at G 9.5–12.
4. **XP spectrum:** the statement that it was not retrieved is still true. If the background loop succeeds, a template comparison would strengthen or kill the top candidate before submission.
5. **DESI, LAMOST and the 21 non-top stars' XP spectra remain unchecked.** State that plainly or retry.
6. **A new release would need a new DOI** if the tables change. The data-availability text and the existing DOI are unaffected if nothing is re-released.
7. The new scripts and tables are not yet in the release_staging copy or the repo.

## Sources that were down

ESA XP DataLink (HTTP 500), Gaia@AIP async results (504 or hangs; sync in maintenance), GAVO ARI TAP (500), VizieR all-catalogue cone search (504, replaced by a curated list; `V/149/sdss12` does not exist), SkyServer DR17 (intermittent SSL errors, two stars needed a patch retry), Data Lab (pool timeouts; DESI mostly unchecked).
