# Dark-forest phase 1: a missing-light search around nearby stars

Third project in the "alien starmind" series by James Jewiss (independent researcher, Kent, UK; ORCID 0009-0004-1723-760X).
Status: **analysis finished and manuscript drafted, 13 December 2026. Not peer reviewed.** The paper source is in [`paper/darkforest_paper.md`](paper/darkforest_paper.md); a preprint is intended for arXiv. An AI agent (Grok Bot) wrote and ran the code under the author's supervision; the author checked the results.

## Premise

Suppose a civilisation hides its waste heat, "dark forest" style: very cold radiators (around 3 K needs a shell about
17,000 AU across) or heat beamed away (for example out of the Galactic plane). Then the star should look **under-luminous
for its interior physics, with no infrared excess**, and because reddening within 100 pc is close to zero the dimming
should be **grey** (the same in every band). We also looked for "a lack of randomness": values that are too alike,
stars that cluster, stars that are too quiet, and spectra that look too much like a perfect blackbody.

Everything is expressed as a missing fraction, f_miss = 1 - L_obs/L_pred.

## Data and tests (how many stars each covered)

| Test | What sets L_pred | Sample | N |
|---|---|---|---|
| 1a dynamical masses | Gaia DR3 binary_masses, only solutions where both masses are dynamical (Orbital+SB2, Eclipsing+SB2), with Mann et al. 2019 (M_Ks-mass, M < 0.75 Msun) or Eker et al. 2018 (MLR) | 100 pc | 15 systems |
| 1b eclipsing binaries | R and Teff of both stars, L = 4 pi R^2 sigma T^4 (Eker et al. 2018 catalogue), vs Gaia DR3 parallax with 2MASS Ks and Gaia G | d < 300 pc, parallax/error > 10 | 129 systems with Ks (127 with both Ks and G; 246 at any distance) |
| 1c seismology (Kepler) | scaling-relation radii with the Dnu correction, Teff and A_V from Huber et al. 2017, vs Gaia DR3 parallax and 2MASS Ks | 21 pc to 0.7 kpc (dwarfs/subgiants) and 58 pc to 3.4 kpc (giants); distance cut relaxed | 301 dwarfs/subgiants, 1,685 giants |
| 1c seismology (APOKASC-3) | Mosser asteroseismic radii vs APOKASC-3 "Gaia radii" | Kepler field | 12,281 giants |
| 1d CMD, no metallicity | faint-side residual from the single-star ridge at fixed BP-RP | 100 pc, clean (in GCNS, parallax/error > 20) | 203,504 |
| 1d CMD with [M/H] | ridge fitted in BP-RP and Gaia GSP-Spec [M/H] (first 13 flags = 0) | 100 pc FGK, 0.5 < BP-RP < 2.0 | 20,854 |
| 2 grey check | residuals in BP, G, RP, J, H, Ks, W1, W2; Gaia XP spectra vs 5 matched normal stars | CMD candidates | 1,693 (multi-band), 60 (XP) |
| 3 non-randomness | spike scan, matched-control clustering, Gaia noise proxy, near-IR blackbody test | candidates and the 100 pc sample | see below |

The 100 pc sample, its quality cuts and the WISE/AKARI/IRAS infrared-excess flags are reused from rounds 1-2
(`../data/merged.pkl`) and the cold-limits project (`../coldlimits/work/sample.parquet`, `../coldlimits/tables/candidates_vetted.csv`).

**Confounders handled:** metal-poor subdwarfs (GSP-Spec/GSP-Phot [M/H], tangential and, where Gaia has it, radial velocity);
spurious parallaxes (Gaia Catalogue of Nearby Stars membership, parallax/error > 20, RUWE < 1.4); unresolved companions
(RUWE, ipd_frac_multi_peak, non_single_star; binaries sit above the ridge, so only the faint side is used); white-dwarf + M
pairs (white-dwarf divider, blue excess, SIMBAD); single-epoch 2MASS in eclipse (eclipsing binaries need Ks and G to agree);
blended oscillation signals (Gaia neighbours, APOGEE vs seismic log g).

## Headline results

### Population upper limits (95%, every z > 3 star counted as a possible hider)

| Test | hiding >= 30% | >= 50% | >= 70% | >= 90% |
|---|---|---|---|---|
| CMD with [M/H], FGK (20,854) | < 0.22% (k=5 of 4,848 sensitive) | < 0.065% (3/11,947) | < 0.023% (1/20,854) | < 0.014% (0/20,853) |
| CMD, all clean 100 pc (203,504) | not sensitive | < 0.96% (178/21,024) | < 1.1% (1,100/104,934) | < 0.021% (31/200,311) |
| Kepler seismic giants (1,685) | < 0.98% (6/1,206) | < 0.31% (1/1,523) | < 0.30% (1/1,593) | < 0.29% (1/1,625) |
| Kepler seismic dwarfs (301) | < 2.8% (0/106) | < 1.7% (0/174) | < 1.3% (0/223) | < 1.2% (0/243) |
| APOKASC-3 giants (12,281) | < 2.6% (195/8,492) | < 2.3% (202/10,030) | < 1.6% (151/11,091) | < 0.37% (32/11,593) |
| Eclipsing binaries (127) | not sensitive | < 8.1% (0/37) | < 2.8% (0/109) | < 2.6% (0/115) |
| Gaia SB2 dynamical masses (15) | not sensitive | not useful | < 75% | < 50% |

Full table: `tables/population_limits.csv`. Sensitivity starts where a grey loss would sit 3 sigma below the prediction:
about 30% for the metallicity-corrected CMD (faint-side scatter 0.147 mag), 50% for the CMD without metallicity (0.27 mag
for FGK, more for M dwarfs), and 15-20% for the seismic benchmarks. Because every significant star counts as a possible
hider (most are known or likely subdwarfs), these limits are conservative.

### Benchmarks
* Eclipsing binaries: median f_miss = -0.002 in Ks (robust spread 0.116, typical error 0.048). No system is significant in both
  Ks and G once the empirical scatter is included. Single-band outliers are explained by 2MASS epochs in eclipse (short-period
  systems such as SV Cam, UV Leo, RT And) or by extinction in G (stars towards Ophiuchus, Scorpius and Corona Australis).
* Kepler seismology (Huber et al. 2017): median +0.002, spread 0.082, typical error 0.084; 8 stars at z > 3 and 5 at z < -3.
  The one extreme case, KIC 5395942 (f_miss ~ 1.0), is a ~76 pc dwarf by its parallax but a 37 Rsun giant by its oscillations:
  the oscillations come from a blended background giant.
* APOKASC-3: median +0.002 (tied to zero by their calibration); 392 stars at z > 3; 138 survive vetting (Gold, clean astrometry,
  no Gaia neighbour within 12" and 3 mag, APOGEE and seismic log g agree, R < 30 Rsun). Likely causes are seismic-parameter errors
  and blends; they need light-curve re-analysis. Note that APOGEE log g is itself calibrated on seismology.
* Gaia SB2 dynamical masses: 15 systems, none significant; the mass errors (median sigma in f_miss ~0.7) make this test weak.

### CMD candidates (clean, no infrared excess, z > 3): 1,648
Likely explanations (`tables/candidates_vetted.csv`): 867 faint (G > 18.5, noisy BP-RP); 384 halo kinematics (v_tan > 100 km/s);
171 known subdwarfs in SIMBAD; 61 low Gaia [M/H]; 59 thick-disc/halo space velocity once Gaia RV is added; 80 not grey;
3 white dwarfs/CVs; 1 known eclipsing binary; **22 with no obvious cause yet** (`tables/top_candidates.csv`).
Most of the 22 have GSP-Phot [M/H] about -0.6 to -0.8 or v_tan 50-90 km/s, so they are probably mildly metal-poor thick-disc stars.
The two most interesting:
* 2MASS J17520480+5901114 (Gaia DR3 1422997676770676096): 79 pc, 2.37 mag below the ridge (f_miss ~ 0.89), the same dimming from
  BP to W2 (within 0.15 mag), v_tan 12 km/s, RV -34 +- 14 km/s, ipd_frac_multi_peak = 2, one SIMBAD reference. It was also on the
  round-1 grey-dimming shortlist. Most likely an extreme subdwarf on a disc-like orbit or a compromised astrometric solution (the
  double-peak flag hints at a close pair). Needs a spectrum ([Fe/H], RV).
* Gaia DR3 6201498747510396160: 68 pc, 2.0 mag below (f_miss ~ 0.84), v_tan 41 km/s, RV 69 +- 8 km/s (space velocity ~80 km/s),
  so probably a thick-disc subdwarf.

### Grey-dimming check
582 of 1,693 candidates have Ks and G residuals within max(0.10 mag, 10%) of each other and a flat 1/lambda slope; 52 of 60
Gaia XP spectra give a flat ratio against matched normal stars. **Limitation:** metal-poor reference stars ([M/H] < -0.7) also
look grey in this test (median Ks-G residual difference 0.00 mag), so the grey test alone cannot separate mild subdwarfs from
grey hiding. Kinematics and metallicity do most of the work.

### Non-randomness (`tables/nonrandom_summary.csv`; clean sample, 1,648 candidates, 300-500 simulations)
* f_miss pile-up: the largest local excess is at f_miss = 0.74 (257 stars vs 193 expected, z = 4.6, p = 0.024 after the
  look-elsewhere simulation). These are faint mid-M stars (median BP-RP 3.5, G 19.1), where the M-subdwarf sequence and noisy
  BP-RP colours both sit; 16% have halo-like v_tan. The spread of f_miss is 1.26 times the errors, so there is no common value.
* Sky and 3D clustering vs matched controls (colour, G, distance): none. Median 3D nearest-neighbour 7.89 pc vs 7.67 pc (p = 0.10);
  pairs within 10 degrees p = 0.70; pairs within 5 pc p = 0.65. Six co-moving pairs (wide binaries) were merged first. Candidates
  sit slightly nearer the plane (median |sin b| 0.488 vs 0.509, p = 0.007), most likely crowding affecting BP-RP.
* Too quiet: candidates are slightly noisier than controls (+0.013 dex, KS p < 0.001) and less often flagged VARIABLE
  (0.4% vs 3.4%), as expected for old stars. In the whole sample 247 stars are > 4 sigma quieter than their (G, colour) bin;
  95% are K stars near G ~ 11, which points to an instrumental change in Gaia's noise with magnitude rather than astrophysics
  (`tables/too_quiet.csv`; not yet checked star by star).
* Too blackbody: 63 of 20,633 K/early-M stars (BP-RP 1.05-2.05) sit on the blackbody curve in J-H vs H-Ks and > 4 sigma off the
  stellar ridge. The rate is 24/305 for halo kinematics but 16/15,267 for thin-disc kinematics, so metal-poor atmospheres cause it.
  Disc-kinematics candidates: 2/25. (Blackbody colours are monochromatic approximations.)

## Novelty (honest)
Finding Dyson spheres as optically under-luminous stars whose parallax and spectrophotometric distances disagree is not new:
Zackrisson et al. (2018, ApJ 862, 21) proposed it and ran a limited search on Gaia DR1 + RAVE DR5. Project Hephaistos
(Suazo et al. 2022, 2024) set limits from infrared excess, and VASCO (Villarroel et al. 2020) looks for stars that vanish.
Round 1 of this series already had a simple under-luminous branch. Comparing seismic radii and eclipsing-binary luminosities with
Gaia parallaxes is standard for testing parallaxes (Huber et al. 2017; Stassun & Torres 2021; Zinn et al. 2019). In the arXiv
searches made on 13 Dec 2026 we did not find these benchmark samples and a metallicity-corrected Gaia DR3 CMD used to set population
limits on hidden light under a no-IR-excess premise. So this phase extends Zackrisson et al. (2018) with DR3, metallicity,
interior-physics benchmarks and non-randomness tests. It should not be described as the first search of its kind.

## Deferred
* LAMOST and APOGEE [Fe/H] for the 100 pc sample (only Gaia GSP-Spec/GSP-Phot used); M-dwarf metallicities from colours.
* TESS light curves for the quietness test (only the Gaia noise proxy used); a star-by-star look at the 247 quiet K stars.
* XP spectra for more than 60 candidates; model-atmosphere fits to test "too smooth" spectra properly.
* Full grey SED fits with synthetic photometry (only ridge residuals and monochromatic blackbody colours used).
* Gaia DR3 binary_masses "+M1" solutions (excluded: M1 comes from isochrones, which already assume the luminosity being tested).
* DEBCat (Southworth): fetches from the Keele server failed on 13 Dec 2026; the Eker et al. 2018 catalogue was used instead.
* TESS seismic giants: Hon et al. 2021 give nu_max only, and their radii and luminosities come from Gaia, so they are not an independent test; Serenelli et al. 2017 dwarfs were not used.
* Sensitivity below 30% needs better metallicities and ages; hiders beyond ~90% fall into the white-dwarf region, which is excluded.
* Spectroscopic follow-up of the 22 unexplained stars, starting with 2MASS J17520480+5901114 (see the follow-up section below).
* Gaia XP spectrum of 2MASS J17520480+5901114: retrieval failed (archive DataLink errors) on 13 December 2026.

## The 22 unexplained candidates
`tables/unexplained_22.csv` lists all 22 stars with z > 3, no infrared excess and no obvious mundane cause (`tables/top_candidates.csv` has only the top 15). They are candidates for a spectrum, not detections.

## Follow-up of 2MASS J17520480+5901114 (`followup/`)
`followup/FACT_SHEET.md` and `fact_sheet.pdf` give its data, why it is interesting, the mundane explanations and the observation needed, with a finder chart (`finder_chart.png`; built by `scripts/10_finder.py` from Pan-STARRS1 and DSS2 cutouts). `followup/ARCHIVE_SEARCH.md` records the search for an existing spectrum (none found in SDSS, APOGEE, LAMOST DR10/11, RAVE DR6 or Gaia RVS; the Gaia XP spectrum and DESI were not checked). `scripts/09b_vizier_targeted.py` ran the targeted catalogue queries.

## Paper
`paper/darkforest_paper.md` is the manuscript text (Journal of the British Interplanetary Society style, no contact details). The figure for the paper is `figs/darkforest_missing_light_paper_300dpi.png` (`PAPER=1 python scripts/08_figure.py`).

## Run order (venv: ../venv)
```
../venv/bin/python scripts/01_fetch_gaia.py binary_masses nss_orbits   # Gaia archive TAP
bash scripts/01_fetch_vizier.sh                                       # Eker+18, Huber+17, APOKASC-3 (CfA VizieR), reference PDFs
../venv/bin/python scripts/01c_fetch_gaia_chunks.py; ../venv/bin/python scripts/01d_fetch_gaia_subchunks.py   # per-star Gaia extras
../venv/bin/python scripts/02_benchmarks.py    # 1a dynamical, 1b eclipsing binaries, 1c Kepler seismology
../venv/bin/python scripts/02b_apokasc.py      # 1c APOKASC-3 and vetting
../venv/bin/python scripts/03_cmd.py           # 1d CMD tests (GCNS table cached by common.remote)
../venv/bin/python scripts/04_grey.py          # 2 grey check (multi-band and XP)
../venv/bin/python scripts/05_nonrandom.py     # 3 non-randomness
../venv/bin/python scripts/06_limits.py        # population limits
../venv/bin/python scripts/07_vet.py           # candidate vetting (SIMBAD CfA mirror)
../venv/bin/python scripts/08_figure.py        # figs/darkforest_missing_light.png/.pdf (PAPER=1: 300 dpi paper version)
../venv/bin/python scripts/09b_vizier_targeted.py   # archive spectra search for the leading candidate
../venv/bin/python scripts/10_finder.py        # followup/finder_chart.png/.pdf
```
Every remote query goes through `common.remote` (retries with back-off, results cached in `work/cache/`), because CDS was down
and the Gaia archive and CfA mirror were timing out on 13 Dec 2026.

## Relations used (checked against the papers)
* Mann et al. 2019, Table 6, n = 5: log10(M/Msun) = sum a_i (M_Ks - 7.5)^i, a = (-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4),
  valid 4 < M_Ks < 11, scatter 2.0% in mass.
* Eker et al. 2018, Table 4: log L = 2.028 log M - 0.976 (0.179-0.45 Msun), 4.572 log M - 0.102 (0.45-0.72), 5.743 log M - 0.007 (0.72-1.05),
  4.329 log M + 0.010 (1.05-2.4), 3.967 log M + 0.093 (2.4-7), 2.865 log M + 1.105 (7-31).
* Bolometric corrections from the Pecaut & Mamajek (2013) dwarf table (online version in ../coldlimits/data/mamajek.txt);
  seismic zero points removed per group because giants use the dwarf BC_Ks.
* A_K/A_V = 0.114 (Cardelli, Clayton & Mathis 1989).

## References (each checked on arXiv or Crossref, 13 Dec 2026)
Cardelli, Clayton & Mathis 1989, ApJ 345, 245 · Cohen, Wheaton & Megeath 2003, AJ 126, 1090 · Eker et al. 2018, MNRAS 479, 5491 ·
Gaia Collaboration, Vallenari et al. 2023, A&A 674, A1 · Gaia Collaboration, Arenou et al. 2023, A&A 674, A34 ·
Gaia Collaboration, Smart et al. 2021, A&A 649, A6 (GCNS) · Hon et al. 2021, ApJ 919, 131 · Huber et al. 2017, ApJ 844, 102 ·
Lindegren et al. 2021, A&A 649, A4 · Mann et al. 2019, ApJ 871, 63 · Pecaut & Mamajek 2013, ApJS 208, 9 ·
Pinsonneault et al. 2025, ApJS 276, 69 · Recio-Blanco et al. 2023, A&A 674, A29 · Riello et al. 2021, A&A 649, A3 ·
Serenelli et al. 2017, ApJS 233, 23 · Stassun & Torres 2021, ApJL 907, L33 · Suazo et al. 2022, MNRAS 512, 2988 ·
Suazo et al. 2024, MNRAS 531, 695 · Torres, Andersen & Giménez 2010, A&ARv 18, 67 · Villarroel et al. 2020, AJ 159, 8 ·
Zackrisson et al. 2018, ApJ 862, 21 · Zinn et al. 2019, ApJ 878, 136.
