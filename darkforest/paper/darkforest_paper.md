---
title: "Do nearby stars hide part of their light? Gaia DR3 limits on under-luminous stars within 100 pc"
---

**James Jewiss**

Independent researcher, Kent, UK

ORCID: 0009-0004-1723-760X

**Abstract.** A star that hides part of its light, for example behind a swarm of collectors that radiates its waste heat where nobody has looked, would look under-luminous for its interior physics, with no infrared excess and the same dimming in every band. Zackrisson et al. proposed this optical signature in 2018. Here it is tested with Gaia DR3 for 203,504 stars within 100 pc, using the missing fraction f~miss~ = 1 − L~obs~/L~pred~ and benchmarks whose luminosities do not rely on the parallax: eclipsing binaries, Kepler asteroseismology, APOKASC-3 and Gaia double-lined binaries. Counting every significant star as a possible hider, fewer than 0.22% of 20,854 FGK stars with Gaia metallicities hide 30% or more of their light and fewer than 0.014% hide 90% or more (95% confidence). The all-star test, which lacks metallicities, gives below 1.1% at 70%. Of 1,648 significant stars without infrared excess, 1,626 have a likely mundane explanation, mostly faint stars and metal-poor subdwarfs. Of the other 22, led by 2MASS J17520480+5901114, Gaia DR4 radial velocities make 4 likely mundane and 2 weakly mundane, leaving 16 unexplained. Tests for common values, clustering, quietness and blackbody-like colours show no clear signal. These are catalogue limits, not detections.

**Keywords:** technosignatures; search for extraterrestrial intelligence; Dyson sphere; Gaia; subdwarfs; asteroseismology

*Previous or intended presentation:* none. A preprint version is intended for arXiv.

# 1. Introduction

A civilisation that intercepts part of its star's light must dim the star and re-radiate the absorbed power as waste heat [1,2]. Most searches have looked for that heat in the infrared, with IRAS [3] and WISE [4], and Project Hephaistos combined Gaia, 2MASS and WISE to set upper limits on partial Dyson spheres at 100–1000 K [5,6]. The same energy argument has a second observable. If the collectors hide the star's light, the star looks under-luminous for its mass, radius or temperature, so its parallax distance is shorter than the distance expected from its spectrum or colour. Zackrisson et al. [7] proposed this test for Gaia and carried out a limited search combining Gaia DR1 with RAVE DR5. A related approach looks for stars that disappear between old and modern surveys [8].

The infrared searches depend on the waste heat being visible. A civilisation that wished to avoid detection could instead radiate at very low temperatures, where existing surveys are shallow (a companion paper treats radiators at 10–150 K [9]), or beam the heat away from the observer. In such cases the optical dimming might be the only evidence. This paper therefore asks a narrow question: how many nearby stars are under-luminous for their interior physics, show no infrared excess and dim equally in every band, and how many of them can be explained by ordinary astrophysics?

This work builds on Zackrisson et al. [7] and does not claim to be the first optical search of its kind. It adds the following. First, the full Gaia DR3 [10] 100 pc sample is compared with a single-star colour–magnitude ridge, with Gaia metallicities [11] where they exist. Second, four benchmarks whose luminosities come from interior physics, not from the parallax, are used to measure how well the method works. Third, population upper limits are given in which every significant star counts as a possible hider, whatever its likely cause. Fourth, a grey-dimming check and several tests for non-random structure are applied. The best unexplained candidate is described in Section 4 so that it can be followed up with a spectrum.

# 2. Data and method

## 2.1 Missing fraction

For a star of observed luminosity L~obs~ and predicted luminosity L~pred~, the missing fraction is f~miss~ = 1 − L~obs~/L~pred~. A star that loses a fraction f of its light, equally in every band, keeps its colour and drops by ΔM = −2.5 log~10~(1 − f) magnitudes. The significance is z = ΔM/σ, where σ combines the intrinsic faint-side scatter of the comparison population, the parallax error (2.17/(ϖ/σ~ϖ~) mag) and a floor of 0.005 mag. Only the faint side is used, because unresolved binaries and evolved stars sit above the main sequence. No parallax zero-point correction was applied. Gaia DR3 parallax biases are tens of microarcseconds [12], which is about 0.01 mag or less in absolute magnitude at 100 pc.

## 2.2 The 100 pc sample

The sample is the 100 pc Gaia DR3 sample of the companion paper [9]: 372,226 stars with parallax above 10 mas and parallax over error above 10, with 2MASS [13] photometry, from which stars with poor photometry, RUWE above 1.4 or many double-peaked image windows and white dwarfs were removed, leaving 205,621 analysis stars. Of these, 203,594 lie on or below the main sequence (not white dwarfs and not more than 1.5 mag above the ridge). The clean test sample of 203,504 stars is the subset that is in the Gaia Catalogue of Nearby Stars [14], whose random-forest cut removes most spurious parallaxes, with parallax over error above 20. Infrared-excess flags come from AllWISE W3 and W4 [15], AKARI and IRAS, as in the companion paper [9].

## 2.3 Colour–magnitude test

The single-star ridge is the clipped median M~G~ in bins of BP−RP of width 0.1 mag, built from stars with RUWE below 1.2, no Gaia non-single-star flag, no double-peaked windows, parallax over error above 20 and M~G~ above the white-dwarf divider. The faint-side scatter is measured from the half of the distribution fainter than the median and is corrected for truncation. Without metallicity it is 0.2–0.6 mag, depending on colour (0.35 mag at BP−RP = 2.0, where the leading candidate lies). Two versions of the test were run. CMD-all uses every test star without metallicity. CMD-Z uses the 20,854 FGK stars (0.5 < BP−RP < 2.0) with a good Gaia GSP-Spec [M/H] [11] (first 13 quality flags zero), and fits M~G~ = a(colour) + b(colour)[M/H] in each colour bin (median slope −0.53 mag per dex). This lowers the median faint-side scatter of these stars from 0.273 to 0.147 mag. The ridge is defined by the population itself, so these tests are relative: they find stars that are dimmer than their peers, not populations that are all dimmer.

## 2.4 Benchmarks

Four benchmarks predict the luminosity from interior physics instead of from the CMD.

- **Eclipsing binaries.** Radii and temperatures of both stars in the Eker et al. catalogue [16] give L = 4πR²σT⁴, compared with the Gaia parallax and 2MASS K~s~ and Gaia G fluxes, with bolometric corrections from Pecaut and Mamajek [17] and extinction from Cardelli et al. [18]. There are 129 systems within 300 pc and with parallax over error above 10 (127 with both bands).
- **Kepler seismology.** Scaling-relation radii with the Δν correction, effective temperatures and extinctions from Huber et al. [19] give luminosities for 301 dwarfs and subgiants and 1,685 giants, compared with Gaia parallaxes and K~s~.
- **APOKASC-3.** Asteroseismic radii for 12,281 giants [20] are compared with the Gaia-based radii in that catalogue. The catalogue's seismic scale is calibrated against Gaia, so only the scatter and the outliers are informative here, not the median.
- **Gaia double-lined binaries.** Gaia DR3 solutions with two dynamical masses (orbital plus SB2 and eclipsing plus SB2) give 15 systems within 100 pc, using the M~Ks~–mass relation of Mann et al. [21] below 0.75 M☉ and the Eker et al. mass–luminosity relation [16] above. Solutions whose primary mass comes from isochrones were excluded, because isochrones assume the luminosity being tested.

## 2.5 Confounders

Metal-poor subdwarfs sit below the solar-metallicity ridge at fixed colour. They were identified from Gaia [M/H], from tangential velocity above 100 km/s, from the total space velocity where Gaia has a radial velocity, and from SIMBAD [22] spectral types. Spurious parallaxes were flagged by Gaia Catalogue of Nearby Stars membership and parallax over error. Unresolved companions were flagged by RUWE, the fraction of double-peaked windows and the non-single-star flag [23]. White dwarf plus M-dwarf pairs were flagged by the white-dwarf divider, a BP/RP excess factor [24] and SIMBAD. Single-epoch 2MASS fluxes in eclipse were handled by requiring K~s~ and G to agree for eclipsing binaries. Blended oscillation signals were checked with Gaia neighbours and with APOGEE against seismic log g.

## 2.6 Population limits

At each hidden share X, a star is sensitive if a grey loss of X would put it at least 3σ below its prediction (and, for the CMD tests, above the white-dwarf divider). Every sensitive star with z > 3 whose measured f~miss~ is consistent with X (within 2σ) counts as a possible hider, whatever its likely cause, so the limits are conservative. The 95% limit is the one-sided Poisson upper limit [25] on that count divided by the number of sensitive stars. For the benchmarks, the scatter needed to make the core of the f~miss~ distribution unit-variance was added in quadrature.

## 2.7 Grey-dimming and non-randomness tests

For the significant stars without infrared excess, residuals from the ridge were measured in BP, G, RP, J, H, K~s~, W1 and W2. A star passes if its K~s~ and G residuals differ by less than the larger of 0.10 mag and 10% of the dip and the slope of the residual against 1/λ is equally small. For 60 stars the Gaia XP spectrum [26] was compared with the median of five matched normal stars. Non-random structure was sought by (i) scanning the distribution of f~miss~ for a pile-up at one value, with a look-elsewhere correction from simulations, (ii) comparing the sky and three-dimensional clustering of the candidates with matched controls in colour, G and distance, after merging co-moving pairs, (iii) comparing the Gaia flux-variability proxy with that of controls, and (iv) looking for K and early-M stars that sit on a blackbody curve in J−H against H−K~s~ and more than 4σ off the stellar ridge.

# 3. Results

## 3.1 Benchmarks

The benchmarks show that the method recovers zero missing light in ordinary stars (Fig. 1b). Eclipsing binaries give a median f~miss~ of −0.002 (K~s~), with a robust spread of 0.116 and a typical error of 0.048. No system is significant in both K~s~ and G once the empirical scatter is included; single-band outliers are short-period systems whose single-epoch 2MASS flux fell in eclipse, or stars seen through dust towards Ophiuchus, Scorpius and Corona Australis. The Kepler stars give a median of +0.002, a spread of 0.082 and a typical error of 0.084, with eight stars at z > 3 and five at z < −3. The extreme case, KIC 5395942 (f~miss~ close to 1.0), lies 76 pc away by its parallax but has the oscillations of a 37 R☉ giant, so the oscillation signal comes from a blended background giant. APOKASC-3 gives a median of +0.002, which is not independent because of its calibration. It has 392 stars at z > 3, of which 138 survive vetting (Gold quality, clean astrometry, no Gaia neighbour within 12″ and 3 mag, APOGEE and seismic log g in agreement, R below 30 R☉). The likely causes are errors in the seismic parameters and blends, which need light-curve re-analysis. The 15 Gaia double-lined binaries have no significant stars, but their mass errors (a median σ of about 0.7 in f~miss~) make this test weak.

## 3.2 Population limits

Table 1 and Fig. 1c give the 95% limits. The CMD-Z test is the most sensitive. A grey loss of 30% would put a star 3σ below the ridge for 4,848 of the 20,854 FGK stars, of which 5 are significant, so fewer than 0.22% of such stars hide 30% or more of their light. For 90% or more, none of 20,853 sensitive stars is a possible hider, giving below 0.014%. The all-star CMD test has no sensitivity below 50%, because its faint-side scatter without metallicity is 0.27 mag or more for FGK stars and larger for M dwarfs. It gives below 0.96% at 50% and below 1.1% at 70%, and below 0.021% at 90%. The Kepler giants give below 0.31% at 50% and the Kepler dwarfs below 1.7%. APOKASC-3 gives below 2.3% at 50% and below 0.37% at 90%. The 127 eclipsing binaries give below 8.1% at 50%. The Gaia double-lined binaries give no useful limit. Sensitivity starts at about 30% for CMD-Z, 50% for CMD-all and 15–20% for the seismic benchmarks. Because every significant star counts as a possible hider and most of them are known or likely subdwarfs, these limits are conservative. They apply to the sensitive subsets, which are not random: M dwarfs, 80% of the stars, are sensitive only above about 50%.

## 3.3 Significant stars and their explanations

In the clean sample, 1,648 stars lie more than 3σ below the ridge and show no infrared excess. Their likely explanations, applied in a fixed order, are:

- 867 faint (G > 18.5), where BP−RP is noisy;
- 384 with halo-like kinematics (v~tan~ above 100 km/s);
- 171 known subdwarfs in SIMBAD;
- 80 not grey (the K~s~ residual differs from the G residual);
- 61 with low Gaia [M/H];
- 59 with thick-disc or halo space velocities once a Gaia radial velocity is added;
- 3 white dwarfs or cataclysmic variables and 1 known eclipsing binary;
- 22 with no obvious cause yet (Table 2).

A second round of vetting with Gaia DR4 radial velocities splits these 22 into three groups. Four have a total space velocity above 100 km/s (118 to 322 km/s), which marks them as thick-disc or halo stars, so a metal-poor subdwarf is the likely explanation and they are classed as likely mundane. Two are weakly mundane: their only hint of low metallicity is a model-based GSP-Phot [M/H] of −0.8 or lower, which uses the parallax and is therefore not independent of the under-luminosity, while their kinematics are disc-like. The remaining 16 are still unexplained by the catalogue checks. Eleven of them have disc-like space velocities of 17 to 90 km/s, and five have no radial velocity, so they cannot be classed on kinematics. The explanations are likely, not proven: no star was observed spectroscopically for this paper. Twelve of the 22 have a Gaia GSP-Phot [M/H] between −0.45 and −0.78 (median −0.67) and all have tangential velocities below 100 km/s (median 50 km/s), so many are probably mildly metal-poor thick-disc stars. They are listed as candidates for follow-up only. Two are more unusual than the rest. Gaia DR3 6201498747510396160 (68 pc, 2.0 mag below the ridge, f~miss~ = 0.84, v~tan~ = 41 km/s, radial velocity 69 ± 8 km/s) has a space velocity of about 80 km/s and is probably a thick-disc subdwarf. The other is the subject of Section 4.

**Check against Gaia DR4.** Gaia DR4 was released on 2 December 2026 [32]. I cross-matched the 22 stars with it. For the leading candidate the parallax is 12.627 ± 0.022 mas in DR3 and 12.577 ± 0.016 mas in DR4, and the RUWE is 1.02 and 1.01. Its under-luminosity is unchanged at 2.37 mag below the ridge (f~miss~ = 0.89) in both releases, and DR4 gives no non-single-star solution, no chance-alignment flag and no radial velocity. No DR4 non-single-star solution was found for any of the 22, and all RUWE values stay below 1.21. For 19 of the 22 the residual below the ridge changes by 0.09 mag or less between DR3 and DR4. Three faint stars (G of about 18) are less under-luminous in DR4: the residual falls from 0.89 to 0.77 mag, from 0.94 to 0.59 mag and from 0.86 to 0.45 mag, so they are now weak candidates. DR4 therefore confirms the under-luminosity of the leading candidate and does not explain it away.

## 3.4 Grey-dimming check

Of the 1,693 candidates with at least four bands, 582 pass the grey test, and 52 of 60 Gaia XP spectra give a flat ratio to matched normal stars. The test has a limitation: metal-poor reference stars ([M/H] below −0.7) also pass it, with a median K~s~ − G residual difference of 0.00 mag. Greyness alone therefore cannot separate a mild subdwarf from grey hiding. Kinematics and metallicity do most of the work.

## 3.5 Non-randomness

None of the tests shows a signal that ordinary stars do not explain.

- *Common values.* The largest local excess in f~miss~ is at 0.74 (257 stars against 193 expected, z = 4.6, p = 0.024 after the look-elsewhere simulation). These are faint mid-M stars (median BP−RP 3.5, G = 19.1) where the M-subdwarf sequence and noisy colours both sit, and 16% have halo-like velocities. The spread of f~miss~ is 1.26 times the errors, so there is no single common value.
- *Clustering.* Against matched controls the median three-dimensional nearest-neighbour distance is 7.89 pc against 7.67 pc (p = 0.10), pairs within 10° have p = 0.70 and pairs within 5 pc have p = 0.65, after six co-moving pairs were merged. The candidates sit slightly closer to the Galactic plane (median |sin b| 0.488 against 0.509, p = 0.007), most likely because crowding affects BP−RP.
- *Too quiet.* The candidates are slightly noisier than their controls (+0.013 dex, KS p < 0.001) and are less often flagged variable (0.4% against 3.4%), as expected for old stars. In the whole sample 247 stars are more than 4σ quieter than their (G, colour) bin (6.5 expected for a Gaussian), but 95% are K stars near G = 11, which points to a change in Gaia's noise with magnitude and not to astrophysics. They have since been examined star by star. The global scatter used for the 4σ cut is too small at G = 9.5–12, where most of them lie. With a scatter measured locally in 0.5 mag bins of G, 244 of the 247 are no longer more than 4σ quiet, and the 3 that remain are consistent with the 6.5 expected by chance for a Gaussian tail.
- *Too blackbody.* Of 20,633 K and early-M stars, 63 sit on the blackbody curve in J−H against H−K~s~ and more than 4σ off the stellar ridge: 24 of 305 stars with halo kinematics but 16 of 15,267 with thin-disc kinematics, so metal-poor atmospheres are the likely cause. Two of 25 candidates with disc kinematics remain. The blackbody colours are monochromatic approximations.

# 4. The leading candidate: 2MASS J17520480+5901114

The star with the highest significance is 2MASS J17520480+5901114 (Gaia DR3 1422997676770676096, also TIC 359388612 and AllWISE J175204.77+590111.7). Table 3 lists its properties. At 79.2 pc it lies 2.37 mag below the ridge at its colour (σ = 0.355 mag, z = 6.7), which gives f~miss~ = 0.89 (16th–84th percentile 0.84–0.92). Its residuals in BP, RP, J, H, K~s~, W1 and W2 are 2.37, 2.37, 2.35, 2.41, 2.37, 2.31 and 2.23 mag, so the dimming is grey to within 0.2 mag. It has no infrared excess in W1–W3, no AKARI or IRAS detection and a white-dwarf probability of 2×10⁻¹² in Gaia. The W4 magnitude in AllWISE (9.61) is an upper limit of quality U with a signal-to-noise ratio below zero and is not a detection. SIMBAD [22] lists no spectral type and a single catalogue reference. It was also on the shortlist of an earlier, simpler under-luminous search by the same author. No spectrum was found in SDSS DR17 and DR19 (including APOGEE), LAMOST DR10 and DR11 or RAVE DR6 (queried on 13 December 2026), and Gaia has no RVS spectrum for it.

The colour and the near-infrared luminosity disagree. The colour BP−RP = 2.00 corresponds to an M0.5–M1 dwarf with an effective temperature of about 3,700 K in the Pecaut and Mamajek table [17], whereas M~Ks~ = 7.79 corresponds to M4–M4.5 (3,100–3,200 K) in the same table and to a mass of about 0.21 M☉ in the relation of Mann et al. [21]. A star of that mass is too cool to have this colour unless it is metal-poor. That is the most likely reading: a subdwarf of unusually low metallicity. However, the kinematics are disc-like. The tangential velocity is 11.8 km/s and, with the noisy Gaia radial velocity of −34 ± 14 km/s, the total space velocity is about 36 km/s. Metal-poor subdwarfs usually move faster, so this star is less well explained by metallicity than most of the 22.

The other mundane explanations are as follows.

- **Compromised astrometry.** To be as luminous as the ridge, the star would have to be about 3.0 times farther away (a parallax of about 4.2 mas, not 12.63 ± 0.02 mas). The parallax significance is 568 and the RUWE is 1.02, so a simple error is unlikely. However, 2% of the image windows are double-peaked (ipd_frac_multi_peak = 2), which can indicate a close companion that biases the astrometry. Zackrisson et al. [7] found that an unseen companion probably explained their followed-up outlier.
- **Unresolved binary.** A close pair of similar stars would be brighter than a single star, not fainter, so a binary alone does not explain the dimming. A faint, hot companion would change the colour instead.
- **White dwarf plus M dwarf.** A blue excess would move the colour. The SDSS u−g is 2.71 and the Gaia BP/RP excess factor is a normal 1.33, which is qualitatively against a composite, but this was not modelled and the XP spectrum has not been analysed.
- **Photometric contamination.** No Gaia source lies within 10″ and the dimming is the same from BP to W2, which argues against a blend.
- **Hiding.** If the dimming were real, 7.8 times the observed luminosity would have to be emitted somewhere other than W1–W3. This cannot be excluded, because W3 has a signal-to-noise ratio of only 6.3 and W4 is an upper limit, and because a grey test cannot separate hiding from a metal-poor star.

A low-resolution optical spectrum would separate these cases. It gives the spectral type, the TiO and CaH band strengths that classify M dwarfs and subdwarfs by metallicity [27,28], any composite with a hot companion, and a first radial velocity. A resolution of R of a few thousand would also show whether the lines are double. At a declination of +59° the star is circumpolar from the UK.

# 5. Comparison with previous work

Zackrisson et al. [7] proposed the optical-subluminosity test and used Gaia DR1 with RAVE DR5. A small fraction of stars showed distance discrepancies of the expected type, and follow-up high-resolution spectroscopy of one of them, TYC 6111-1162-1, suggested an unseen binary companion biasing the astrometry. Project Hephaistos [5,6] set limits from infrared excess, and VASCO [8] searches for stars that vanish. Comparing seismic radii and eclipsing-binary luminosities with Gaia parallaxes is standard for testing the parallaxes themselves [19,29,30]. In literature searches made on 13 December 2026 I did not find a work that combines such benchmarks with a metallicity-corrected Gaia DR3 colour–magnitude test to set population limits on hidden light under a no-infrared-excess premise, but those searches were limited and this should not be read as a claim of priority. This work extends Zackrisson et al. [7] with DR3, metallicity, interior-physics benchmarks, population limits and non-randomness tests.

# 6. Limitations

The CMD tests are relative to the population ridge. They would not detect a state in which all stars of a type are equally dimmed, and only the benchmarks (which rely on interior physics) test that, over a narrow range of stellar types. The benchmarks are biased to bright, evolved or eclipsing stars, not the M dwarfs that dominate the sample. Sensitivity below 30% would need better metallicities and ages. Hiders that lose more than about 90% of their light fall into the white-dwarf region, which was excluded. Gaia GSP-Spec and GSP-Phot metallicities are available for a minority of stars, and LAMOST and APOGEE metallicities were not used for the 100 pc sample. TESS light curves and model-atmosphere fits to the XP spectra were not done; the 247 quiet stars have now been checked star by star (Section 3.5). The grey test cannot separate mild subdwarfs from hiding. The likely explanations in Section 3.3 were assigned from catalogue data alone. DEBCat was unreachable on 13 December 2026, so the Eker et al. catalogue was used. Finally, Gaia XP spectra could not be retrieved for the leading candidate or for the other 21 stars, because the archive services failed repeatedly, so no comparison with M-dwarf and subdwarf templates was possible. DESI DR1 was not checked for 21 of the 22 stars, and only partly for the leading candidate, because the Data Lab service was unavailable. SDSS DR17 and LAMOST DR10 and DR11 gave no stellar spectrum for the leading candidate.

# 7. Conclusions

Within 100 pc, fewer than about 0.2% of FGK stars appear to hide 30% or more of their light, and fewer than 0.02% hide 90% or more (95% confidence, counting every significant star as a possible hider). For all stars, including M dwarfs, the limits are about 1% at 50–70% hidden light. Of 1,648 significant stars without infrared excess, 1,626 have a likely mundane explanation. Of the remaining 22, 4 have halo-like space velocities in Gaia DR4 and 2 are weakly mundane, and the other 16 should be treated as candidates for a spectrum, not as detections, and the best of them, 2MASS J17520480+5901114, is mainly a test of whether an unusually metal-poor subdwarf with disc kinematics exists. A spectrum of it would resolve the question quickly.

# Acknowledgements

AI disclosure: Under my supervision, an AI agent (Grok Bot) wrote and ran the analysis code, drafted the text and gathered references. I verified all content and take full responsibility for it.

This work used data from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC); from the Two Micron All Sky Survey; from the Wide-field Infrared Survey Explorer; from the Sloan Digital Sky Survey; from the Kepler mission; from APOGEE and APOKASC-3; and from the Pan-STARRS1 and Digitized Sky Surveys images used to check the position of the leading candidate. It also used the SIMBAD database and VizieR catalogue service (CDS, Strasbourg; CfA mirrors).

Data availability: the scripts, tables and figure are available on GitHub (https://github.com/eethon88/alien-starmind-search, folder darkforest/) and archived on Zenodo [31] (version 3.1.1, doi:10.5281/zenodo.25160161). The code for the companion paper [9] is archived on Zenodo (doi:10.5281/zenodo.25153927).

# References

[1] F.J. Dyson, "Search for Artificial Stellar Sources of Infrared Radiation", Science, 131, pp.1667-1668, 1960, doi:10.1126/science.131.3414.1667.

[2] J.T. Wright, "Dyson Spheres", Serbian Astronomical Journal, 200, pp.1-18, 2020, doi:10.2298/SAJ2000001W.

[3] R.A. Carrigan, "IRAS-based Whole-Sky Upper Limit on Dyson Spheres", Astrophysical Journal, 698, pp.2075-2086, 2009, doi:10.1088/0004-637X/698/2/2075.

[4] J.T. Wright, B. Mullan, S. Sigurdsson and M.S. Povich, "The Ĝ Infrared Search for Extraterrestrial Civilizations with Large Energy Supplies. I. Background and Justification", Astrophysical Journal, 792, 26, 2014, doi:10.1088/0004-637X/792/1/26.

[5] M. Suazo, E. Zackrisson, J.T. Wright, A.J. Korn and M. Huston, "Project Hephaistos – I. Upper limits on partial Dyson spheres in the Milky Way", Monthly Notices of the Royal Astronomical Society, 512, pp.2988-3000, 2022, doi:10.1093/mnras/stac280.

[6] M. Suazo, E. Zackrisson, P.K. Mahto et al., "Project Hephaistos – II. Dyson sphere candidates from Gaia DR3, 2MASS, and WISE", Monthly Notices of the Royal Astronomical Society, 531, pp.695-707, 2024, doi:10.1093/mnras/stae1186.

[7] E. Zackrisson, A.J. Korn, A. Wehrhahn and J. Reiter, "SETI with Gaia: The Observational Signatures of Nearly Complete Dyson Spheres", Astrophysical Journal, 862, 21, 2018, doi:10.3847/1538-4357/aac386.

[8] B. Villarroel, J. Soodla, S. Comerón et al., "The Vanishing and Appearing Sources during a Century of Observations Project. I. USNO Objects Missing in Modern Sky Surveys and Follow-up Observations of a Missing Star", Astronomical Journal, 159, 8, 2020, doi:10.3847/1538-3881/ab570f.

[9] J. Jewiss, "Far-infrared limits on cold (10–150 K) partial Dyson swarms around stars within 100 pc", submitted to the Journal of the British Interplanetary Society, 2026. Code and data: Zenodo, doi:10.5281/zenodo.25153927.

[10] Gaia Collaboration, A. Vallenari, A.G.A. Brown et al., "Gaia Data Release 3: Summary of the content and survey properties", Astronomy & Astrophysics, 674, A1, 2023, doi:10.1051/0004-6361/202243940.

[11] Gaia Collaboration, A. Recio-Blanco et al., "Gaia Data Release 3: Analysis of RVS spectra using the General Stellar Parametriser from spectroscopy", Astronomy & Astrophysics, 674, A29, 2023.

[12] L. Lindegren, U. Bastian et al., "Gaia Early Data Release 3: Parallax bias versus magnitude, colour, and position", Astronomy & Astrophysics, 649, A4, 2021, doi:10.1051/0004-6361/202039653.

[13] M.F. Skrutskie, R.M. Cutri, R. Stiening et al., "The Two Micron All Sky Survey (2MASS)", Astronomical Journal, 131, pp.1163-1183, 2006, doi:10.1086/498708.

[14] Gaia Collaboration, R.L. Smart et al., "Gaia Early Data Release 3: The Gaia Catalogue of Nearby Stars", Astronomy & Astrophysics, 649, A6, 2021, doi:10.1051/0004-6361/202039498.

[15] E.L. Wright, P.R.M. Eisenhardt et al., "The Wide-field Infrared Survey Explorer (WISE): Mission Description and Initial On-orbit Performance", Astronomical Journal, 140, pp.1868-1881, 2010, doi:10.1088/0004-6256/140/6/1868.

[16] Z. Eker et al., "Interrelated main-sequence mass–luminosity, mass–radius, and mass–effective temperature relations", Monthly Notices of the Royal Astronomical Society, 479, pp.5491-5511, 2018, doi:10.1093/mnras/sty1834.

[17] M.J. Pecaut and E.E. Mamajek, "Intrinsic Colors, Temperatures, and Bolometric Corrections of Pre-main-sequence Stars", Astrophysical Journal Supplement Series, 208, 9, 2013, doi:10.1088/0067-0049/208/1/9.

[18] J.A. Cardelli, G.C. Clayton and J.S. Mathis, "The relationship between infrared, optical, and ultraviolet extinction", Astrophysical Journal, 345, pp.245-256, 1989, doi:10.1086/167900.

[19] D. Huber, J. Zinn et al., "Asteroseismology and Gaia: Testing Scaling Relations Using 2200 Kepler Stars with TGAS Parallaxes", Astrophysical Journal, 844, 102, 2017, doi:10.3847/1538-4357/aa75ca.

[20] M.H. Pinsonneault, J.C. Zinn, J. Tayar, A. Serenelli et al., "APOKASC-3: The Third Joint Spectroscopic and Asteroseismic Catalog for Evolved Stars in the Kepler Fields", Astrophysical Journal Supplement Series, 276, 69, 2025, doi:10.3847/1538-4365/ad9fef.

[21] A.W. Mann, T. Dupuy et al., "How to Constrain Your M Dwarf. II. The Mass–Luminosity–Metallicity Relation from 0.075 to 0.70 Solar Masses", Astrophysical Journal, 871, 63, 2019, doi:10.3847/1538-4357/aaf3bc.

[22] M. Wenger, F. Ochsenbein, D. Egret et al., "The SIMBAD astronomical database", Astronomy & Astrophysics Supplement Series, 143, pp.9-22, 2000, doi:10.1051/aas:2000332.

[23] Gaia Collaboration, F. Arenou et al., "Gaia Data Release 3: Stellar multiplicity, a teaser for the hidden treasure", Astronomy & Astrophysics, 674, A34, 2023.

[24] M. Riello et al., "Gaia Early Data Release 3: Photometric content and validation", Astronomy & Astrophysics, 649, A3, 2021.

[25] N. Gehrels, "Confidence limits for small numbers of events in astrophysical data", Astrophysical Journal, 303, pp.336-346, 1986, doi:10.1086/164079.

[26] F. De Angeli, M. Weiler et al., "Gaia Data Release 3: Processing and validation of BP/RP low-resolution spectral data", Astronomy & Astrophysics, 674, A2, 2023, doi:10.1051/0004-6361/202243680.

[27] J.E. Gizis, "M-Subdwarfs: Spectroscopic Classification and the Metallicity Scale", Astronomical Journal, 113, pp.806-822, 1997, doi:10.1086/118302.

[28] S. Lépine, R.M. Rich and M.M. Shara, "Revised Metallicity Classes for Low-Mass Stars: Dwarfs (dM), Subdwarfs (sdM), Extreme Subdwarfs (esdM), and Ultrasubdwarfs (usdM)", Astrophysical Journal, 669, pp.1235-1247, 2007, doi:10.1086/521614.

[29] K.G. Stassun and G. Torres, "Parallax Systematics and Photocenter Motions of Benchmark Eclipsing Binaries in Gaia EDR3", Astrophysical Journal Letters, 907, L33, 2021, doi:10.3847/2041-8213/abdaad.

[30] J.C. Zinn, M.H. Pinsonneault, D. Huber and D. Stello, "Confirmation of the Gaia DR2 Parallax Zero-point Offset Using Asteroseismology and Spectroscopy in the Kepler Field", Astrophysical Journal, 878, 136, 2019, doi:10.3847/1538-4357/ab1f66.

[31] J. Jewiss, "Hunting the Alien Starmind: Dyson-swarm waste-heat and missing-light searches within 100 pc (version 3.1.1, folder darkforest/)", Zenodo, 2026, doi:10.5281/zenodo.25160161.

[32] Gaia Collaboration, A.G.A. Brown, A. Vallenari et al., "Gaia Data Release 4: Content and Properties", Astronomy & Astrophysics, accepted, 2026, arXiv:2612.06191. Data: ESA Gaia archive, https://gea.esac.esa.int/archive/. No journal DOI was available when this reference was checked.

# Tables and figures

**Table 1.** 95% upper limits on the fraction of stars hiding at least X of their light, as a percentage, with the number of significant stars counted as possible hiders and the number of sensitive stars in brackets (k/N). A dash marks tests with no sensitive stars at that X.

| Test | X ≥ 30% | X ≥ 50% | X ≥ 70% | X ≥ 90% |
|------------------|---------------------|---------------------|-----------------------|---------------------|
| CMD with Gaia [M/H], FGK (20,854) | 0.22% (5/4,848) | 0.065% (3/11,947) | 0.023% (1/20,854) | 0.014% (0/20,853) |
| CMD, all clean stars (203,504) | – | 0.96% (178/21,024) | 1.1% (1,100/104,934) | 0.021% (31/200,311) |
| Kepler seismic giants (1,685) | 0.98% (6/1,206) | 0.31% (1/1,523) | 0.3% (1/1,593) | 0.29% (1/1,625) |
| Kepler seismic dwarfs and subgiants (301) | 2.8% (0/106) | 1.7% (0/174) | 1.3% (0/223) | 1.2% (0/243) |
| APOKASC-3 seismic giants (12,281) | 2.6% (195/8,492) | 2.3% (202/10,030) | 1.6% (151/11,091) | 0.37% (32/11,593) |
| Eclipsing binaries (127) | – | 8.1% (0/37) | 2.7% (0/109) | 2.6% (0/115) |
| Gaia double-lined binaries (15) | – | – | 75% (0/4) | 50% (0/6) |

**Table 2.** The 22 significant stars (z > 3, no infrared excess) with no obvious mundane cause yet, in order of significance. They are candidates for spectroscopic follow-up only. After the Gaia DR4 vetting (Section 3.3), 4 are likely mundane, 2 are weakly mundane and 16 are still unexplained. The distance d is in pc, v~tan~ is the tangential velocity and RV the Gaia radial velocity, both in km/s.

| Gaia DR3 source_id | d | G | BP−RP | f~miss~ | z | v~tan~ | RV |
|----------------------------------|--------|--------|---------|--------|------|--------|--------|
| 1422997676770676096 | 79.2 | 15.37 | 2.00 | 0.89 | 6.7 | 12 | -34 |
| 6201498747510396160 | 68.5 | 15.13 | 2.14 | 0.84 | 4.5 | 41 | 69 |
| 4179657392729744640 | 90.0 | 15.55 | 2.12 | 0.83 | 4.4 | 88 | – |
| 803467267303368448 | 82.9 | 14.56 | 1.99 | 0.74 | 4.2 | 67 | -18 |
| 2023265467174399360 | 74.1 | 14.28 | 1.99 | 0.74 | 4.2 | 18 | -33 |
| 6275612462646556672 | 48.2 | 13.08 | 1.94 | 0.70 | 4.0 | 54 | 7 |
| 2011565220332867584 | 26.7 | 10.04 | 1.50 | 0.51 | 3.9 | 11 | – |
| 603428856251332608 | 67.9 | 14.09 | 2.03 | 0.71 | 3.7 | 50 | -1 |
| 4245321253632179840 | 68.2 | 13.77 | 1.96 | 0.67 | 3.7 | 64 | – |
| 5336563733671917184 | 93.0 | 14.78 | 2.04 | 0.70 | 3.5 | 22 | 32 |
| 5708245564860041472 | 89.4 | 16.93 | 2.52 | 0.84 | 3.4 | 7 | – |
| 1272477730383842560 | 72.7 | 15.94 | 2.36 | 0.84 | 3.4 | 68 | – |
| 2685525647258682240 | 30.3 | 15.15 | 2.80 | 0.79 | 3.3 | 38 | – |
| 3173599339864084096 | 36.0 | 10.64 | 1.53 | 0.46 | 3.3 | 7 | 15 |
| 6094595843284246400 | 84.5 | 18.09 | 3.33 | 0.56 | 3.2 | 83 | – |
| 2101260866366552960 | 92.4 | 18.20 | 3.28 | 0.58 | 3.2 | 3 | – |
| 2970924952769347712 | 63.5 | 15.22 | 2.29 | 0.80 | 3.2 | 59 | 33 |
| 5507514220970670080 | 98.0 | 15.17 | 2.12 | 0.71 | 3.1 | 50 | – |
| 2255222391522455168 | 87.6 | 18.28 | 3.39 | 0.55 | 3.1 | 20 | – |
| 5166727841840748032 | 62.6 | 13.70 | 2.03 | 0.65 | 3.1 | 73 | -6 |
| 2231095601715939200 | 74.1 | 13.57 | 1.92 | 0.59 | 3.0 | 55 | 11 |
| 5286219879331112832 | 91.9 | 13.27 | 1.73 | 0.48 | 3.0 | 53 | 79 |

**Table 3.** Properties of 2MASS J17520480+5901114 (Gaia DR3 1422997676770676096). Coordinates are J2000 (epoch 2016.0 in Gaia).

| Quantity | Value |
|---|---|
| Position (J2000) | 17h 52m 04.81s, +59° 01′ 11.4″ (l = 87.64°, b = +30.55°) |
| Parallax; distance | 12.627 ± 0.022 mas; 79.2 pc |
| Proper motion (Gaia, epoch 2016.0) | μ~α~ = −24.02, μ~δ~ = +20.16 mas/yr; v~tan~ = 11.8 km/s |
| Gaia radial velocity | −33.8 ± 14.4 km/s (20 transits) |
| G, BP, RP | 15.371, 16.383, 14.380 (BP−RP = 2.004) |
| J, H, K~s~ (2MASS) | 13.092 ± 0.022, 12.522 ± 0.031, 12.279 ± 0.024 |
| W1, W2, W3 (AllWISE) | 12.101 ± 0.023, 11.980 ± 0.021, 11.766 ± 0.172 (W4: upper limit only) |
| SDSS g, r, i | 17.128, 15.484, 14.770 (u−g = 2.71) |
| M~G~; M~Ks~ | 10.88; 7.79 |
| Residual below the ridge | 2.366 mag in G (σ = 0.355; z = 6.7); f~miss~ = 0.887 (0.843–0.918) |
| RUWE; ipd_frac_multi_peak; non-single-star flag | 1.02; 2; 0 |
| BP/RP excess factor | 1.334 |

![**Fig. 1.** (a) Gaia DR3 colour–magnitude diagram for the 203,504 clean stars within 100 pc, with the single-star ridge and the ridge shifted by 50% and 90% hidden light. The 1,648 stars that are more than 3σ below the ridge with no infrared excess are marked: faint (grey), with a likely subdwarf or other explanation (blue) and with no obvious cause yet (red). (b) Distribution of f~miss~ for the benchmarks and the metallicity-corrected CMD test. (c) 95% upper limits on the fraction of stars hiding at least X of their light, counting every significant star as a possible hider. (d) Sky positions in Galactic coordinates of the explained (blue) and unexplained (red) candidates.](../figs/darkforest_missing_light_paper_300dpi.png){width=100%}
