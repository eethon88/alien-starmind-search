# Fact sheet: 2MASS J17520480+5901114 (Gaia DR3 1422997676770676096)

13 December 2026. A one-page PDF with the finder chart is in fact_sheet.pdf (source fact_sheet.tex; chart finder_chart.png/.pdf).
Also TIC 359388612 and AllWISE J175204.77+590111.7. This is a candidate for a spectrum, not a detection: it is 2.4 mag under-luminous for its colour and is most likely a metal-poor subdwarf.

## Position and astrometry (Gaia DR3)
| Quantity | Value |
|---|---|
| J2000 | 17h52m04.81s, +59d01m11.4s |
| Epoch 2016.0 | 17h52m04.76s, +59d01m11.75s (RA 268.01984338, Dec +59.01993060) |
| Epoch 2027.3 (propagated with the Gaia proper motion) | 17:52:04.727 +59:01:11.98 |
| Galactic l, b | 87.638, +30.548 |
| Parallax, distance | 12.6267 +- 0.0222 mas (parallax/error 568), 79.2 pc |
| Proper motion | pmra -24.024, pmdec +20.156 mas/yr (v_tan 11.8 km/s) |
| Gaia radial velocity | -33.8 +- 14.4 km/s (20 transits); no RVS spectrum |
| RUWE | 1.0217 |
| ipd_frac_multi_peak | 2 (percentage of image windows with a double peak) |
| ipd_gof_harmonic_amplitude | 0.0155 |
| non_single_star | 0; no Gaia neighbour within 10 arcsec |
| BP/RP excess factor | 1.334 (normal) |

## Photometry
| Band | Magnitude |
|---|---|
| Gaia G, BP, RP | 15.3707, 16.3831, 14.3795 (BP-RP 2.0036) |
| 2MASS J, H, Ks | 13.092 +- 0.022, 12.522 +- 0.031, 12.279 +- 0.024 |
| AllWISE W1, W2 | 12.101 +- 0.023, 11.980 +- 0.021 |
| AllWISE W3 | 11.766 +- 0.172 (SNR 6.3) |
| AllWISE W4 | 9.614 is an upper limit (quality U, SNR -0.3): not a detection |
| SDSS (AB, DR17 imaging) g, r, i, z | 17.128, 15.484, 14.770, 14.362 (u 19.839; u-g 2.71) |
| TIC V | 15.802 |
| M_G, M_Ks | 10.877, 7.79 |

## Why it is interesting
* 2.366 mag below the single-star ridge in M_G at its colour (sigma 0.355 mag, z 6.67): missing fraction f_miss = 0.887 (16th to 84th percentile 0.843 to 0.918). Highest z of the 1,648 significant, infrared-clean stars in the 100 pc sample.
* Grey dimming: residuals are 2.365 (BP), 2.369 (RP), 2.347 (J), 2.414 (H), 2.373 (Ks), 2.311 (W1) and 2.226 (W2) mag, equal to within 0.2 mag.
* No infrared excess in W1 to W3 and no AKARI or IRAS detection.
* Disc-like kinematics (total space velocity about 36 km/s with the noisy RV), which is unusual for an extreme subdwarf.
* On the round-1 "grey dimming" shortlist (score 3.38). SIMBAD has no spectral type and one catalogue reference.
* No archival spectrum found (see ARCHIVE_SEARCH.md).

## Mundane explanations to test
1. Metal-poor M subdwarf: colour BP-RP 2.00 matches M0.5 to M1 (about 3,700 K) but M_Ks 7.79 matches M4 to M4.5 (Mann et al. 2019 mass about 0.21 Msun). Needs [Fe/H].
2. Compromised astrometry or an unseen companion (ipd_frac_multi_peak = 2 is small but non-zero). The star would have to be about 3.0 times farther (parallax about 4.2 mas) to sit on the ridge.
3. White dwarf plus M dwarf composite: the red SDSS u-g and normal BP/RP excess argue against, but this is qualitative; the Gaia XP spectrum could not be retrieved.
4. Blend or bad photometry: no neighbour within 10 arcsec, same dimming from BP to W2.
5. Real hiding: cannot be excluded (W3 is low signal-to-noise and W4 is a limit).

## Observation needed
Optical spectroscopy from a northern site (the star is circumpolar from the UK; best seen April to October; V about 15.8).
1. Low-resolution spectrum, R about 350 to 1000, 4000 to 8000 A: spectral type, TiO/CaH band strengths for metallicity class (Gizis 1997; Lepine, Rich and Shara 2007 zeta), H-alpha, any blue continuum from a white dwarf.
2. Radial velocity and a double-lined check: needs R of 3000 to 5000 or better (SPRAT at R about 350 cannot give a useful RV).

## Estimated exposure (order of magnitude)
Method: the Liverpool Telescope SPRAT page states that one photon per second per angstrom at 5500 A corresponds to V = 16.5. Scaling by the SDSS AB fluxes of the star (photon rate per angstrom proportional to F_nu / lambda) gives about 3.6 photons/s/A at 7500 A (i = 14.77) and 0.7 at 4700 A (g = 17.13), assuming the same throughput at every wavelength, no slit loss and no sky or read noise. With 4.6 A pixels:
* LT/SPRAT (2.0 m, R about 350): 2 x 600 s gives a photon-limited S/N of about 100 per pixel at 7500 A and about 60 at 4700 A. Ask for about 1 hour including acquisition and overheads. Confirm with the LT exposure-time calculator.
* 2.5 m class (aperture area 1.6 times LT) at R about 3000: roughly 10 to 20 minutes for S/N 30 to 50 per resolution element, allowing a factor of about 4 for slit and spectrograph losses.
* 4 m class: about half the 2.5 m time.
These are rough scalings from one sentence of documentation, not instrument-specific exposure calculations.
