# Hunting the Alien Starmind: Dyson-swarm waste-heat searches within 100 pc

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25058998.svg)](https://doi.org/10.5281/zenodo.25058998)

A citizen-science search of every nearby star in public survey data for the signs of a partial Dyson swarm (a "starmind": a star wrapped in solar-powered computers), followed by a light-curve test of directional radiators.

**Result: no technosignature.** Everything flagged has a natural or likely contaminating explanation. Five stars are listed below for follow-up.

Author: James Jewiss (independent researcher, Kent, UK). This repository holds three pieces of work:

| Paper | Folder | What it does |
|---|---|---|
| **1. A null search for Dyson-swarm waste heat within 100 pc** (warm WISE excess, optical dimming, far-infrared excess, light-curve test) | repository root, [`round2/`](round2/), [`paper/`](paper/) | Results below under "The science in brief". Manuscript in the *Research Notes of the AAS* format in `paper/`. |
| **2. Far-infrared limits on cold (10–150 K) partial Dyson swarms around stars within 100 pc** | [`coldlimits/`](coldlimits/) | Hephaistos-style population limits on the fraction of 205,621 Gaia DR3 stars (163,638 of them M dwarfs) that could host a swarm with radiators at 10–150 K, from AKARI and IRAS, plus per-star Herschel depth for DEBRIS and DUNES stars. At 50 K fewer than 8.8×10⁻⁵ of testable stars host a swarm with covering fraction γ ≥ 0.9 (95%). Scripts, tables, figure and the paper (LaTeX and PDF) are in `coldlimits/`; see [`coldlimits/README.md`](coldlimits/README.md). |
| **3. A missing-light search around nearby stars (Gaia DR3 "dark-forest" test)** | [`darkforest/`](darkforest/) | Population limits on stars that are under-luminous for their interior physics with no infrared excess, from a colour–magnitude ridge with Gaia metallicities and from eclipsing-binary, Kepler asteroseismology and APOKASC-3 benchmarks. Fewer than 0.22% of 20,854 FGK stars hide 30% or more of their light and fewer than 0.014% hide 90% or more (95%, every significant star counted). 22 stars have no obvious explanation and are candidates for a spectrum only, led by 2MASS J17520480+5901114. See [`darkforest/README.md`](darkforest/README.md). |

## The science in brief

A swarm that intercepts a fraction *f* of its star's light must radiate that power again as heat. The star dims by −2.5 log(1 − *f*) magnitudes at every optical wavelength, and an extra infrared glow appears at the radiators' temperature. Earlier searches (Carrigan 2009; the Ĝ survey, Griffith et al. 2015; Zackrisson et al. 2018; Project Hephaistos, Suazo et al. 2024) looked for this. The Hephaistos M-dwarf candidates were later shown to be at risk of contamination by background dust-obscured galaxies (Ren, Garrett & Siemion 2024), and JWST resolved two of them into background galaxies (Zackrisson et al. 2026).

**Round 1 (whole-sample search).** 372,226 Gaia DR3 stars with parallax > 10 mas and parallax/error > 10, with 2MASS and AllWISE counterparts, were searched in three branches:

| Branch | What it looks for | Flagged |
|---|---|---|
| A: warm excess | WISE W3/W4 excess ≥ 5σ and ≥ 0.25 mag (W3) or ≥ 0.5 mag (W4) over an empirical photospheric locus | 806 |
| B: grey dimming | ≥ 1 mag below the empirical main sequence, with good photometry and astrometry | 3,341 |
| C: cold excess | AKARI FIS / IRAS 60 or 90 µm flux > 10× the photosphere, for stars with Ks < 7 | 50 (281 before the Ks cut) |

Shortlisted stars were vetted against SIMBAD, NVSS/FIRST radio sources within 15″ and Gaia neighbours within 10″. As sanity checks the pipeline recovered the known debris discs of HD 15407A, β Pic, 49 Cet, HD 95086 and HD 181327. The under-luminous stars turn out to be metal-poor subdwarfs, the warm-excess stars crowd towards the Galactic plane, and the far-infrared matches are dominated by chance alignments.

**Round 2 (directional radiators).** If radiators face away from the star, the swarm shows us its hot side as it transits, so the infrared should *rise* as the optical *dims* (optical/IR anti-correlation). Gaia DR4 summary photometry was retrieved for 345,407 of the stars; DR4 epoch photometry was unavailable (the DataLink service returned HTTP 500 on 9 December 2026). NEOWISE (2014–2024) and ZTF (2018 onwards) light curves were built for 104 stars. Only one star shows the radiator sign: Gaia DR3 3308700559817832576, a known flare star and T Tauri candidate, so a changing disc is the simpler explanation.

## Candidates for follow-up

Positions are Gaia DR3 (epoch J2016.0). W3 excess is in magnitudes above the photospheric locus. *T* is a two-band blackbody fit to the W3/W4 excess.

| Gaia DR3 source_id | RA (deg) | Dec (deg) | Dist (pc) | G | BP−RP | W3 excess | T (K) | NEOWISE W2 χ²/ν / amplitude (mag) | Why it is interesting |
|---|---|---|---|---|---|---|---|---|---|
| 2206430119932071936 | 336.48486 | +64.81883 | 98.6 | 16.36 | 2.79 | 2.76 | 212 | 0.9 / 0.11 | Strongest W3 excess on the shortlist; unstudied M dwarf; G = 20.3 neighbour 6.2″ away |
| 2536139400439072384 | 15.84374 | −0.59278 | 90.9 | 15.73 | 2.70 | 0.97 | 149 | 50.4 / 0.59 | 2.5 mag ZTF dip on 2019-07-09 with a simultaneous W1 dip, then IR brightening: a dusty "dipper" (wrong sign for radiators) |
| 4936999799344230400 | 33.59887 | −50.19381 | 89.5 | 15.73 | 3.18 | 1.75 | 272 | 114.9 / 0.77 | Largest IR swings of the 104; 1.2 mag over-luminous; no ZTF coverage |
| 4498941035267186304 | 271.98831 | +16.01147 | 59.5 | 14.26 | 2.73 | 2.20 | 296 | 7.8 / 0.19 | Clean high-latitude warm excess; 2021 IR brightening with slight optical brightening |
| 4755745925980823680 | 44.75643 | −42.53902 | 94.3 | 15.39 | 3.03 | 1.48 | 231 | 23.8 / 0.40 | M5 dwarf (2MASS J02590146−4232204) with unexplained IR variability; no ZTF coverage |

Full shortlists: `data/ranked_candidates.csv` (round 1) and `round2/lc_classified.csv`, `round2/targets_vetted.csv` (round 2).

## Repository layout

The cold-radiator work (paper 2) lives in [`coldlimits/`](coldlimits/), with its own README, scripts, tables, figure and paper. The missing-light work (paper 3) lives in [`darkforest/`](darkforest/), likewise with its own README, scripts, tables, figures, paper and follow-up notes. The listing below is for paper 1.

```
00_sed_model.py … 05_plots.py   Round 1 pipeline (run from the repository root)
02_get_farir.sh                  AKARI FIS BSC + IRAS PSC download (VizieR, CfA mirror)
data/                            Small round-1 results (shortlists, loci, model grids); large downloads are git-ignored
figs/                            Round-1 figures
round2/                          Round 2 pipeline (run from round2/), results and figures
round2/ztf, round2/neowise       Light curves of the highlighted stars only (the rest are re-downloadable)
paper/                           RNAAS manuscript (LaTeX, PDF, Markdown), figure and references
docs/RERUN.md                    Step-by-step rerun notes and known pitfalls
watch_log.csv                    Log of monthly reruns
```

## How to rerun

Requires Python 3.10 or later and an internet connection (all queries are anonymous).

```bash
python3 -m venv venv && source venv/bin/activate
pip install -r requirements.txt

# Round 1 (several hours; downloads ~0.5 GB into data/)
python 00_sed_model.py
python 01_query_gaia.py gaia && python 01_query_gaia.py allwise && python 01_query_gaia.py tmass
bash 02_get_farir.sh
python 03_analyse.py && python 03b_shortlist.py
python 04_vet.py && python 04b_final_rank.py && python 04c_colour_check.py
python 05_plots.py

# Round 2 (run from round2/)
cd round2
python 01_dr4_phot.py && python 02_ring_model.py && python 05_dr4_trends.py
python 10_make_targets.py
python 03_lightcurves.py targets_round1.csv && python 03_lightcurves.py targets_round2.csv
python 06_vet.py && python 04_lc_analysis.py && python 11_classify.py
python 08_dipper_plot.py && python 13_paper_figure.py
```

`round2/monthly.sh` repeats the light-curve refresh and checks whether the Gaia DR4 epoch-photometry download works yet. More detail, including pitfalls (CDS mirrors, NEOWISE saturation, Gaia TAP row limits), is in [`docs/RERUN.md`](docs/RERUN.md).

Large intermediate files (`data/gaia.csv.gz`, `data/allwise.csv.gz`, `data/tmass.csv.gz`, `data/merged.pkl`, AKARI/IRAS tables, `round2/dr4_phot.csv.gz`, `round2/dr4_merged.pkl`, query chunks and most light curves) are not committed: the scripts rebuild them from the public archives.

## Data sources

- **Gaia DR3** and **Gaia DR4** (ESA/Gaia/DPAC), via the Gaia Archive TAP service
- **2MASS** and **AllWISE**, via the Gaia best-neighbour cross-match tables
- **NEOWISE-R** single-exposure photometry and **ZTF** light curves, via the NASA/IPAC Infrared Science Archive (IRSA)
- **AKARI FIS Bright Source Catalogue** (VizieR II/298) and **IRAS Point Source Catalogue** (VizieR II/125), via the CfA VizieR mirror
- **SIMBAD**, **NVSS** and **FIRST** for vetting

The cold-radiator paper additionally uses the IRAS Faint Source Catalog (VizieR II/156A), the Herschel DEBRIS and DUNES tables (VizieR J/ApJ/801/143 and J/A+A/694/A123) and debris-disc catalogues (J/ApJS/225/15 and J/ApJS/211/25); see `coldlimits/README.md`.

Please acknowledge these surveys as their teams request if you reuse the results (see the acknowledgements in `paper/rnaas_starmind.tex`).

## AI assistance

The analysis code and the manuscript drafts of both papers were produced with the help of an AI agent (Grok Bot) under the author's supervision. The author is responsible for the content.

## Citation and licence

If you use this work, please cite it using [`CITATION.cff`](CITATION.cff) (archived on Zenodo: concept DOI [10.5281/zenodo.25058998](https://doi.org/10.5281/zenodo.25058998), v1.0.0 DOI [10.5281/zenodo.25058999](https://doi.org/10.5281/zenodo.25058999); v2.0.1 adds the cold-radiator paper). Code is released under the MIT licence; data tables, figures and text are released under CC BY 4.0. See [`LICENSE`](LICENSE).
