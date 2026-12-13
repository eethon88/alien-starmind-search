# Cold-radiator limits (10–150 K) for the Gaia DR3 100 pc sample

Population upper limits, in the style of Project Hephaistos I (Suazo et al. 2022, Fig. 9), on the fraction of
nearby stars that could host a partial Dyson swarm whose radiators run at T = 10–150 K, together with per-star
limits for the Herschel/PACS-pointed DEBRIS and DUNES samples.

This folder accompanies the paper in `paper/` (submission to the Journal of the British Interplanetary Society, with an arXiv preprint).

## What is in this folder

| Path | Contents |
|---|---|
| `scripts/` | the pipeline (run in order, see below) and `common.py` (shared constants, colour corrections, model) |
| `data/` | downloaded catalogues (re-creatable with `scripts/01_fetch.sh`) |
| `work/` | intermediate parquet files (re-creatable) |
| `tables/` | results (CSV) |
| `figs/` | the paper figure |
| `refs/` | AKARI FIS BSC release note and IRAS colour-correction tables used for the detection limits and colour corrections |
| `paper/` | the draft note (AASTeX 6.3.1, `coldlimits.tex`), its PDF (`coldlimits.pdf`), the figure copy and the Table 1 rows. The note is a draft and has not been submitted anywhere. |

## Run order

Requires Python 3.10 or later with numpy, pandas, scipy, astropy, astroquery, matplotlib, pyarrow, requests, healpy (a virtual environment is recommended).
Step 02 reads the round-1 Gaia DR3 100 pc file in `../data/` (build it first with the round-1 scripts in the repository root). `work/` and `data/` are not committed; steps 01–05 recreate them.

```
bash scripts/01_fetch.sh                 # catalogues (VizieR CfA mirror), Logue (2026) archive for comparison
python scripts/02_sample.py   # Gaia DR3 100 pc sample, quality cuts, Teff, L, spectral class
python scripts/03_catalogues.py   # AKARI/IRAS loading, local detection limits (HEALPix log N-log S peaks)
python scripts/04_perstar.py      # per-star gamma limits; then the chance-alignment and robustness runs:
for s in "180 0" "-180 0" "0 180" "0 -180"; do python scripts/04_perstar.py --shift $s; done
python scripts/04_perstar.py --all   # all non-WD stars without quality cuts (robustness)
python scripts/05_population.py   # population limits on (T, gamma)
python scripts/06_candidates.py   # candidate list + SIMBAD vetting (CfA SIMBAD TAP mirror; ~10 min first time)
python scripts/06b_vet_classes.py # debris-disc catalogues, vetting classes, chance comparison
python scripts/07_herschel.py     # Herschel/PACS per-star depth (DEBRIS+DUNES FGK, DEBRIS M)
python scripts/08_figure.py       # figs/coldlimits_exclusion.pdf/.png
python scripts/09_tables.py       # tables/perstar_limits.csv.gz
python scripts/10_paper_table.py  # paper/table1_rows.tex (Table 1 of the note)
cd paper && cp ../figs/coldlimits_exclusion.pdf . && /home/box/bin/tectonic coldlimits.tex   # builds coldlimits.pdf
```

## Model (short)

A swarm intercepting a fraction gamma of the starlight re-radiates gamma L* as a blackbody at T; the star is
dimmed by the same fraction. Against the observed (already dimmed) bolometric flux F_bol,obs the radiator flux
density is gamma/(1 - gamma) F_bol,obs pi B_nu(T)/(sigma T^4), multiplied by the catalogue colour correction K(T).
The photosphere is the Rayleigh-Jeans extrapolation of 2MASS Ks (a Teff blackbody when Ks is missing).
For each star and T, gamma_max is the largest gamma allowed by every band (detections: S_obs(1 + 2 err);
IRAS upper limits; otherwise the local detection limit), and gamma_det is the gamma at which the swarm alone would
have been detected. A star is *testable* at (T, gamma0) if gamma0 >= gamma_det.

## Statistics

* `f_comp` = (candidates + untested)/N: Suazo-style hard bound on the fraction of the whole group.
* `f95` = P95(k)/(N_test * 0.943): one-sided 95% Poisson upper limit among testable stars, with every
  candidate (including debris discs and chance alignments) counted as a possible swarm, and a 5.7% sky-coverage
  correction (AKARI 1.7% unobserved, IRAS 4% unobserved).
* Chance alignments: the per-star step re-run with all stellar positions shifted 3 arcmin in four directions.

## Tables

| File | Contents |
|---|---|
| `population_limits.csv` | all stars: per (T, gamma) the counts excluded / candidate / untested / testable, f_comp, f95, chance expectation |
| `population_limits_by_class.csv` | the same for all, FGK, M, OBA, F, G, K |
| `perstar_limits.csv.gz` | per star (205,621): matches, gamma_max and gamma_det at the 14 temperatures |
| `herschel_perstar_limits.csv` | per star gamma_max for 204 DEBRIS+DUNES FGK stars and 94 DEBRIS M dwarfs |
| `herschel_population_limits.csv` | Herschel-sample population limits and depth percentiles |
| `candidates_vetted.csv` | every star with a far-IR detection that allows a swarm somewhere on the grid, with SIMBAD / debris-disc vetting |
| `candidates_vetting_summary.csv` | vetting classes by spectral class, against the chance-alignment expectation |

## Caveats

* Catalogue non-detections give sensitivity-limited bounds only (AKARI WIDE-S 0.55 Jy floor, IRAS PSC/FSC
  local log N–log S peaks). No new photometry was done.
* Isotropic, single-temperature blackbody radiators; no self-shadowing or anisotropic emission.
* Colour corrections: AKARI table (release note Table 2); IRAS table held at its 40 K value below 40 K;
  PACS from a top-hat approximation capped at 1. Each choice weakens rather than strengthens a limit.
* AKARI positions have no per-source error column in VizieR; a fixed 20 arcsec match radius is used.
* Stars are classed by Gaia BP-RP colour; evolved stars in the 100 pc volume are kept (Suazo et al. did the same)
  and appear among the candidates when their far-IR photosphere exceeds the Ks Rayleigh-Jeans extrapolation.
* The Herschel PACS Point Source Catalogue and the SPIRE PSC were not used (see the paper draft).

## Results in brief (analysis sample, N = 205,621)

One-sided 95% limits f95 on the fraction of testable stars hosting a swarm with covering fraction >= gamma:

| T | all, gamma >= 0.9 | FGK, gamma >= 0.9 | M, gamma >= 0.9 | FGK, gamma >= 0.01 | M, gamma >= 0.1 |
|---|---|---|---|---|---|
| 20 K | 2.4e-4 (191,204 testable) | 7.7e-5 (41,311) | 3.1e-4 (149,221) | 8.9e-4 (10,894) | 2.0e-3 (3,349) |
| 50 K | 8.8e-5 (204,225) | 7.7e-5 (41,311) | 1.1e-4 (162,242) | 4.4e-4 (22,127) | 4.5e-4 (21,536) |
| 100 K | 1.0e-4 (201,811) | 1.2e-4 (41,311) | 1.2e-4 (159,828) | 1.6e-4 (19,386) | 4.2e-4 (15,839) |

Herschel/PACS per-star depth at 50 K: median gamma_max 4e-6 for 202 DEBRIS+DUNES FGK stars, 8e-5 for 85 DEBRIS M dwarfs.
