# Starmind: how to rerun the hunt (notes written 9 Dec 2026)
Everything runs from the repository root in a virtual environment: `python3 -m venv venv && venv/bin/pip install -r requirements.txt`. Commands below use `venv/bin/python`.
All queries are anonymous (Gaia TAP caps 50,000 rows per job; scripts chunk and cache). Outputs are cached, so reruns skip finished work. Delete a cache file to force a refresh.

## Quick monthly run (about 30–60 minutes, mostly ZTF fetches)
    cd round2 && PY=../venv/bin/python nohup ./monthly.sh > log_monthly.txt 2>&1 &
It (1) probes the Gaia DR4 epoch-photometry download, (2) refetches ZTF (NEOWISE ended in 2024; its cached files are final), (3) reruns analysis and classification, (4) appends a line to `watch_log.csv`.
Then read `round2/lc_classified.csv` and the `new_flags` column of `watch_log.csv`, and vet any new flag (step 06 below).
**If `round2/dr4_epoch/epoch_ok.flag` exists, DR4 epoch photometry works**: download light curves for the flagged stars (`Gaia.load_data(ids=[...], data_release='Gaia DR4', retrieval_type='EPOCH_PHOTOMETRY', data_structure='DATAMODEL_STANDARD', format='csv')`, see 09_dr4_epoch_retry.py) and look for secular fading and optical/IR anti-correlation. On 9 Dec 2026 it returned HTTP 500 (not working).

## Full pipeline, step by step
### Round 1 (whole-sample search; slow, hours; rerun only for a new Gaia release)
Order and outputs (run from the repository root; outputs in `data/` and `figs/`):
1. `venv/bin/python 00_sed_model.py` -> data/sed_models.json, detectability_grid.csv
2. `venv/bin/python 01_query_gaia.py gaia`, then `... allwise`, then `... tmass` -> data/gaia.csv.gz (372,226 stars <100 pc), allwise.csv.gz, tmass.csv.gz (chunks cached in data/chunks)
3. `bash 02_get_farir.sh` -> data/akari_fis.tsv, iras_psc.tsv (CfA VizieR mirror; CDS Strasbourg was down)
4. `venv/bin/python 03_analyse.py` -> data/merged.pkl (all derived columns); `03b_shortlist.py` -> data/shortlist*.csv
5. `venv/bin/python 04_vet.py` (SIMBAD via simbad.cfa.harvard.edu, NVSS/FIRST, Gaia neighbours) -> data/shortlist_vetted.csv; `04b_final_rank.py` -> data/ranked_candidates.csv; `04c_colour_check.py`; `05_plots.py` -> figs/
### Round 2 (in `round2/`; run in this order)
- `01_dr4_phot.py` Gaia DR4 summary photometry for the round-1 ids (chunks of 5,000, 3 threads, cached in chunks/) -> dr4_phot.csv.gz. Do not join all_source_flags in the same query (HTTP 500).
- `02_ring_model.py` -> ring_model.json (toy ring model of a transit dip versus outward-radiator IR).
- `05_dr4_trends.py` -> dr4_merged.pkl, secular_dimmers.csv (DR3->DR4 mean-G fading + slow-variable cut).
- `10_make_targets.py` -> targets_round1.csv, targets_round2.csv (existing files are kept; delete to rebuild).
- `03_lightcurves.py targets.csv` -> ztf/{id}.csv (IRSA ZTF API) and neowise/{id}.csv (IRSA TAP neowiser_p1bs_psd, ~90 s per star; `NW=12` sets parallel threads). Skips existing files.
- `06_vet.py` -> targets_vetted.csv (SIMBAD CfA mirror, DR4 variability flags/classifier, Gaia neighbours within 10″)
- `04_lc_analysis.py` -> lc_metrics.csv, lc_visits.json (NEOWISE quality cuts, visits split at 30-day gaps, 0.015 mag floor, ensemble slope removed; ZTF oid chosen nearest the propagated Gaia position within 2″; Pearson r of optical vs W1/W2)
- `11_classify.py` -> lc_classified.csv (saturated W1<8 / IR quiet / IR-variable chi2>2 / sign of correlation: radiator prediction is r<0)
- `07_plot.py <source_id>` -> figs_lc_<id>.png; `08_dipper_plot.py` -> the 2536… figure; `13_paper_figure.py` -> ../paper/paper_figure.pdf/png.
- `09_dr4_epoch_retry.py [ids]` -> dr4_epoch/ (probe of the DR4 epoch download)
- `12_watch_append.py "notes"` -> appends to ../watch_log.csv (date, stars_checked, new_flags, notes); watch_flags.json remembers previous flags.
## Known pitfalls
- Use a virtual environment (system pip may be externally managed). CDS (vizier.u-strasbg.fr) can be down: use vizier.cfa.harvard.edu and simbad.cfa.harvard.edu.
- NEOWISE stars with W1<8 saturate: classed as saturated, ignored. A 5″ ZTF cone mixes neighbours: the analysis picks the right oid.
- NEOWISE is 6-monthly: cannot see anything faster than ~1 yr. W1/W2 only see radiators hotter than ~600 K.
- Target lists were originally built inline; 10_make_targets.py reproduces them (34 irx_slowvar instead of the original 33).
