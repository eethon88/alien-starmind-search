#!/bin/bash
# Monthly refresh of the round-2 light-curve hunt. Run from anywhere. Cached files are reused; delete ztf/ to refresh optical data.
set -e
cd "$(dirname "$0")"
PY=${PY:-python3}   # set PY=/path/to/venv/bin/python if needed
# 1. DR4 epoch photometry probe (writes dr4_epoch/epoch_ok.flag if it works)
rm -f dr4_epoch/epoch_ok.flag; mkdir -p dr4_epoch
if timeout 300 $PY 09_dr4_epoch_retry.py | tee dr4_epoch/last_probe.txt | grep -q '^OK'; then touch dr4_epoch/epoch_ok.flag; fi
# 2. refresh ZTF (new data accrues; NEOWISE ended in 2024 so its cache is final) for the existing target list
mkdir -p ztf_old && mv ztf/*.csv ztf_old/ 2>/dev/null || true
$PY -c "
import pandas as pd
pd.concat([pd.read_csv('targets_round1.csv'),pd.read_csv('targets_round2.csv')]).drop_duplicates('source_id').to_csv('targets_all.csv',index=False)"
NW=12 $PY -u 03_lightcurves.py targets_all.csv > log_monthly_lc.txt 2>&1   # skips NEOWISE files already present
# 3. analysis + classification + figures
$PY 04_lc_analysis.py > log_analysis.txt 2>&1
$PY 11_classify.py > log_classify.txt
# 4. log
$PY 12_watch_append.py "monthly run; DR4 epoch: $(head -c 60 dr4_epoch/last_probe.txt | tr '\n,' '  ')"
