"""Append a line to ../watch_log.csv: date, stars checked, new flags, notes.
Flags = stars classed IR-variable (lc_classified.csv) or fading DR3->DR4 (secular_dimmers.csv). 'New' = not in watch_flags.json from the previous run.
Usage: 12_watch_append.py "free-text notes" """
import pandas as pd, json, os, sys, datetime, csv
c = pd.read_csv('lc_classified.csv'); s = pd.read_csv('secular_dimmers.csv')
flags = set(map(str, c[c.irvar].source_id)) | set(map(str, s.source_id))
old = set(json.load(open('watch_flags.json'))) if os.path.exists('watch_flags.json') else set()
new = sorted(flags - old); json.dump(sorted(flags), open('watch_flags.json', 'w'))
dr4 = os.path.exists('dr4_epoch/epoch_ok.flag')
log = '../watch_log.csv'; first = not os.path.exists(log)
with open(log, 'a', newline='') as f:
    w = csv.writer(f)
    if first: w.writerow(['date', 'stars_checked', 'new_flags', 'notes'])
    w.writerow([datetime.date.today().isoformat(), len(pd.read_csv('dr4_phot.csv.gz', usecols=['g4'])), ' '.join(new) if new else 'none', sys.argv[1] if len(sys.argv) > 1 else ''])
print(len(flags), 'flags;', len(new), 'new')
