"""Step 1c: the per-star Gaia DR3 extras (query 'gaia_extra' of 01_fetch_gaia.py) in 48 HEALPix level-1 chunks,
because anonymous archive jobs stop after 60 s. Output: data/gaia_extra.parquet"""
import os, sys, time, glob
from concurrent.futures import ThreadPoolExecutor
import pyvo, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
OUT = os.path.join(os.path.dirname(__file__), '..', 'data'); CH = os.path.join(OUT, 'chunks'); os.makedirs(CH, exist_ok=True)
src = open(os.path.join(os.path.dirname(__file__), '01_fetch_gaia.py')).read()
ns = {'__file__': os.path.join(os.path.dirname(os.path.abspath(__file__)), '01_fetch_gaia.py')}; exec(src.split('for name in')[0].replace("tap = pyvo", "_t = pyvo"), ns)
base = ns['Q']['gaia_extra']
step = 4**11 * 2**35
def run(i):
    out = os.path.join(CH, f'extra_{i:02d}.parquet')
    if os.path.exists(out): return i, 'have'
    q = base + f" AND gs.source_id >= {i*step} AND gs.source_id < {(i+1)*step}"
    for attempt in range(3):
        try:
            tap = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap')
            job = tap.submit_job(q, maxrec=2000000); job.run(); t0 = time.time()
            while job.phase not in ('COMPLETED', 'ERROR', 'ABORTED') and time.time()-t0 < 600: time.sleep(5)
            if job.phase != 'COMPLETED': raise RuntimeError(job.phase)
            t = job.fetch_result().to_table().to_pandas()
            for c in t.columns:
                if t[c].dtype == object: t[c] = t[c].apply(lambda v: v.decode() if isinstance(v, bytes) else v).astype(str)
            t.to_parquet(out); return i, len(t)
        except Exception as e:
            err = str(e)[:120]; time.sleep(10)
    return i, 'FAILED ' + err
with ThreadPoolExecutor(4) as ex:
    for r in ex.map(run, range(48)): print(*r, flush=True)
fs = sorted(glob.glob(os.path.join(CH, 'extra_*.parquet')))
if len(fs) == 48:
    d = pd.concat([pd.read_parquet(f) for f in fs]); d.to_parquet(os.path.join(OUT, 'gaia_extra.parquet')); print('total', len(d))
