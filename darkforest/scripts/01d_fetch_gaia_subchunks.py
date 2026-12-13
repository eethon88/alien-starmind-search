"""Step 1d: finish data/gaia_extra.parquet. Chunks that hit the archive's 60 s limit in 01c are split into
16 HEALPix level-3 sub-chunks, each fetched through common.remote (retries, disk cache)."""
import sys, os, glob; sys.path.insert(0, os.path.dirname(__file__))
from common import *
src = open(os.path.join(os.path.dirname(__file__), '01_fetch_gaia.py')).read()
ns = {'__file__': os.path.join(os.path.dirname(os.path.abspath(__file__)), '01_fetch_gaia.py')}
exec(src.split('for name in')[0].replace("tap = pyvo", "_t = pyvo"), ns)
base = ns['Q']['gaia_extra']; step = 4**11 * 2**35; sub = step // 16
def job(q):
    import pyvo, time
    tap = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap')
    j = tap.submit_job(q, maxrec=2000000); j.run(); t0 = time.time()
    while j.phase not in ('COMPLETED', 'ERROR', 'ABORTED') and time.time()-t0 < 600: time.sleep(5)
    if j.phase != 'COMPLETED': raise RuntimeError(j.phase)
    return j.fetch_result().to_table().to_pandas()
for i in range(48):
    out = D('chunks', f'extra_{i:02d}.parquet')
    if os.path.exists(out): continue
    parts = []
    for s in range(16):
        lo = i*step + s*sub
        t = remote(f'gaia_extra_{i:02d}_{s:02d}', lambda lo=lo: job(base + f" AND gs.source_id >= {lo} AND gs.source_id < {lo+sub}"))
        if t is None: print('chunk', i, 'sub', s, 'missing'); parts = None; break
        parts.append(t)
    if parts is not None:
        pd.concat(parts).to_parquet(out); print('chunk', i, sum(len(p) for p in parts))
fs = sorted(glob.glob(D('chunks', 'extra_*.parquet')))
print('chunks present:', len(fs), 'of 48')
d = pd.concat([pd.read_parquet(f) for f in fs])
for c in d.columns:
    if d[c].dtype == object: d[c] = d[c].astype(str)
d.to_parquet(D('gaia_extra.parquet')); print('gaia_extra rows', len(d), '(complete)' if len(fs) == 48 else '(INCOMPLETE)')
