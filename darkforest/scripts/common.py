"""Shared helpers for the dark-forest (missing-light) search. Paths are relative to the darkforest folder."""
import os, io, time, numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
D = lambda *p: os.path.join(ROOT, 'data', *p)
W = lambda *p: os.path.join(ROOT, 'work', *p)
T_ = lambda *p: os.path.join(ROOT, 'tables', *p)
F_ = lambda *p: os.path.join(ROOT, 'figs', *p)
SM = lambda *p: os.path.join(ROOT, '..', *p)           # the starmind folder (round 1, coldlimits)
TSUN, MBOL_SUN = 5772.0, 4.74                           # IAU 2015 B3 nominal values

def num(s): return pd.to_numeric(s, errors='coerce')

def read_viz(path):
    """Read a VizieR asu-tsv file (single table) into a DataFrame of stripped strings."""
    lines = [l.rstrip('\n') for l in open(path) if not l.startswith('#') and l.strip()]
    hdr = lines[0].split('\t'); rows = [l.split('\t') for l in lines[3:] if not l.startswith('---')]
    d = pd.DataFrame([r + ['']*(len(hdr)-len(r)) for r in rows], columns=hdr)
    for col in d.columns: d[col] = d[col].str.strip()
    return d

# ---- Mamajek "modern mean dwarf" table (Pecaut & Mamajek 2013, updated online; copy in ../coldlimits/data) ----
def mamajek():
    rows = []
    for l in open(SM('coldlimits', 'data', 'mamajek.txt')):
        p = l.split()
        if len(p) > 20 and p[0][0] in 'OBAFGKMLTY' and p[0][-1] == 'V' and not l.startswith('#'): rows.append(p)
        if l.startswith('#SpT') and rows: break
    hdr = None
    for l in open(SM('coldlimits', 'data', 'mamajek.txt')):
        if l.startswith('#SpT'): hdr = l[1:].split(); break
    mm = pd.DataFrame([r[:len(hdr)] for r in rows], columns=hdr[:len(rows[0])])
    for c in mm.columns[1:]: mm[c] = num(mm[c])
    return mm

_MM = None
def bc_tables():
    """Teff-sorted arrays for BC_G (= Mbol - M_G) and BC_Ks (= BCv + V-Ks) from the Mamajek table."""
    global _MM
    if _MM is None:
        mm = mamajek()
        g = mm.dropna(subset=['Teff', 'Mbol', 'M_G']).sort_values('Teff').drop_duplicates('Teff')
        k = mm.dropna(subset=['Teff', 'BCv', 'V-Ks']).sort_values('Teff').drop_duplicates('Teff')
        _MM = dict(TG=g.Teff.values, BCG=(g.Mbol - g.M_G).values, TK=k.Teff.values, BCK=(k.BCv + k['V-Ks']).values)
    return _MM

def BC_G(T):
    t = bc_tables(); T = np.asarray(T, float)
    return np.where((T >= t['TG'][0]) & (T <= t['TG'][-1]), np.interp(T, t['TG'], t['BCG']), np.nan)

def BC_K(T):
    t = bc_tables(); T = np.asarray(T, float)
    return np.where((T >= t['TK'][0]) & (T <= t['TK'][-1]), np.interp(T, t['TK'], t['BCK']), np.nan)

# ---- mass-luminosity relations (verified against the papers, see README) ----
def mann19_MKs_to_mass(MKs):
    """Mann et al. 2019 (ApJ 871, 63) Table 6, n=5, zp=7.5; valid 4 < M_Ks < 11; fractional scatter 2.0%."""
    a = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
    x = np.asarray(MKs, float) - 7.5
    return 10**sum(ai*x**i for i, ai in enumerate(a))

def mann19_mass_to_MKs(M):
    """Numerical inverse of mann19_MKs_to_mass on 4 < M_Ks < 11 (monotonic there). NaN outside."""
    grid = np.linspace(4.0, 11.0, 7001); mg = mann19_MKs_to_mass(grid)
    M = np.asarray(M, float)
    out = np.interp(M, mg[::-1], grid[::-1])
    return np.where((M >= mg.min()) & (M <= mg.max()), out, np.nan)

EKER18 = [(0.179, 0.45, 2.028, -0.976, 0.076), (0.45, 0.72, 4.572, -0.102, 0.109), (0.72, 1.05, 5.743, -0.007, 0.129),
          (1.05, 2.40, 4.329, 0.010, 0.140), (2.40, 7.0, 3.967, 0.093, 0.165), (7.0, 31.0, 2.865, 1.105, 0.152)]
def eker18_logL(M):
    """Eker et al. 2018 (MNRAS 479, 5491) Table 4 classical MLRs: returns (log L, rms scatter in log L)."""
    M = np.asarray(M, float); lg = np.full(M.shape, np.nan); sd = np.full(M.shape, np.nan)
    for lo, hi, a, b, s in EKER18:
        m = (M > lo) & (M <= hi); lg[m] = a*np.log10(M[m]) + b; sd[m] = s
    return lg, sd

# ---- Gaia archive helpers ----
def gaia_sync(query, upload=None, retries=3):
    import pyvo
    tap = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap')
    for i in range(retries):
        try:
            if upload is not None:
                from astropy.table import Table
                r = tap.run_sync(query, uploads={'up': Table.from_pandas(upload)}, maxrec=200000)
            else:
                r = tap.run_sync(query, maxrec=200000)
            t = r.to_table().to_pandas()
            for c in t.columns:
                if t[c].dtype == object: t[c] = t[c].apply(lambda v: v.decode() if isinstance(v, bytes) else v)
            return t
        except Exception as e:
            print('gaia retry', i, str(e)[:200]); time.sleep(10)
    raise RuntimeError('Gaia query failed')

def p95_poisson(k):
    """One-sided 95% upper limit on a Poisson mean given k observed events (Gehrels 1986 exact form)."""
    from scipy.stats import chi2
    return 0.5*chi2.ppf(0.95, 2*(np.asarray(k)+1))

# ---- one retrying, disk-cached helper for every remote query (archives were flaky on 13 Dec 2026) ----
def remote(key, fn, tries=6, wait=10):
    """Run fn() (returns a DataFrame) with exponential backoff; cache the result as work/cache/<key>.parquet so a
    finished query is never fetched again. Returns None (and says so) if the source stays down."""
    import time
    os.makedirs(W('cache'), exist_ok=True); path = W('cache', key + '.parquet')
    if os.path.exists(path): return pd.read_parquet(path)
    for i in range(tries):
        try:
            t = fn()
            for c in t.columns:
                if t[c].dtype == object: t[c] = t[c].astype(str)
            t.to_parquet(path); return t
        except Exception as e:
            print(f'  [{key}] attempt {i+1} failed: {str(e)[:100]}', flush=True); time.sleep(wait*2**i if i < 4 else 120)
    print(f'  [{key}] GAVE UP: source unavailable', flush=True); return None

def viz_multi(cat, cols, ra, dec, radius_arcsec, filters=None, batch=40, tag=None, server='vizier.cfa.harvard.edu', workers=6):
    """Sources from a VizieR catalogue around each position, in small cached batches; adds k = position index.
    Batches that stay down are skipped and reported (their positions get no match)."""
    from astroquery.vizier import Vizier
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    tag = tag or cat.replace('/', '_'); out = []; missing = 0
    def q(i0):
        v = Vizier(columns=cols + ['_q'], row_limit=-1, timeout=300, column_filters=filters or {}); v.VIZIER_SERVER = server
        r = v.query_region(SkyCoord(ra[i0:i0+batch], dec[i0:i0+batch], unit='deg'), radius=radius_arcsec*u.arcsec, catalog=cat)
        t = r[0].to_pandas() if len(r) else pd.DataFrame(columns=cols + ['_q'])
        t['k'] = i0 + t['_q'].astype(int).values - 1; return t
    from concurrent.futures import ThreadPoolExecutor
    starts = list(range(0, len(ra), batch))
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(lambda i0: remote(f'{tag}_{len(ra)}_{radius_arcsec}_{i0}', lambda: q(i0)), starts))
    for i0, t in zip(starts, res):
        if t is None: missing += min(batch, len(ra)-i0)
        elif len(t): out.append(t)
    if missing: print(f'  {cat}: {missing} positions not queried (source down)')
    return pd.concat(out) if out else pd.DataFrame(columns=cols + ['k'])
