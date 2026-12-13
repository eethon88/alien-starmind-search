"""Step 6: list every star that is a 'candidate' anywhere on the (T, gamma) grid (testable, allowed, with a reliable
far-IR detection), and vet it against SIMBAD: object type, known debris-disc / young-star status, and galaxies or
other far-IR emitters within the far-IR beam. Output: tables/candidates_vetted.csv"""
import sys, os, time; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import requests
np.seterr(all='ignore')
s = pd.read_parquet(W('perstar.parquet'))
cand = np.zeros(len(s), bool); tmin = np.full(len(s), np.nan); gmin = np.full(len(s), np.nan); gmx = np.full(len(s), np.nan)
for T in TGRID:
    gm, gd = s[f'gmax_{int(T)}'].values, s[f'gdet_{int(T)}'].values
    ok = candidate_mask(s, T)
    first = ok & ~cand
    tmin[first] = T; gmin[first] = gd[first]; gmx[first] = np.minimum(gm[first], 0.9)
    cand |= ok
c = s[cand].copy(); c['evolved_flag'] = (c.bp_rp > 0.8) & (c.MG < 3.0);   # red giant / subgiant by CMD position
c['T_first'] = tmin[cand]; c['gamma_lo_at_T_first'] = gmin[cand]; c['gamma_hi_at_T_first'] = gmx[cand]
for T in [20, 50, 100, 150]:
    c[f'allowed_range_{T}K'] = [f'{a:.2g}-{min(b,0.9):.2g}' if (b >= a and b > a*1.0001) else '' for a, b in zip(c[f'gdet_{T}'], c[f'gmax_{T}'])]
print('candidate stars:', len(c), c.cls.value_counts().to_dict())
TAP = 'https://simbad.cfa.harvard.edu/simbad/sim-tap/sync'   # CfA mirror; CDS returned 'Page unavailable' on 2026-12-13
def tap(q):
    for i in range(4):
        try:
            r = requests.post(TAP, data={'request': 'doQuery', 'lang': 'adql', 'format': 'csv', 'query': q}, timeout=120)
            if r.ok: return pd.read_csv(pd.io.common.StringIO(r.text))
        except Exception as e: print('retry', e)
        time.sleep(5)
    return pd.DataFrame()
ids = "','".join('Gaia DR3 ' + c.source_id.astype(str))
sb = tap(f"SELECT i.id AS gaia, b.main_id, b.otype, b.sp_type, b.nbref FROM ident AS i JOIN basic AS b ON i.oidref=b.oid WHERE i.id IN ('{ids}')")
sb['source_id'] = sb.gaia.str.replace('Gaia DR3 ', '').astype('int64')
c = c.merge(sb.drop(columns='gaia'), on='source_id', how='left')
# all object types of the star (otypes table), and SIMBAD objects within 45" of the star (galaxies, YSOs, IR sources)
ot = tap(f"SELECT i.id AS gaia, o.otype FROM ident AS i JOIN otypes AS o ON i.oidref=o.oidref WHERE i.id IN ('{ids}')")
if len(ot):
    ot['source_id'] = ot.gaia.str.replace('Gaia DR3 ', '').astype('int64')
    c = c.merge(ot.groupby('source_id').otype.apply(lambda x: '|'.join(sorted(set(x)))).rename('otypes'), on='source_id', how='left')
cache_f = W('simbad_neigh_cache.parquet')
cache = pd.read_parquet(cache_f) if os.path.exists(cache_f) else pd.DataFrame(columns=['source_id','main_id','otype','sep'])
done = set(cache.source_id.astype('int64'))
new = []
for _, r in c.iterrows():
    if int(r.source_id) in done: continue
    q = (f"SELECT main_id, otype, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {r.ra}, {r.dec}))*3600 AS sep FROM basic "
         f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r.ra}, {r.dec}, {45/3600})) = 1")
    n = tap(q); n['source_id'] = int(r.source_id)
    if len(n) == 0: n = pd.DataFrame([dict(source_id=int(r.source_id), main_id=None, otype=None, sep=np.nan)])
    new.append(n); time.sleep(0.2)
if new:
    cache = pd.concat([cache] + new, ignore_index=True); cache['source_id'] = cache.source_id.astype('int64')
    cache[['source_id','main_id','otype','sep']].astype({'main_id': str, 'otype': str}).to_parquet(cache_f)
neigh = []
for _, r in c.iterrows():
    n = cache[(cache.source_id == int(r.source_id)) & cache.sep.notna()]
    gal = n[n.otype.astype(str).str.contains(r'^(?:G|AGN|QSO|Sy|LIN|EmG|SBG|BiC|GiC|ClG|IG|PaG|rG|LSB|bCG|H2G|LyA|Bla|BLL|SyG|Sy1|Sy2|GiG|GiP|HzG|ALS|DLA|mul)', regex=True)] if len(n) else n
    yso = n[n.otype.astype(str).str.contains(r'Y\*O|YSO|TT\*|Or\*|HH|cor|MoC|DNe|smm|mm|FIR|IR|Cld|ISM', regex=True)] if len(n) else n
    neigh.append(dict(source_id=r.source_id, n_simbad_45as=len(n),
                      galaxies_45as='; '.join(f'{a} ({b}, {d:.0f}")' for a, b, d in gal[['main_id','otype','sep']].values) if len(gal) else '',
                      ism_yso_ir_45as='; '.join(f'{a} ({b}, {d:.0f}")' for a, b, d in yso[['main_id','otype','sep']].values) if len(yso) else ''))
c = c.merge(pd.DataFrame(neigh), on='source_id', how='left')
# expected number of chance alignments among candidates, from the shifted-position runs
nsh = []
for f in sorted(os.listdir(W())):
    if f.startswith('perstar_shift'):
        x = pd.read_parquet(W(f)); ok = np.zeros(len(x), bool)
        for T in TGRID:
            ok |= candidate_mask(x, T)
        nsh.append(ok.sum())
print('candidates in shifted-position runs:', nsh, 'mean', np.mean(nsh))
def verdict(r):
    o = str(r.get('otypes', '')) + '|' + str(r.otype)
    if any(t in o for t in ['TT*', 'Y*O', 'YSO', 'Or*', 'Y*?', 'TT?', 'Ae*']): return 'young star (SIMBAD)'
    if isinstance(r.galaxies_45as, str) and r.galaxies_45as: return 'galaxy within 45" (SIMBAD)'
    if isinstance(r.ism_yso_ir_45as, str) and r.ism_yso_ir_45as: return 'ISM/IR/YSO source within 45" (SIMBAD)'
    return 'no obvious natural explanation in SIMBAD - check debris-disc literature / chance alignment'
c['vetting'] = c.apply(verdict, axis=1)
cols = ['source_id','main_id','otype'] + (['otypes'] if 'otypes' in c else []) + ['sp_type','nbref','cls','SpT_col','bp_rp','MG','evolved_flag','dist_pc','phot_g_mean_mag','L_obs','b',
        'ak_name','ak_sep','ak_S90','ak_S140','psc_name','psc_sep','psc_Fnu_60','psc_Fnu_100','fsc_name','fsc_sep','fsc_Fnu_60',
        'T_first','gamma_lo_at_T_first','gamma_hi_at_T_first','allowed_range_20K','allowed_range_50K','allowed_range_100K','allowed_range_150K',
        'n_simbad_45as','galaxies_45as','ism_yso_ir_45as','vetting']
c[cols].sort_values('dist_pc').to_csv(T_('candidates_vetted.csv'), index=False, float_format='%.4g')
print(c.vetting.value_counts().to_string())
pd.set_option('display.width', 250)
print(c[['main_id','otype','cls','dist_pc','ak_S90','psc_Fnu_60','fsc_Fnu_60','b','allowed_range_50K','vetting']].sort_values('dist_pc').to_string())
