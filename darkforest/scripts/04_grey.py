"""Step 4: grey-dimming check for the CMD candidates (z > 3 below the ridge, no IR excess).
Within 100 pc reddening is ~0, so hidden light should dim every band equally.
 (a) multi-band: residuals from the single-star ridge at the same BP-RP in BP, G, RP, J, H, Ks, W1, W2;
     grey dimming gives equal residuals; metal-poor subdwarfs, WD+M pairs and blends do not.
 (b) Gaia XP sampled spectra (VizieR I/355/xpsample, CfA mirror): candidate spectrum / median of 5 matched normal stars,
     each normalised to unit mean over 400-1000 nm; grey dimming gives a flat ratio.
Outputs: tables/grey_test.csv, work/xp/*.parquet (cache), work/04.log"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
df = pd.read_parquet(W('cmd.parquet'))
LAM = dict(BP=0.511, G=0.622, RP=0.777, J=1.235, H=1.662, Ks=2.159, W1=3.353, W2=4.603)
df['dG'] = df.dMG
cand = df[(df.cand_all | df.cand_Z) & ~df.irx_any].copy()
print('CMD candidates without IR excess:', len(cand))
bands = list(LAM); x = 1/np.array([LAM[b] for b in bands])
def fit(row):
    r = np.array([row[f'd{b}'] for b in bands], float)
    s = np.array([row.get(f'sigint_{b}', np.nan) if b != 'G' else row.sig_int for b in bands], float)
    ok = np.isfinite(r) & np.isfinite(s)
    if ok.sum() < 4: return pd.Series(dict(grey_slope=np.nan, grey_chi2=np.nan, n_bands=int(ok.sum()), dKs_minus_dG=np.nan))
    w = 1/np.maximum(s[ok], 0.03)**2
    A = np.vstack([np.ones(ok.sum()), x[ok]]).T
    cf = np.linalg.lstsq(A*np.sqrt(w)[:, None], r[ok]*np.sqrt(w), rcond=None)[0]
    cst = np.sum(w*r[ok])/np.sum(w); chi2 = np.sum(w*(r[ok]-cst)**2)/(ok.sum()-1)
    return pd.Series(dict(grey_slope=cf[1], grey_chi2=chi2, n_bands=int(ok.sum()), dKs_minus_dG=row.dKs - row.dMG))
cand = pd.concat([cand, cand.apply(fit, axis=1)], axis=1)
# reference patterns: metal-poor stars (GSP-Spec [M/H] < -0.7) and the general population near the ridge
mp = df[df.test_all & (df.mh_gspspec < -0.7)]
ref = df[df.test_all & (df.z.abs() < 1)].sample(20000, random_state=1)
for lab, g in [('metal-poor reference ([M/H]<-0.7)', mp), ('ridge stars |z|<1', ref)]:
    gg = g.apply(fit, axis=1)
    print(f'{lab}: N={len(g)} median slope={gg.grey_slope.median():+.3f} mag/um^-1, median dKs-dG={gg.dKs_minus_dG.median():+.3f}, median dG={g.dMG.median():+.3f}')
# grey verdict: Ks and G residuals agree within max(0.10 mag, 10% of the dip) and the 1/lambda slope is small (same bound)
cand['grey_mb'] = (cand.dKs_minus_dG.abs() < np.maximum(0.10, 0.10*cand.dMG)) & (cand.grey_slope.abs() < np.maximum(0.10, 0.10*cand.dMG))
print('multi-band grey-consistent candidates:', int(cand.grey_mb.sum()), 'of', int(cand.n_bands.ge(4).sum()), 'with >=4 bands')

# ---------------------------------------------------------------- XP spectra
def xp(sid):
    def q():
        import requests
        r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': 'I/355/xpsample', 'Source': str(sid),
                         '-out': 'Source lambda Flux e_Flux', '-out.max': 'unlimited'}, timeout=120)
        r.raise_for_status()
        rows = [l.split('\t') for l in r.text.splitlines() if l and not l.startswith('#')][3:]
        t = pd.DataFrame(rows, columns=['Source', 'lambda', 'Flux', 'e_Flux']).apply(num)
        if len(t) < 100: raise RuntimeError('short spectrum %d' % len(t))
        return t
    return remote(f'xp_{sid}', q, tries=4, wait=5)
top = cand[cand.has_xp_sampled.fillna(False)].sort_values('z', ascending=False).head(60)
pool = df[df.test_all & (df.z.abs() < 1) & df.has_xp_sampled.fillna(False)]
pairs = []
for _, c in top.iterrows():
    p = pool[(pool.bp_rp - c.bp_rp).abs() < 0.03]
    if np.isfinite(c.mh_gspspec) and p.mh_gspspec.notna().sum() >= 5:
        p = p[p.mh_gspspec.notna()].assign(dd=lambda t: (t.mh_gspspec - c.mh_gspspec).abs()).sort_values('dd')
    else:
        p = p.assign(dd=lambda t: (t.phot_g_mean_mag - c.phot_g_mean_mag).abs()).sort_values('dd')
    pairs.append((c.source_id, p.source_id.head(5).tolist()))
need = sorted({s for c, cs in pairs for s in [c] + cs})
print('XP spectra needed:', len(need))
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(6) as ex: spec = dict(zip(need, ex.map(xp, need)))
print('XP spectra obtained:', sum(v is not None for v in spec.values()))
def norm(t):
    t = t[(t['lambda'] >= 400) & (t['lambda'] <= 1000)]
    return t['lambda'].values, t.Flux.values/np.mean(t.Flux.values)
xr = []
for c, cs in pairs:
    if spec.get(c) is None: continue
    ctl = [norm(spec[s])[1] for s in cs if spec.get(s) is not None]
    if len(ctl) < 3: continue
    lam, fc = norm(spec[c]); med = np.median(ctl, axis=0); spread = np.std([v/med for v in ctl], axis=0)
    ratio = fc/med
    cf = np.polyfit((lam-700)/300, ratio, 1)
    ctl_slopes = [np.polyfit((lam-700)/300, v/med, 1)[0] for v in ctl]
    xr.append(dict(source_id=c, n_ctl=len(ctl), xp_slope=cf[0], xp_slope_ctl_sd=np.std(ctl_slopes), xp_rms=np.std(ratio - np.polyval(cf, (lam-700)/300)),
                   xp_rms_ctl=np.median(spread)))
xr = pd.DataFrame(xr)
if len(xr):
    xr['xp_grey'] = xr.xp_slope.abs() < 3*np.maximum(xr.xp_slope_ctl_sd, 0.01)
    cand = cand.merge(xr, on='source_id', how='left')
    print('XP-tested candidates:', len(xr), '| flat ratio (|slope| < 3 x control scatter):', int(xr.xp_grey.sum()))
cols = ['source_id', 'dist_pc', 'phot_g_mean_mag', 'bp_rp', 'SpT_col', 'dMG', 'z', 'f_miss', 'mh_gspspec', 'z_Z', 'f_miss_Z', 'vtan', 'ruwe',
        'dBP', 'dRP', 'dJ', 'dH', 'dKs', 'dW1', 'dW2', 'grey_slope', 'grey_chi2', 'dKs_minus_dG', 'grey_mb'] + \
       [c for c in ['xp_slope', 'xp_slope_ctl_sd', 'xp_rms', 'xp_rms_ctl', 'xp_grey'] if c in cand]
cand[cols].sort_values('z', ascending=False).to_csv(T_('grey_test.csv'), index=False)
