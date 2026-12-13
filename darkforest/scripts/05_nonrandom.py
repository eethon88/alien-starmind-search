"""Step 5: non-randomness tests ('a lack of randomness, too much homogeneous heat/cool radiation, patterns not obscured').
 (i)   does f_miss pile up at one value more than errors allow?  (spike scan with look-elsewhere simulations)
 (ii)  are anomalous stars clustered on the sky or in 3D?  (nearest-neighbour and pair counts vs matched controls)
 (iii) are anomalous stars, or any stars, too photometrically quiet for their magnitude and colour?  (Gaia DR3 noise proxy)
 (iv)  are any near-IR colours too perfectly blackbody?  (2MASS J-H, H-Ks vs the stellar ridge and the blackbody curve)
Outputs: tables/nonrandom_summary.csv, tables/too_quiet.csv, tables/blackbody_like.csv, work/05.log"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
from scipy.stats import ks_2samp
from scipy.spatial import cKDTree
rng = np.random.default_rng(7)
df = pd.read_parquet(W('cmd.parquet'))
test = df[df.test_all].copy()
CLEAN = '--all' not in sys.argv     # default: candidates and controls from the clean sample (in GCNS, parallax_over_error > 20)
if CLEAN: test = test[test.clean]
cand = test[test.cand_all & ~test.irx_any].copy()
print('sample:', 'clean (GCNS, plx/err>20)' if CLEAN else 'all test stars', '| test stars', len(test), '| candidates without IR excess', len(cand))
summ = []
def add(test_, stat, value, p, note=''):
    summ.append(dict(test=test_, statistic=stat, value=value, p_value=p, note=note)); print(f'{test_}: {stat} = {value} (p = {p}) {note}')

# ---------------------------------------------------------------- (i) spike scan in f_miss
def spike_score(f, w, grid):
    """max over f0 of Poisson z of the count within +-w of f0 against a smooth (KDE, bw 0.08) expectation."""
    from scipy.stats import gaussian_kde
    kde = gaussian_kde(f, bw_method=0.08/np.std(f)); dens = kde(grid)
    n = np.array([np.sum(np.abs(f - g) < w) for g in grid]); exp = dens*2*w*len(f)
    zz = (n - exp)/np.sqrt(np.maximum(exp, 1)); i = np.argmax(zz)
    return zz[i], grid[i], n[i], exp[i]
for lab, sub in [('candidates z>3 (CMD-all, no IR excess)', cand), ('CMD-Z candidates', test[test.cand_Z & ~test.irx_any])]:
    f = sub.f_miss_Z.values if 'CMD-Z' in lab else sub.f_miss.values; f = f[np.isfinite(f)]
    if len(f) < 10: continue
    w = 0.02; grid = np.arange(max(0.02, f.min()), min(0.98, f.max()), 0.005)
    obs = spike_score(f, w, grid)
    from scipy.stats import gaussian_kde
    kde = gaussian_kde(f, bw_method=0.08/np.std(f))
    sims = [spike_score(np.clip(kde.resample(len(f), seed=rng.integers(1e9))[0], 0.001, 0.999), w, grid)[0] for _ in range(500)]
    p = (np.sum(np.array(sims) >= obs[0]) + 1)/501
    add('(i) f_miss spike, ' + lab, 'max local excess z (window +-0.02)', round(obs[0], 2), round(p, 3),
        f'at f={obs[1]:.3f}: {obs[2]} stars vs {obs[3]:.1f} expected; N={len(f)}')
    # dispersion: are the f values more alike than their errors allow?
    sf = (sub.f_hi - sub.f_lo).abs().values/2 if 'CMD-Z' not in lab else np.abs(0.921*(1-sub.f_miss_Z)*sub.sigma_Z).values
    sf = sf[:len(f)]
    add('(i) f_miss dispersion, ' + lab, 'observed sd / median error', round(np.std(f)/np.median(sf), 2), '',
        '>1 means more spread than errors: no sign of a common value')

fk = cand[(cand.f_miss - 0.727).abs() < 0.02]
add('(i) stars in the f~0.73 spike', 'fraction with v_tan > 100 km/s (halo-like)', round(float((fk.vtan > 100).mean()), 3), '',
    f'all candidates: {(cand.vtan > 100).mean():.3f}; ridge stars |z|<2: {(test[test.z.abs() < 2].vtan > 100).mean():.3f}; spike median BP-RP {fk.bp_rp.median():.2f}')
# ---------------------------------------------------------------- (ii) spatial clustering vs matched controls
def xyz(t):
    lr, br = np.radians(t.l.values), np.radians(t.b.values)
    return np.c_[t.dist_pc*np.cos(br)*np.cos(lr), t.dist_pc*np.cos(br)*np.sin(lr), t.dist_pc*np.sin(br)]
pool = test[(test.z.abs() < 2)].copy()
tree = cKDTree(np.c_[pool.bp_rp/0.05, pool.phot_g_mean_mag/0.25, pool.dist_pc/5])
_, idx = tree.query(np.c_[cand.bp_rp/0.05, cand.phot_g_mean_mag/0.25, cand.dist_pc/5], k=60)
ctl_sets = idx  # (Ncand, 60)
def stats(t):
    X = xyz(t); d3 = cKDTree(X).query(X, k=2)[0][:, 1]
    u = np.c_[np.cos(np.radians(t.b))*np.cos(np.radians(t.l)), np.cos(np.radians(t.b))*np.sin(np.radians(t.l)), np.sin(np.radians(t.b))]
    npair = len(t)*(len(t)-1)/2
    pairs10 = len(cKDTree(u).query_pairs(2*np.sin(np.radians(10)/2)))/npair
    pairs5pc = len(cKDTree(X).query_pairs(5.0))/npair*1e4
    return np.median(d3), pairs10, pairs5pc, np.median(np.abs(np.sin(np.radians(t.b))))
def draw_controls():
    """one matched control per candidate, at random from its 60 nearest (colour, G, distance) neighbours, no repeats"""
    used = set(); out = []; ok = []
    for i in rng.permutation(len(cand)):
        for j in rng.permutation(60):
            c = ctl_sets[i, j]
            if c not in used: used.add(c); out.append(c); ok.append(i); break
    return pool.iloc[out], cand.iloc[ok]
# wide binaries: candidate pairs closer than 0.2 pc in 3D with proper motions within 20% are counted as one system
Xc = xyz(cand); prs = np.array(sorted(cKDTree(Xc).query_pairs(0.2)))
if len(prs):
    pm = np.hypot(cand.pmra.values, cand.pmdec.values)
    co = np.abs(pm[prs[:, 0]] - pm[prs[:, 1]]) < 0.2*np.maximum(pm[prs[:, 0]], pm[prs[:, 1]])
    prs = prs[co]
add('(ii) co-moving candidate pairs (<0.2 pc, similar proper motion)', 'pairs', len(prs), '', 'likely wide binaries sharing metallicity; one member of each dropped below')
drop = set(prs[:, 1].tolist()) if len(prs) else set()
cand = cand.iloc[[i for i in range(len(cand)) if i not in drop]]
_, idx = tree.query(np.c_[cand.bp_rp/0.05, cand.phot_g_mean_mag/0.25, cand.dist_pc/5], k=60); ctl_sets = idx
res_c, res_k = [], []
for _ in range(300):
    k_, c_ = draw_controls(); res_c.append(stats(c_)); res_k.append(stats(k_))
res_c, res_k = np.array(res_c), np.array(res_k)
names = ['median 3D nearest-neighbour distance (pc)', 'pairs within 10 deg (fraction of all pairs)', 'pairs within 5 pc (per 10^4 pairs)', 'median |sin b|']
for j, nm in enumerate(names):
    d = res_c[:, j] - res_k[:, j]
    p = min(1, 2*min((np.sum(d <= 0) + 1)/(len(d)+1), (np.sum(d >= 0) + 1)/(len(d)+1)))
    add('(ii) spatial, candidates vs matched controls', nm, round(float(np.median(res_c[:, j])), 4), round(p, 3),
        f'controls: median {np.median(res_k[:, j]):.4f} (5-95% {np.percentile(res_k[:, j], 5):.4f}-{np.percentile(res_k[:, j], 95):.4f}); N={len(cand)} after dropping wide-binary companions')

# ---------------------------------------------------------------- (iii) photometric quietness
t = df[df.analysis & df.phot_g_n_obs.notna() & (df.phot_g_mean_flux_error > 0)].copy()
t['logV'] = np.log10(np.sqrt(t.phot_g_n_obs)*t.phot_g_mean_flux_error/t.phot_g_mean_flux)    # Gaia per-epoch scatter proxy
t['gbin'] = (t.phot_g_mean_mag/0.25).round(); t['cb'] = (t.bp_rp/0.25).round()
grp = t.groupby(['gbin', 'cb']).logV
t['logV_med'] = grp.transform('median'); t['n_bin'] = grp.transform('size')
t['dlogV'] = t.logV - t.logV_med
lowhalf = t[t.dlogV < 0].dlogV; s_low = np.sqrt(np.mean(lowhalf**2))
t = t[t.n_bin >= 30]
quiet = t[t.dlogV < -4*s_low]
add('(iii) quietness, whole 100 pc analysis sample', 'stars quieter than 4 sigma below their (G, colour) bin median',
    len(quiet), '', f'of {len(t)}; quiet-side sigma {s_low:.3f} dex; Gaussian expectation {len(t)*3.2e-5:.1f}')
quiet[['source_id', 'phot_g_mean_mag', 'bp_rp', 'cls', 'dist_pc', 'phot_g_n_obs', 'logV', 'logV_med', 'dlogV', 'ruwe']].to_csv(T_('too_quiet.csv'), index=False)
cq = t[t.source_id.isin(cand.source_id)]; ctl_ids = pool.iloc[ctl_sets.ravel()].source_id.unique()
qq = t[t.source_id.isin(ctl_ids)]
ks = ks_2samp(cq.dlogV, qq.dlogV)
add('(iii) quietness, candidates vs matched controls', 'median dlogV (dex), candidates minus controls', round(cq.dlogV.median() - qq.dlogV.median(), 3),
    round(ks.pvalue, 3), f'KS test; {len(cq)} candidates, {len(qq)} controls; <0 = quieter')
var_c = (cand.phot_variable_flag == 'VARIABLE').mean(); var_k = (pool.iloc[ctl_sets.ravel()].phot_variable_flag == 'VARIABLE').mean()
add('(iii) Gaia VARIABLE flag rate', 'candidates vs controls', f'{var_c:.3f} vs {var_k:.3f}', '', '')

# ---------------------------------------------------------------- (iv) too-perfect blackbody near-IR colours
h_, k_, c_ = 6.62607015e-34, 1.380649e-23, 2.99792458e8
def bnu(lam_um, T):
    nu = c_/(lam_um*1e-6); return 1/np.expm1(h_*nu/(k_*T))*nu**3
ZP = dict(J=(1.235, 1594.), H=(1.662, 1024.), Ks=(2.159, 666.7))       # Cohen et al. 2003 isophotal values
Tg = np.linspace(2000, 30000, 3000)
bb_JH = -2.5*np.log10(bnu(1.235, Tg)/bnu(1.662, Tg)) + 2.5*np.log10(1594/1024)
bb_HK = -2.5*np.log10(bnu(1.662, Tg)/bnu(2.159, Tg)) + 2.5*np.log10(1024/666.7)
n = df[df.analysis & df.tm_qual.astype(str).eq('AAA') & (df.j_msigcom < 0.03) & (df.h_msigcom < 0.03) & (df.ks_msigcom < 0.03)].copy()
n['JH'] = n.j_m - n.h_m; n['HK'] = n.h_m - n.ks_m
n['cb'] = (n.bp_rp/0.1).round()
for col in ['JH', 'HK']:
    n[col + '_ridge'] = n.groupby('cb')[col].transform('median')
    n[col + '_sd'] = n.groupby('cb')[col].transform(lambda v: 1.4826*np.median(np.abs(v - np.median(v))))
n['err'] = np.sqrt(n.j_msigcom**2 + n.h_msigcom**2 + n.ks_msigcom**2)
# distance (mag) to the blackbody curve (nearest point) and to the stellar ridge at the same BP-RP
bbtree = cKDTree(np.c_[bb_JH, bb_HK])
n['d_bb'] = bbtree.query(np.c_[n.JH, n.HK])[0]
n['d_ridge'] = np.hypot((n.JH - n.JH_ridge)/n.JH_sd, (n.HK - n.HK_ridge)/n.HK_sd)
# where are the ridge and the blackbody curve clearly apart? (> 0.15 mag)
n['sep'] = bbtree.query(np.c_[n.JH_ridge, n.HK_ridge])[0]
usable = n[n.sep > 0.15]
bbl = usable[(usable.d_bb < 2*usable.err) & (usable.d_ridge > 4)]
add('(iv) blackbody-like near-IR colours', 'stars on the blackbody curve and >4 sigma off the stellar ridge', len(bbl), '',
    f'of {len(usable)} stars where ridge and blackbody differ by >0.15 mag (BP-RP {usable.bp_rp.min():.2f}-{usable.bp_rp.max():.2f}); '
    f'monochromatic blackbody colours (Cohen+2003 zero points) are approximate')
bbl[['source_id', 'phot_g_mean_mag', 'bp_rp', 'cls', 'dist_pc', 'JH', 'HK', 'JH_ridge', 'HK_ridge', 'd_bb', 'd_ridge', 'ruwe', 'irx_any']].to_csv(T_('blackbody_like.csv'), index=False)
cin = usable.source_id.isin(cand.source_id)
add('(iv) blackbody-like, candidates', 'candidates usable / blackbody-like', f'{int(cin.sum())} / {int(bbl.source_id.isin(cand.source_id).sum())}', '', '')
ub = usable.assign(bbl=usable.source_id.isin(bbl.source_id))
for lab, sel in [('v_tan > 150 km/s (halo-like)', ub.vtan > 150), ('v_tan < 50 km/s (thin disc)', ub.vtan < 50),
                 ('GSP-Spec [M/H] < -0.7', ub.mh_gspspec < -0.7), ('candidates', ub.source_id.isin(cand.source_id)),
                 ('candidates with v_tan < 50 km/s', ub.source_id.isin(cand.source_id) & (ub.vtan < 50))]:
    add('(iv) blackbody-like rate by group', lab, f'{int(ub[sel].bbl.sum())}/{int(sel.sum())}', '', f'overall {len(bbl)}/{len(ub)}')
pd.DataFrame(summ).to_csv(T_('nonrandom_summary.csv' if CLEAN else 'nonrandom_summary_allstars.csv'), index=False)
