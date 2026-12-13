"""Step 6: population upper limits on the fraction of stars hiding more than X of their light.
For each test and each X: a star is SENSITIVE to X if a grey loss of X would push it >= 3 sigma_eff below its prediction
(for the CMD tests: and the dimmed star would stay above the white-dwarf divider used to define the sample).
k(X) = sensitive stars that are significant (z > 3) AND consistent with hiding >= X (f_meas >= X - 2 sigma_eff); every such
star counts as a possible hider, whatever its likely mundane cause (conservative). f95(X) = P95_Poisson(k)/N_sens(X).
For the benchmark tests sigma_eff adds in quadrature the extra scatter needed to make the core of the f_miss distribution unit-variance.
Outputs: tables/population_limits.csv, work/06.log"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
X = np.array([0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90])
rows = []
def limits(name, f, sig, extra_ok=None, note=''):
    f, sig = np.asarray(f, float), np.asarray(sig, float); ok = np.isfinite(f) & np.isfinite(sig)
    z = f/sig
    for x in X:
        sens = ok & (x >= 3*sig) & (np.ones_like(ok) if extra_ok is None else extra_ok(x))
        k = int(np.sum(sens & (z > 3) & (f >= x - 2*sig)))
        n = int(sens.sum())
        rows.append(dict(test=name, X=x, N_tested=int(ok.sum()), N_sensitive=n, k_possible=k, f95=p95_poisson(k)/n if n else np.nan,
                         f95_if_k0=p95_poisson(0)/n if n else np.nan, note=note))
def sys_floor(f, s):
    core = np.abs(f - np.nanmedian(f)) < 3*1.4826*np.nanmedian(np.abs(f - np.nanmedian(f)))
    rsd = 1.4826*np.nanmedian(np.abs(f[core] - np.nanmedian(f[core])))
    return np.sqrt(max(rsd**2 - np.nanmedian(s[core])**2, 0))

# --- CMD tests (sigma in magnitudes -> convert: a loss X gives dM = -2.5 log10(1-X); sensitive if dM >= 3 sigma)
df = pd.read_parquet(W('cmd.parquet'))
for name, sel, dm, sg in [('CMD-all (100 pc, no [M/H])', df.test_all, 'dMG', 'sigma'),
                          ('CMD-all clean (GCNS, plx/err>20)', df.test_clean, 'dMG', 'sigma'),
                          ('CMD-Z (GSP-Spec [M/H], FGK)', df.test_Z, 'dMG_Z', 'sigma_Z')]:
    t = df[sel]; d = t[dm].values; s = t[sg].values; room = (t.wd_line - t.MG).values
    for x in X:
        dmx = -2.5*np.log10(1 - x)
        sens = (dmx >= 3*s) & (room > dmx)
        k = int(np.sum(sens & (d/s > 3) & (d >= dmx - 2*s)))
        n = int(sens.sum())
        rows.append(dict(test=name, X=x, N_tested=len(t), N_sensitive=n, k_possible=k, f95=p95_poisson(k)/n if n else np.nan,
                         f95_if_k0=p95_poisson(0)/n if n else np.nan, note='magnitude residual from the single-star ridge'))
# --- benchmarks
B = pd.read_csv(T_('bench_debs.csv')); B = B[B.near]
fl = sys_floor(B.f_miss.values, B.sigma.values); fG = sys_floor(B.f_miss_G.values, B.sigma_G.values)
# a DEB counts as significant only if BOTH the Ks and the G comparison exceed 3 sigma (single-epoch 2MASS can fall in eclipse;
# G suffers more extinction); use the larger f/sigma-consistent pair conservatively: f = min(fKs, fG), sigma = max
f2 = np.minimum(B.f_miss.values, B.f_miss_G.values); s2 = np.maximum(np.hypot(B.sigma, fl), np.hypot(B.sigma_G, fG))
limits('DEBs (Eker+2018, d<300 pc), Ks and G', f2, s2, note=f'extra scatter added: Ks {fl:.3f}, G {fG:.3f}')
if os.path.exists(T_('bench_seismic.csv')):
    C = pd.read_csv(T_('bench_seismic.csv')); C = C[C.good]
    for grp in ['dwarf/subgiant', 'giant']:
        c = C[C.group == grp]; fl = sys_floor(c.f_miss.values, c.sigma.values)
        limits(f'Seismic Kepler {grp}s (Huber+2017)', c.f_miss, np.hypot(c.sigma, fl), note=f'extra scatter {fl:.3f}')
A = pd.read_csv(T_('bench_apokasc3.csv')); fl = sys_floor(A.f_miss.values, A.sigma.values)
limits('Seismic giants (APOKASC-3)', A.f_miss, np.hypot(A.sigma, fl), note=f'extra scatter {fl:.3f}')
D_ = pd.read_csv(T_('bench_dynamical.csv'))
limits('Gaia DR3 dynamical SB2 masses', D_.f_miss, D_.sigma, note='15 systems; mass-luminosity relations')
L = pd.DataFrame(rows); L.to_csv(T_('population_limits.csv'), index=False)
pd.set_option('display.width', 250)
for t_, g in L.groupby('test', sort=False):
    print(t_, '| N tested', g.N_tested.iloc[0], '|', g.note.iloc[0])
    print(g[['X', 'N_sensitive', 'k_possible', 'f95', 'f95_if_k0']].to_string(index=False, float_format=lambda v: f'{v:.3g}'))
