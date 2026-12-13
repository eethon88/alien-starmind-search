"""Step 5: population limits on (T, gamma), Hephaistos style, for all stars and by spectral class.
For each temperature T and covering fraction gamma0 a star is
  excluded   if gamma_max(T) < gamma0 (the swarm would have been seen and was not),
  untested   if gamma0 < gamma_det(T): even with no source present, a swarm this weak would be below the survey
             detection limits, so the star cannot be tested at this (T, gamma0);
  excluded   if gamma0 >= gamma_det(T) and gamma_max(T) < gamma0 (it would have been seen and was not);
  candidate  if gamma0 >= gamma_det(T), gamma_max(T) >= gamma0 and the star has a reliable far-IR detection that allows it.
Two statistics are reported:
  f_comp = (candidates + untested)/N : the fraction of stars that could host such a swarm (Suazo+2022 style;
           a hard upper bound that counts every detection, including debris discs and chance alignments, as a
           possible swarm);
  f95    = P95(k)/(N_test * cov) : one-sided 95% Poisson upper limit on the hosting fraction among the stars
           that were testable (N_test = excluded + candidates; k = candidates), divided by an all-sky survey
           coverage factor cov = 1 - 0.017 (AKARI unobserved) - 0.04 (IRAS unobserved).
Chance alignments are measured by re-running step 4 with positions shifted by 3 arcmin (4 directions).
Output: tables/population_limits.csv, tables/population_limits_by_class.csv"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
from scipy.stats import chi2
COV = 1 - 0.017 - 0.04
def p95(k): return 0.5*chi2.ppf(0.95, 2*(np.asarray(k) + 1))
s = pd.read_parquet(W('perstar.parquet'))
sh = [pd.read_parquet(W(f)) for f in sorted(os.listdir(W())) if f.startswith('perstar_shift')]
groups = {'all': np.ones(len(s), bool), 'FGK': s.cls.isin(['F','G','K']).values, 'M': (s.cls == 'M').values,
          'OBA': (s.cls == 'OBA').values, 'F': (s.cls=='F').values, 'G': (s.cls=='G').values, 'K': (s.cls=='K').values}
rows = []
for gname, sel in groups.items():
    N = int(sel.sum())
    for T in TGRID:
        det = s.any_det.values[sel]; gm = s[f'gmax_{int(T)}'].values[sel]; gd = s[f'gdet_{int(T)}'].values[sel]
        gms = [x[f'gmax_{int(T)}'].values[sel] for x in sh]; gds = [x[f'gdet_{int(T)}'].values[sel] for x in sh]; dets = [x.any_det.values[sel] for x in sh]
        for g0 in GGRID:
            test = g0 >= gd; cand = test & (gm >= g0) & det; excl = test & ~cand; unt = ~test
            k = int(cand.sum()); ntest = int(test.sum())
            kch = np.mean([((a >= g0) & (g0 >= d) & dd).sum() for a, d, dd in zip(gms, gds, dets)])
            rows.append(dict(group=gname, N=N, T=T, gamma=g0, n_excluded=int(excl.sum()), n_candidate=k, n_untested=int(unt.sum()),
                             n_testable=ntest, f_comp=(k + unt.sum())/N, f95=(p95(k)/(ntest*COV) if ntest > 0 else np.nan),
                             k_chance=kch))
out = pd.DataFrame(rows)
os.makedirs(T_(), exist_ok=True)
out[out.group == 'all'].to_csv(T_('population_limits.csv'), index=False, float_format='%.5g')
out.to_csv(T_('population_limits_by_class.csv'), index=False, float_format='%.5g')
def show(g, T, g0):
    r = out[(out.group == g) & (out['T'] == T)]; r = r.iloc[np.argmin(np.abs(np.log(r.gamma/g0)))]
    return r
for g in ['all', 'FGK', 'M', 'OBA']:
    print(f'--- {g} (N = {int(out[out.group==g].N.iloc[0])})')
    for T in [10, 20, 50, 100, 150]:
        for g0 in [0.9, 0.1, 0.01, 0.001]:
            r = show(g, T, g0)
            print(f'  T={T:3d} gamma>={r.gamma:.3g}: excluded {r.n_excluded:6d}  testable {r.n_testable:6d}  candidates {r.n_candidate:4d}'
                  f' (chance {r.k_chance:6.1f})  untested {r.n_untested:6d}  f_comp {r.f_comp:.3g}  f95 {r.f95:.3g}')
