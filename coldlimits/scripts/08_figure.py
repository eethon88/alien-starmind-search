"""Step 8: the paper figure (exclusion maps in the style of Suazo et al. 2022, Fig. 9) -> figs/coldlimits_exclusion.pdf/.png
(a-c) one-sided 95% upper limit f95 on the fraction of stars hosting a swarm with covering fraction >= gamma at radiator
temperature T, for all stars, FGK and M dwarfs (AKARI FIS + IRAS PSC/FSC). White dashed line: half of the group testable (above it, most stars are tested).
Grey: no star testable.
(d) per-star depth: median (and 10-90% range) of the largest allowed gamma for the Herschel/PACS-pointed DEBRIS/DUNES
samples, against the median AKARI/IRAS testability threshold gamma_det for the same groups."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
P = pd.read_csv(T_('population_limits_by_class.csv'))
H = pd.read_csv(T_('herschel_perstar_limits.csv'))
S = pd.read_parquet(W('perstar.parquet'))
plt.rcParams.update({'font.size': 9, 'font.family': 'serif'})
fig, ax = plt.subplots(2, 2, figsize=(7.2, 6.4), constrained_layout=True)
norm = LogNorm(1e-5, 1)
for a, (g, lab) in zip(ax.flat[:3], [('all', 'All stars'), ('FGK', 'FGK'), ('M', 'M dwarfs')]):
    d = P[P.group == g]; N = int(d.N.iloc[0])
    Ts = np.sort(d['T'].unique()); Gs = np.sort(d.gamma.unique())
    F = d.pivot(index='gamma', columns='T', values='f95').loc[Gs, Ts].values.clip(1e-5, 1)
    U = (d.pivot(index='gamma', columns='T', values='n_untested').loc[Gs, Ts].values / N)
    m = a.pcolormesh(Ts, Gs, F, norm=norm, cmap='viridis_r', shading='nearest')
    a.set_facecolor('0.85')
    cs = a.contour(Ts, Gs, F, levels=[1e-4, 1e-3, 1e-2], colors='k', linewidths=0.7)
    a.clabel(cs, fmt={1e-4: r'$10^{-4}$', 1e-3: r'$10^{-3}$', 1e-2: r'$10^{-2}$'}, fontsize=7, inline_spacing=2)
    cu = a.contour(Ts, Gs, 1 - U, levels=[0.5], colors='w', linewidths=1.3, linestyles='--')
    a.axvline(100, color='w', lw=0.8, ls=':'); a.text(96, 1.2e-4, 'Hephaistos range (>=100 K) to the right', fontsize=6, color='w', ha='right', va='bottom')
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(10, 150); a.set_ylim(1e-4, 0.9)
    a.set_xticks([10, 20, 50, 100, 150]); a.set_xticklabels(['10', '20', '50', '100', '150'])
    a.set_xlabel('Radiator temperature $T$ (K)'); a.set_ylabel(r'Covering fraction $\gamma$')
    a.set_title(f'({"abc"[list(ax.flat).index(a)]}) {lab}, N = {N:,}', fontsize=9)
cb = fig.colorbar(m, ax=ax[0, :], shrink=0.9, pad=0.01); cb.set_label(r'95% upper limit on hosting fraction, $f_{95}$')
a = ax[1, 1]
for smp, col, lab in [('DEBRIS+DUNES FGK (Moro-Martin+2015)', 'C1', 'Herschel FGK (DEBRIS+DUNES, 202)'),
                      ('DEBRIS M dwarfs (Lestrade+2025)', 'C3', 'Herschel M (DEBRIS, 85)')]:
    h = H[(H['sample'] == smp)]
    q = np.array([h[f'gmax_{int(T)}'].quantile([0.1, 0.5, 0.9]).values for T in TGRID])
    a.plot(TGRID, q[:, 1], color=col, lw=1.6, label=lab); a.fill_between(TGRID, q[:, 0], q[:, 2], color=col, alpha=0.2, lw=0)
for grp, col, lab in [(['F', 'G', 'K'], 'C1', 'AKARI+IRAS FGK'), (['M'], 'C3', 'AKARI+IRAS M')]:
    sel = S.cls.isin(grp)
    med = [np.nanmedian(np.minimum(S.loc[sel, f'gdet_{int(T)}'], 1)) for T in TGRID]
    a.plot(TGRID, med, color=col, ls='--', lw=1.2, label=lab + r' (median $\gamma_{\rm det}$)')
a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(10, 150); a.set_ylim(3e-7, 1.5)
a.set_xticks([10, 20, 50, 100, 150]); a.set_xticklabels(['10', '20', '50', '100', '150'])
a.set_xlabel('Radiator temperature $T$ (K)'); a.set_ylabel(r'Per-star limit on $\gamma$')
a.set_title('(d) Per-star depth', fontsize=9); a.legend(fontsize=6.5, loc='lower left', frameon=False)
fig.savefig(F_('coldlimits_exclusion.pdf')); fig.savefig(F_('coldlimits_exclusion.png'), dpi=200)
print('saved', F_('coldlimits_exclusion.pdf'))
