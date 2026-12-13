"""Step 8: the key figure (figs/darkforest_missing_light.png/.pdf)."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
df = pd.read_parquet(W('cmd.parquet')); t = df[df.test_clean]
v = pd.read_csv(T_('candidates_vetted.csv')); L = pd.read_csv(T_('population_limits.csv'))
fig, ax = plt.subplots(2, 2, figsize=(13, 10.5))
# A: CMD
a = ax[0, 0]
a.hexbin(t.bp_rp, t.MG, gridsize=220, bins='log', cmap='Greys', mincnt=1, extent=(0, 5, 0, 17))
r = pd.read_csv(T_('cmd_ridge.csv')); a.plot(r.bp_rp, r.ridge, 'c-', lw=1.2, label='single-star ridge')
a.plot(r.bp_rp, r.ridge - 2.5*np.log10(0.5), 'c--', lw=1, label='ridge, 50% of light hidden')
a.plot(r.bp_rp, r.ridge - 2.5*np.log10(0.1), 'c:', lw=1, label='ridge, 90% hidden')
x = np.linspace(0, 5, 10); a.plot(x, 2.9*x + 6.3, 'k-', lw=0.6, alpha=0.5, label='white-dwarf divider')
sd = v[~v.explanation.str.startswith(('no obvious', 'faint'))]; fa = v[v.explanation.str.startswith('faint')]; un = v[v.explanation.str.startswith('no obvious')]
a.scatter(fa.bp_rp, fa.MG, s=3, c='0.6', label=f'z>3, faint G>18.5 ({len(fa)})')
a.scatter(sd.bp_rp, sd.MG, s=4, c='tab:blue', label=f'z>3, subdwarf/other explanation ({len(sd)})')
a.scatter(un.bp_rp, un.MG, s=18, c='tab:red', edgecolor='k', lw=0.4, label=f'z>3, no obvious cause yet ({len(un)})')
a.set_xlim(0, 5); a.set_ylim(17, 0); a.set_xlabel('BP - RP'); a.set_ylabel('M$_G$')
a.set_title(f'(a) Gaia DR3 100 pc: {len(t):,} clean test stars'); a.legend(fontsize=7, loc='upper right')
# B: f_miss distributions
b = ax[0, 1]; bins = np.linspace(-0.6, 1.0, 65)
B = pd.read_csv(T_('bench_debs.csv')); B = B[B.near]
C = pd.read_csv(T_('bench_seismic.csv')); C = C[C.good]
A = pd.read_csv(T_('bench_apokasc3.csv'))
Z = df[df.test_Z]
for vals, lab, col in [(A.f_miss, f'APOKASC-3 seismic giants ({len(A):,})', 'tab:green'), (C[C.group == 'giant'].f_miss, f'Kepler seismic giants, Huber+17 ({(C.group=="giant").sum():,})', 'tab:olive'),
                       (C[C.group != 'giant'].f_miss, f'Kepler seismic dwarfs ({(C.group!="giant").sum()})', 'tab:purple'),
                       (B.f_miss, f'eclipsing binaries, Ks ({len(B)})', 'tab:orange'), (Z.f_miss_Z, f'CMD with Gaia [M/H], FGK ({len(Z):,})', 'tab:blue')]:
    b.hist(vals.clip(-0.6, 1.0), bins=bins, histtype='step', density=True, lw=1.4, color=col, label=lab)
b.set_yscale('log'); b.set_xlabel('f$_{miss}$ = 1 - L$_{obs}$/L$_{pred}$'); b.set_ylabel('density'); b.axvline(0, c='k', lw=0.5)
b.set_title('(b) missing light: benchmarks with interior-physics luminosities'); b.legend(fontsize=7)
# C: population limits
c = ax[1, 0]
for test, col, mk in [('CMD-Z (GSP-Spec [M/H], FGK)', 'tab:blue', 'o'), ('CMD-all clean (GCNS, plx/err>20)', 'k', 's'), ('Seismic giants (APOKASC-3)', 'tab:green', '^'),
                      ('Seismic Kepler giants (Huber+2017)', 'tab:olive', 'v'), ('Seismic Kepler dwarf/subgiants (Huber+2017)', 'tab:purple', 'D'),
                      ('DEBs (Eker+2018, d<300 pc), Ks and G', 'tab:orange', 'P')]:
    g = L[(L.test == test) & L.f95.notna() & (L.f95 < 1)]
    c.plot(g.X*100, g.f95*100, marker=mk, color=col, label=test.replace(' (GSP-Spec [M/H], FGK)', ' ([M/H], FGK)'))
c.set_yscale('log'); c.set_xlabel('X: share of the star\'s light hidden (%)'); c.set_ylabel('95% upper limit on fraction of stars (%)')
c.set_title('(c) population limits (every z>3 star counted as a possible hider)'); c.legend(fontsize=7); c.grid(alpha=0.3, which='both')
# D: sky
d = fig.add_subplot(2, 2, 4, projection='aitoff'); ax[1, 1].remove()
def lrad(l): l = np.radians(np.asarray(l)); return np.where(l > np.pi, l - 2*np.pi, l)
d.scatter(-lrad(sd.l if 'l' in sd else df.set_index('source_id').loc[sd.source_id].l), np.radians(df.set_index('source_id').loc[sd.source_id].b), s=3, c='tab:blue', label='subdwarf/other')
ui = df.set_index('source_id').loc[un.source_id]
d.scatter(-lrad(ui.l), np.radians(ui.b), s=20, c='tab:red', edgecolor='k', lw=0.4, label='no obvious cause yet')
d.grid(alpha=0.3); d.set_title('(d) sky (Galactic; l increases to the left)', fontsize=10, pad=14)
d.set_xticklabels([]); d.legend(fontsize=7, loc='lower right')
import os
PAPER = os.environ.get('PAPER') == '1'   # PAPER=1: no draft title, 300 dpi PNG for the journal
if not PAPER: fig.suptitle('Dark-forest phase 1: missing-light search (James Jewiss, draft, not peer reviewed)', fontsize=12)
fig.tight_layout()
if PAPER: fig.savefig(F_('darkforest_missing_light_paper_300dpi.png'), dpi=300)
else: fig.savefig(F_('darkforest_missing_light.png'), dpi=150); fig.savefig(F_('darkforest_missing_light.pdf'))
print('saved', F_('darkforest_missing_light.png'))
