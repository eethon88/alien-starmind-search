"""Round 2, step 13: two-panel figure for the RNAAS note.
(a) Gaia DR3 HR diagram of the 100 pc sample with the warm-excess and under-luminous flags and the five follow-up
candidates marked; (b) ZTF r and NEOWISE W1/W2 light curves of Gaia DR3 2536139400439072384.
Run from round2/:  python 13_paper_figure.py   (needs ../data/merged.pkl, ../data/loci.json, ztf/, neowise/)
Writes ../paper/paper_figure.pdf and ../paper/paper_figure.png"""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
CANDS = [2206430119932071936, 2536139400439072384, 4936999799344230400, 4498941035267186304, 4755745925980823680]
SID = 2536139400439072384
df = pd.read_pickle('../data/merged.pkl')
L = json.load(open('../data/loci.json'))['ms_locus']
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#666'})
fig = plt.figure(figsize=(7.2, 3.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.25], wspace=0.28, hspace=0.08)
ax = fig.add_subplot(gs[:, 0])
ok = df.good_phot & df.bp_rp.between(-0.5, 5)
ax.hexbin(df.bp_rp[ok], df.MG[ok], gridsize=180, bins='log', cmap='Greys', mincnt=1, extent=(-0.5, 5, -2, 19), linewidths=0)
d = df[df.dim]; x = df[df.irx]
ax.scatter(d.bp_rp, d.MG, s=1.5, c='#E0A800', lw=0, label=f'Under-luminous (n={len(d):,})', rasterized=True)
ax.scatter(x.bp_rp, x.MG, s=1.5, c='#1D72D0', lw=0, label=f'W3/W4 excess (n={len(x):,})', rasterized=True)
ax.plot(L[0], L[1], c='#17BECF', lw=1, label='Main-sequence locus')
ax.plot(L[0], np.array(L[1]) + 2.5*np.log10(2), ls='--', lw=0.7, c='#444', label='50% of light intercepted')
c = df[df.source_id.isin(CANDS)]
ax.scatter(c.bp_rp, c.MG, s=40, facecolors='none', edgecolors='#D62728', lw=1.1, label='Follow-up candidates', zorder=5)
for k, (_, r) in enumerate(c.sort_values('MG').iterrows()):
    ax.annotate(str(r.source_id)[:4], (r.bp_rp, r.MG), xytext=(3.9, 5.6 + 1.0*k), fontsize=6.5, color='#D62728',
                arrowprops=dict(arrowstyle='-', lw=0.4, color='#D62728'))
ax.set_xlim(-0.5, 5); ax.set_ylim(19, -2); ax.set_xlabel('Gaia BP $-$ RP'); ax.set_ylabel('$M_G$ (mag)')
leg = ax.legend(loc='upper right', fontsize=5.8, frameon=False)
for h in leg.legend_handles:
    if hasattr(h, 'set_sizes'): h.set_sizes([12])
ax.set_title(f'(a) {len(df):,} Gaia DR3 stars within 100 pc', fontsize=8)
z = pd.read_csv(f'ztf/{SID}.csv'); z = z[(z.catflags == 0) & (z.filtercode == 'zr')]
n = pd.read_csv(f'neowise/{SID}.csv', dtype={'cc_flags': str}); n = n[(n.qual_frame > 0) & (n.nb <= 2)]
yr = lambda m: 2017 + (m - 57754)/365.25
a1 = fig.add_subplot(gs[0, 1]); a2 = fig.add_subplot(gs[1, 1], sharex=a1)
a1.plot(yr(z.mjd), z.mag, '.', color='#C0392B', ms=2, label='ZTF $r$'); a1.invert_yaxis(); a1.set_ylabel('$r$ (mag)')
a1.set_title(f'(b) Gaia DR3 {SID}', fontsize=8); a1.legend(loc='lower left', fontsize=6, frameon=False)
a2.plot(yr(n.mjd), n.w1mpro, '.', ms=1.5, color='#1f77b4', label='W1 3.4 $\\mu$m')
a2.plot(yr(n.mjd), n.w2mpro, '.', ms=1.5, color='#ff7f0e', label='W2 4.6 $\\mu$m')
a2.invert_yaxis(); a2.set_ylabel('NEOWISE (mag)'); a2.set_xlabel('Year'); a2.legend(loc='lower left', fontsize=6, frameon=False)
plt.setp(a1.get_xticklabels(), visible=False)
for a in (a1, a2): a.axvline(yr(58672), color='grey', lw=0.6, ls='--')
fig.savefig('../paper/paper_figure.pdf', bbox_inches='tight', dpi=300); fig.savefig('../paper/paper_figure.png', bbox_inches='tight', dpi=200)
print('saved')
