"""Step 5: figures for the write-up."""
import pandas as pd, numpy as np, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
df = pd.read_pickle('data/merged.pkl'); sl = pd.read_csv('data/ranked_candidates.csv')
top = sl[sl.branch=='A warm excess'].head(10)
BLUE, YEL, CYAN, GREY = '#1D9BF0', '#F5B400', '#17BECF', '#9AA0A6'
plt.rcParams.update({'font.size':11, 'axes.edgecolor':'#888', 'axes.labelcolor':'#333', 'xtick.color':'#555', 'ytick.color':'#555'})
# HR diagram
fig, ax = plt.subplots(figsize=(8,8), dpi=150)
ok = df.good_phot & df.bp_rp.between(-0.5,5) 
ax.hexbin(df.bp_rp[ok], df.MG[ok], gridsize=260, bins='log', cmap='Greys', mincnt=1, extent=(-0.5,5,-2,19))
d = df[df.dim]
ax.scatter(d.bp_rp, d.MG, s=6, c=YEL, label=f'Under-luminous for colour (n={len(d)})', zorder=3)
x = df[df.irx]; ax.scatter(x.bp_rp, x.MG, s=6, c=BLUE, label=f'Warm W3/W4 excess (n={len(x)})', zorder=3)
ax.scatter(top.bp_rp, top.MG, s=90, facecolors='none', edgecolors='#D62728', lw=1.5, label='Top 10 warm-excess shortlist', zorder=4)
L = json.load(open('data/loci.json'))['ms_locus']; ax.plot(L[0], L[1], c=CYAN, lw=1.5, label='Main-sequence locus (this work)')
cc = np.linspace(0,4.5,10)
for f in [0.5,0.9]: ax.plot(L[0], np.array(L[1])-2.5*np.log10(1-f), ls='--', lw=1, c='#555')
ax.text(4.0, np.interp(4.0,L[0],L[1])+0.9, 'f = 0.5', fontsize=9, color='#555'); ax.text(3.4, np.interp(3.4,L[0],L[1])+2.7, 'f = 0.9', fontsize=9, color='#555')
ax.set_xlim(-0.5,5); ax.set_ylim(19,-2); ax.set_xlabel('Gaia BP − RP'); ax.set_ylabel('Absolute G magnitude')
ax.legend(loc='upper right', fontsize=9, frameon=False); ax.set_title(f'{len(df):,} Gaia DR3 stars within 100 pc', fontsize=12)
fig.tight_layout(); fig.savefig('figs/hr_diagram.png'); plt.close()
# IR excess plot
fig, ax = plt.subplots(figsize=(9,6), dpi=150)
w = df[df.w3ok]
ax.scatter(w.bp_rp, w.KsW3, s=1, c=GREY, alpha=0.3, rasterized=True, label=f'Clean W3 photometry (n={len(w):,})')
L3 = json.load(open('data/loci.json'))['KsW3_locus']; ax.plot(L3[0], L3[1], c=CYAN, lw=1.5, label='Photospheric locus')
x = df[df.irx & df.w3ok]; ax.scatter(x.bp_rp, x.KsW3, s=10, c=BLUE, label='Flagged excess')
ax.scatter(top.bp_rp, top.ks_m - top.w3mpro, s=90, facecolors='none', edgecolors='#D62728', lw=1.5, label='Top 10 warm-excess shortlist')
ax.set_ylim(-0.5, 5); ax.set_xlim(-0.3,5); ax.set_xlabel('Gaia BP − RP'); ax.set_ylabel('Ks − W3 (12 µm) colour, mag')
ax.legend(fontsize=9, frameon=False, loc='upper left'); fig.tight_layout(); fig.savefig('figs/ir_excess.png'); plt.close()
print('saved')
