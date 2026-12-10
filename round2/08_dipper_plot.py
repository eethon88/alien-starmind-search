"""Round 2, step 8: full-resolution ZTF r + NEOWISE single exposures for Gaia DR3 2536139400439072384."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sid = 2536139400439072384
z = pd.read_csv(f'ztf/{sid}.csv'); z = z[(z.catflags == 0) & (z.filtercode == 'zr')]
n = pd.read_csv(f'neowise/{sid}.csv', dtype={'cc_flags': str}); n = n[(n.qual_frame > 0) & (n.nb <= 2)]
yr = lambda m: 2017 + (m - 57754)/365.25
fig, ax = plt.subplots(2, 1, figsize=(9, 5.8), sharex=True)
ax[0].plot(yr(z.mjd), z.mag, '.', color='C3', ms=4, label='ZTF r (all fields, catflags=0)'); ax[0].invert_yaxis(); ax[0].set_ylabel('r mag'); ax[0].legend(loc='lower left')
ax[0].set_title(f'Gaia DR3 {sid}: M dwarf, 91 pc, W3/W4 excess')
ax[1].plot(yr(n.mjd), n.w1mpro, '.', ms=3, label='W1 3.4 µm'); ax[1].plot(yr(n.mjd), n.w2mpro, '.', ms=3, label='W2 4.6 µm')
ax[1].invert_yaxis(); ax[1].set_ylabel('NEOWISE mag'); ax[1].set_xlabel('year'); ax[1].legend(loc='lower left')
for a in ax: a.axvline(yr(58672), color='grey', lw=0.8, ls='--')
plt.tight_layout(); plt.savefig(f'figs_dipper_{sid}.png', dpi=130)
