"""Round 2, step 7: NEOWISE visit light curve + binned ZTF r for one star (default 4498941035267186304)."""
import json, sys, pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sid = sys.argv[1] if len(sys.argv) > 1 else '4498941035267186304'
v = pd.DataFrame(json.load(open('lc_visits.json'))[sid]); yr = 2017.0 + (v.mjd - 57754)/365.25
fig, ax = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)
ax[0].errorbar(yr, v.w1 - v.w1.median(), v.e1, fmt='o', label='W1 3.4 µm'); ax[0].errorbar(yr, v.w2 - v.w2.median(), v.e2, fmt='s', label='W2 4.6 µm')
ax[0].invert_yaxis(); ax[0].set_ylabel('Δmag (NEOWISE)'); ax[0].legend(); ax[0].set_title(f'Gaia DR3 {sid}')
if 'opt' in v: ax[1].plot(yr, v.opt - np.nanmedian(v.opt), 'o', color='C3', label='ZTF r, ±25 d of each WISE visit')
ax[1].invert_yaxis(); ax[1].set_ylabel('Δmag (ZTF r)'); ax[1].set_xlabel('year'); ax[1].legend()
plt.tight_layout(); plt.savefig(f'figs_lc_{sid}.png', dpi=130)
