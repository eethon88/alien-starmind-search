"""Round 2, step 4: per-star NEOWISE visit light curves vs ZTF optical.
- NEOWISE: quality cuts (qual_frame>0, qi_fact>0, saa_sep>0, moon_masked '00', cc_flags first two '0', nb<=2),
  grouped into visits (gaps > 30 d), visit median and error of the median.
- ZTF: catflags==0, zr (fallback zg), binned within +-25 d of each NEOWISE visit.
- Metrics: IR variability chi2/dof of visit medians (with 0.015 mag systematic floor), IR linear trend (mag/yr),
  optical trend, and Pearson r between optical flux and W1/W2 flux across matched visits.
  Radiator prediction: r < 0 (IR up when optical down). Dust/extinction or accretion: r > 0."""
import pandas as pd, numpy as np, os, glob, json, sys
SYS = 0.015
def visits(fn):
    d = pd.read_csv(fn, dtype={'cc_flags': str, 'moon_masked': str})
    d = d[(d.qual_frame > 0) & (d.qi_fact > 0) & (d.saa_sep > 0) & (d.moon_masked.astype(str).str.zfill(2) == '00')
          & (d.cc_flags.astype(str).str[:2] == '00') & (d.nb <= 2) & d.w1mpro.notna()]
    if len(d) < 10: return None
    d = d.sort_values('mjd'); vid = (d.mjd.diff() > 30).cumsum(); out = []
    for _, g in d.groupby(vid):
        if len(g) < 4: continue
        def med(c):
            v = g[c].dropna(); return (np.median(v), 1.2533*np.std(v)/np.sqrt(len(v)) if len(v) > 1 else np.nan) if len(v) else (np.nan, np.nan)
        (w1, e1), (w2, e2) = med('w1mpro'), med('w2mpro')
        out.append(dict(mjd=g.mjd.median(), w1=w1, e1=np.hypot(e1, SYS), w2=w2, e2=np.hypot(e2, SYS), n=len(g)))
    return pd.DataFrame(out) if len(out) >= 5 else None
def ztf_lc(fn, ra0, dec0):
    """ZTF light curve of the object id closest to the propagated Gaia position (a 5" cone can catch neighbours)."""
    if not os.path.exists(fn): return None
    z = pd.read_csv(fn)
    if len(z) == 0: return None
    z = z[z.catflags == 0]
    for band in ['zr', 'zg']:
        b = z[z.filtercode == band]
        if len(b) > 30:
            g = b.groupby('oid').agg(ra=('ra','median'), dec=('dec','median'), n=('mjd','size'))
            g = g[g.n >= 20]
            if not len(g): continue
            g['sep'] = np.hypot((g.ra-ra0)*np.cos(np.radians(dec0)), g.dec-dec0)*3600
            best = g.sep.idxmin()
            if g.loc[best, 'sep'] > 2.0: continue
            b = b[b.oid == best]
            return b[['mjd', 'mag', 'magerr']].assign(band=band, sep=g.loc[best, 'sep'])
    return None
def trend(x, y, e):
    m = np.isfinite(y) & np.isfinite(e)
    if m.sum() < 4: return np.nan, np.nan
    w = 1/e[m]**2; A = np.vstack([np.ones(m.sum()), x[m]]).T
    cov = np.linalg.inv(A.T @ (A*w[:, None])); p = cov @ (A.T @ (w*y[m])); return p[1], np.sqrt(cov[1, 1])
pos = pd.concat([pd.read_csv(f) for f in ['targets_round1.csv','targets_round2.csv']]).drop_duplicates('source_id').set_index('source_id')
rows = []; lcs = {}
for fn in sorted(glob.glob('neowise/*.csv')):
    sid = int(os.path.basename(fn)[:-4]); v = visits(fn)
    if v is None: continue
    yr = (v.mjd - 58000)/365.25
    r = dict(source_id=sid, n_vis=len(v), w1_mean=v.w1.mean())
    for b in ['w1', 'w2']:
        y, e = v[b].values, v['e'+b[1]].values; m = np.isfinite(y)
        r[b+'_chi2'] = np.sum(((y[m]-np.average(y[m], weights=1/e[m]**2))/e[m])**2)/(m.sum()-1)
        r[b+'_amp'] = np.nanmax(y)-np.nanmin(y)
        r[b+'_slope'], r[b+'_slope_err'] = trend(yr.values, y, e)
    p = pos.loc[sid]; dt = 4.5
    z = ztf_lc(f'ztf/{sid}.csv', p.ra + p.pmra/3.6e6*dt/np.cos(np.radians(p.dec)), p.dec + p.pmdec/3.6e6*dt); r['ztf_band'] = None
    if z is not None:
        r['ztf_band'] = z.band.iloc[0]; zy = (z.mjd-58000)/365.25
        r['opt_slope'], r['opt_slope_err'] = trend(zy.values, z.mag.values, np.hypot(z.magerr.values, 0.01))
        r['opt_std'] = z.mag.std()
        ob = [z[(z.mjd-t).abs() < 25].mag.median() if ((z.mjd-t).abs() < 25).sum() >= 3 else np.nan for t in v.mjd]
        v['opt'] = ob; m = v.opt.notna()
        r['n_match'] = int(m.sum())
        if m.sum() >= 4:
            for b in ['w1', 'w2']:
                ok = m & v[b].notna()
                # correlate fluxes: flux ~ 10^(-0.4 mag); Pearson on -mag is equivalent sign-wise
                r['r_opt_'+b] = np.corrcoef(-v.opt[ok], -v[b][ok])[0, 1] if ok.sum() >= 4 else np.nan
    rows.append(r); lcs[str(sid)] = v.round(4).to_dict('list')
res = pd.DataFrame(rows)
# NEOWISE has a small ensemble drift; subtract the median slope of quiet stars (chi2<1.5) and quote the residual
for b in ['w1','w2']:
    q = res[res[b+'_chi2'] < 1.5][b+'_slope'].median(); res[b+'_slope_corr'] = res[b+'_slope'] - q; print(b, 'ensemble slope', round(q,4), 'mag/yr')
res.to_csv('lc_metrics.csv', index=False)
json.dump(lcs, open('lc_visits.json', 'w'))
pd.set_option('display.width', 250); print(res.round(3).to_string())
