"""Step 3: subluminosity at fixed colour (and, where Gaia GSP-Spec gives it, metallicity) on the Gaia DR3 100 pc
colour-magnitude diagram. A star hiding a fraction f of its light (grey) keeps its colour and drops by
dM = -2.5 log10(1 - f) below the single-star main sequence.
Two versions:
  CMD-Z : FGK dwarfs with a good GSP-Spec [M/H]: M_G = a(colour) + b(colour) [M/H] fitted per 0.1 mag colour bin
  CMD-all: every analysis star (no metallicity): faint-side residual from the clipped main-sequence ridge
Per-star sigma: intrinsic faint-side scatter of the ridge (measured per colour bin) and the parallax error.
Inputs: ../coldlimits/work/sample.parquet (the 100 pc sample and quality flags of the cold-limits paper),
        ../data/merged.pkl (round 1: 2MASS, AllWISE, warm/cold IR-excess flags), data/gaia_extra.parquet
Outputs: work/cmd.parquet (all stars), tables/cmd_candidates.csv, work/03.log"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
s = pd.read_parquet(SM('coldlimits', 'work', 'sample.parquet'))
m = pd.read_pickle(SM('data', 'merged.pkl'))[['source_id', 'parallax_error', 'parallax_over_error', 'phot_bp_mean_mag', 'phot_rp_mean_mag',
     'j_m', 'j_msigcom', 'h_m', 'h_msigcom', 'ks_msigcom', 'w1mpro', 'w1mpro_error', 'w2mpro', 'w2mpro_error', 'w3mpro', 'w4mpro',
     'cc_flags', 'ipd_frac_multi_peak', 'ipd_gof_harmonic_amplitude', 'non_single_star', 'phot_variable_flag', 'phot_bp_rp_excess_factor',
     'vtan', 'irx', 'coldx', 'chi3', 'chi4']]
df = s.merge(m, on='source_id', how='left')
ge = pd.read_parquet(D('gaia_extra.parquet')).drop(columns=['parallax_error', 'non_single_star', 'phot_variable_flag'])
df = df.merge(ge, on='source_id', how='left')
print('100 pc stars:', len(df), '| with gaia_extra:', int(df.phot_g_n_obs.notna().sum()))
# IR excess from the earlier projects: warm W3/W4 (round 1), far-IR (round 1), cold-limits far-IR candidates
cl = pd.read_csv(SM('coldlimits', 'tables', 'candidates_vetted.csv'), usecols=['source_id'])
df['irx_any'] = df.irx.fillna(False).astype(bool) | df.coldx.fillna(False).astype(bool) | df.source_id.isin(cl.source_id)
df['wd_line'] = 2.9*df.bp_rp + 6.3
# Gaia Catalogue of Nearby Stars (Gaia Collaboration, Smart et al. 2021; VizieR J/A+A/649/A6, CfA mirror): stars kept by its
# random-forest cut against spurious parallaxes (GCNS_prob > 0.38). Stars missing from it are flagged as possible bad parallaxes.
gc = remote('gcns_table1c', lambda: None)
if gc is not None:
    df['in_gcns'] = df.source_id.isin(gc.source_id)
else:
    print('GCNS unavailable: no spurious-parallax flag'); df['in_gcns'] = True
df['clean'] = df.in_gcns & (df.parallax_over_error > 20)
print('in GCNS:', int(df.in_gcns.sum()), '| GCNS and parallax_over_error > 20:', int(df.clean.sum()))

# ------------------------------------------------------------------ the single-star ridge, faint-side scatter
bins = np.arange(-0.2, 5.01, 0.1); df['cbin'] = pd.cut(df.bp_rp, bins, labels=False); cen = bins[:-1] + 0.05
train = (df.analysis & (df.ruwe < 1.2) & (df.non_single_star == 0) & (df.parallax_over_error > 20) & (df.MG < df.wd_line)
         & (df.ipd_frac_multi_peak == 0))
def ridge(y, sel, extra=None):
    """Clipped ridge per colour bin; sigma from the faint half (binaries and evolved stars sit on the bright side)."""
    med, sf = {}, {}
    for b, g in df[sel].groupby('cbin'):
        v = y[g.index].dropna().values
        if len(v) < 30: continue
        mu = np.median(v)
        for _ in range(6):
            s_ = 1.4826*np.median(np.abs(v - mu)); keep = np.abs(v - mu) < 2.5*s_
            mu = np.median(v[keep])
        faint = v[(v > mu) & (v < mu + 2.5*s_)] - mu
        med[b] = mu; sf[b] = np.sqrt(np.mean(faint**2))/0.7957 if len(faint) > 10 else np.nan   # truncated half-normal at 2.5 sigma
    bc = np.array(sorted(med)).astype(int); mv = np.array([med[b] for b in bc]); sv = np.array([sf[b] for b in bc])
    return (np.interp(df.bp_rp, cen[bc], mv, left=np.nan, right=np.nan), np.interp(df.bp_rp, cen[bc], sv, left=np.nan, right=np.nan),
            pd.DataFrame(dict(bp_rp=cen[bc], ridge=mv, sigma_faint=sv)))
df['MG_ridge'], df['sig_int'], rtab = ridge(df.MG, train)
df['dMG'] = df.MG - df.MG_ridge
df['sig_plx'] = 2.1715/df.parallax_over_error
df['sigma'] = np.sqrt(df.sig_int**2 + df.sig_plx**2 + 0.005**2)
df['z'] = df.dMG/df.sigma
df['f_miss'] = 1 - 10**(-0.4*df.dMG)
df['f_lo'] = 1 - 10**(-0.4*(df.dMG - df.sigma)); df['f_hi'] = 1 - 10**(-0.4*(df.dMG + df.sigma))
rtab.to_csv(T_('cmd_ridge.csv'), index=False)
print('ridge faint-side intrinsic scatter (mag) at BP-RP 0.6,1.0,1.5,2.0,2.5,3.0:',
      np.round(np.interp([0.6, 1.0, 1.5, 2.0, 2.5, 3.0], rtab.bp_rp, rtab.sigma_faint), 3))
# test sample: analysis stars on/below the main sequence region (not WD, not >1.5 mag above ridge = evolved/young/binary)
df['test_all'] = df.analysis & df.MG_ridge.notna() & (df.MG < df.wd_line) & (df.dMG > -1.5)

# ------------------------------------------------------------------ CMD-Z: with GSP-Spec metallicity
fl = df.flags_gspspec.fillna('')
df['good_mh'] = df.mh_gspspec.notna() & fl.str[:13].str.fullmatch(r'0{13}')
zsel = df.test_all & df.good_mh & df.bp_rp.between(0.5, 2.0)
print('GSP-Spec [M/H] (first 13 flags = 0) among test stars:', int((df.test_all & df.good_mh).sum()), '| in 0.5<BP-RP<2.0:', int(zsel.sum()))
df['dMG_Z'] = np.nan; df['sig_int_Z'] = np.nan; coef = []
for b, g in df[zsel].groupby('cbin'):
    tr = g[train[g.index] & (g.dMG.abs() < 1.0)]
    if len(tr) < 40: continue
    x, y = tr.mh_gspspec.values, tr.MG.values; keep = np.ones(len(x), bool)
    for _ in range(6):
        A = np.vstack([np.ones(keep.sum()), x[keep]]).T; cf = np.linalg.lstsq(A, y[keep], rcond=None)[0]
        r = y - (cf[0] + cf[1]*x); s_ = 1.4826*np.median(np.abs(r[keep])); keep = np.abs(r) < 2.5*s_
    faint = r[(r > 0) & (r < 2.5*s_)]
    sint = np.sqrt(np.mean(faint**2))/0.7957
    pred = cf[0] + cf[1]*g.mh_gspspec.values
    df.loc[g.index, 'dMG_Z'] = g.MG.values - pred; df.loc[g.index, 'sig_int_Z'] = sint
    coef.append(dict(bp_rp=cen[int(b)], a=cf[0], b_mh=cf[1], sigma_faint=sint, n=len(tr)))
coef = pd.DataFrame(coef); coef.to_csv(T_('cmd_metallicity_coefficients.csv'), index=False)
print('CMD-Z: dM_G/d[M/H] median over bins = %.2f mag/dex; faint-side scatter median %.3f mag (vs %.3f without [M/H])'
      % (coef.b_mh.median(), coef.sigma_faint.median(), np.nanmedian(df.loc[zsel, 'sig_int'])))
df['sigma_Z'] = np.sqrt(df.sig_int_Z**2 + df.sig_plx**2 + 0.005**2)
df['z_Z'] = df.dMG_Z/df.sigma_Z
df['f_miss_Z'] = 1 - 10**(-0.4*df.dMG_Z)
df['test_Z'] = df.dMG_Z.notna()

# ------------------------------------------------------------------ multi-band residuals (for the grey test)
for band, mag in [('BP', 'phot_bp_mean_mag'), ('RP', 'phot_rp_mean_mag'), ('J', 'j_m'), ('H', 'h_m'), ('Ks', 'ks_m'), ('W1', 'w1mpro'), ('W2', 'w2mpro')]:
    M = df[mag] + 5*np.log10(df.parallax/100)
    df[f'M_{band}'] = M
    df[f'ridge_{band}'], df[f'sigint_{band}'], _ = ridge(M, train & M.notna())
    df[f'd{band}'] = M - df[f'ridge_{band}']

# ------------------------------------------------------------------ candidates
df['cand_all'] = df.test_all & (df.z > 3)
df['cand_Z'] = df.test_Z & (df.z_Z > 3)
df['test_clean'] = df.test_all & df.clean
df['cand_clean'] = df.cand_all & df.clean
for lab, c, tcol in [('CMD-all', df.cand_all, 'test_all'), ('CMD-all, clean (GCNS, plx/err>20)', df.cand_clean, 'test_clean'), ('CMD-Z', df.cand_Z, 'test_Z')]:
    n = int(df[tcol].sum())
    print(f'{lab}: tested {n}; z>3 below ridge: {int(c.sum())} (Gaussian expectation {0.00135*n:.0f}); of these without IR excess: {int((c & ~df.irx_any).sum())}')
df.to_parquet(W('cmd.parquet'))
cols = ['source_id', 'ra', 'dec', 'l', 'b', 'dist_pc', 'phot_g_mean_mag', 'bp_rp', 'MG', 'cls', 'SpT_col', 'dMG', 'sigma', 'z', 'f_miss', 'f_lo', 'f_hi',
        'mh_gspspec', 'dMG_Z', 'z_Z', 'f_miss_Z', 'mh_gspphot', 'vtan', 'ruwe', 'parallax_over_error', 'ipd_frac_multi_peak', 'non_single_star',
        'dBP', 'dRP', 'dJ', 'dH', 'dKs', 'dW1', 'dW2', 'irx_any', 'in_gcns', 'clean', 'phot_variable_flag', 'classprob_dsc_combmod_whitedwarf']
df[df.cand_all | df.cand_Z][cols].sort_values('z', ascending=False).to_csv(T_('cmd_candidates.csv'), index=False)
