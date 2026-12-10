"""Step 3: build the starmind search on the merged Gaia/2MASS/AllWISE 100 pc sample.
Branches:
  A. warm waste heat  -> Ks-W3 / Ks-W4 excess vs the empirical photospheric locus (per BP-RP bin)
  B. grey dimming     -> under-luminous for colour (below the main sequence in M_G and in M_Ks), thin-disc kinematics
  C. cold waste heat  -> AKARI FIS 90 um / IRAS 60-100 um excess over the Rayleigh-Jeans photosphere
Outputs go to data/ and figs/."""
import numpy as np, pandas as pd, re, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord, match_coordinates_sky
import astropy.units as u

g = pd.read_csv('data/gaia.csv.gz'); aw = pd.read_csv('data/allwise.csv.gz'); tm = pd.read_csv('data/tmass.csv.gz')
df = g.merge(tm, on='source_id', how='left').merge(aw, on='source_id', how='left')
print('stars in sample:', len(df), '| with 2MASS:', df.j_m.notna().sum(), '| with AllWISE:', df.w1mpro.notna().sum())
df['dist_pc'] = 1000/df.parallax
df['parallax_over_error'] = df.parallax/df.parallax_error
df['MG'] = df.phot_g_mean_mag + 5*np.log10(df.parallax/100)
df['MKs'] = df.ks_m + 5*np.log10(df.parallax/100)
df['vtan'] = 4.74*np.hypot(df.pmra, df.pmdec)/df.parallax
# Riello et al. 2021 corrected BP/RP flux excess C*
x = df.bp_rp; C = df.phot_bp_rp_excess_factor
f = np.where(x<0.5, 1.154360+0.033772*x+0.032277*x**2,
     np.where(x<4, 1.162004+0.011464*x+0.049255*x**2-0.005879*x**3, 1.057572+0.140537*x))
df['Cstar'] = C - f
df['sigC'] = 0.0059898 + 8.817481e-12*df.phot_g_mean_mag**7.618399
df['good_phot'] = (df.Cstar.abs() < 3*df.sigC) & (df.phot_g_mean_flux_over_error > 50) & df.bp_rp.notna()
df['good_astr'] = (df.ruwe < 1.4) & (df.ipd_frac_multi_peak <= 2)
df['wd_line'] = 2.9*df.bp_rp + 6.3          # crude divider: white dwarfs fall below (fainter than) this line
bins = np.arange(-0.2, 5.01, 0.1); df['cbin'] = pd.cut(df.bp_rp, bins, labels=False)

def locus(col, sel, nclip=3):
    """sigma-clipped median and robust scatter of `col` per BP-RP bin, from rows in `sel`."""
    med, sd = {}, {}
    for b, grp in df[sel].groupby('cbin'):
        v = grp[col].dropna().values
        if len(v) < 15: continue
        for _ in range(nclip):
            m = np.median(v); s = 1.4826*np.median(np.abs(v-m)); v = v[np.abs(v-m) < 3*s] if s>0 else v
        med[b], sd[b] = np.median(v), 1.4826*np.median(np.abs(v-np.median(v)))
    # interpolate onto every row by bin centre
    bc = np.array(sorted(med)).astype(int); mv = np.array([med[b] for b in bc]); sv = np.array([sd[b] for b in bc])
    cen = bins[:-1]+0.05
    return (np.interp(df.bp_rp, cen[bc], mv, left=np.nan, right=np.nan),
            np.interp(df.bp_rp, cen[bc], sv, left=np.nan, right=np.nan), (cen[bc], mv, sv))

ms_sel = df.good_phot & df.good_astr & (df.MG < df.wd_line) & (df.parallax_over_error > 20)
df['MG_locus'], df['MG_sd'], msl = locus('MG', ms_sel)
df['dMG'] = df.MG - df.MG_locus                     # + = fainter than main sequence
df['MKs_locus'], _, _ = locus('MKs', ms_sel & (df.tm_qual.astype(str).str[2]=='A'))
df['dMKs'] = df.MKs - df.MKs_locus

# ---------- Branch A: warm IR excess ----------
q = df.aw_qual.astype(str); cc = df.cc_flags.astype(str)
base_ir = (df.w1mpro.notna() & df.ks_m.notna() & (df.tm_qual.astype(str).str[2]=='A') & (df.ks_m > 4.5)
           & (df.ext_flag == 0) & (df.aw_mates == 0) & (df.aw_sep < 1.5) & df.good_phot)
w3ok = base_ir & (q.str[2].isin(['A','B'])) & (cc.str[2]=='0') & (df.w3mpro_error < 0.2)
w4ok = base_ir & (q.str[3].isin(['A','B'])) & (cc.str[3]=='0') & (df.w4mpro_error < 0.25)
df['w3ok'], df['w4ok'] = w3ok, w4ok
df['KsW3'] = df.ks_m - df.w3mpro; df['KsW4'] = df.ks_m - df.w4mpro
df['KsW3_loc'], df['KsW3_sd'], l3 = locus('KsW3', w3ok & df.good_astr)
df['KsW4_loc'], df['KsW4_sd'], l4 = locus('KsW4', w4ok & df.good_astr)
df['ex3'] = df.KsW3 - df.KsW3_loc; df['ex4'] = df.KsW4 - df.KsW4_loc
df['chi3'] = np.where(w3ok, df.ex3/np.sqrt(df.KsW3_sd**2 + df.ks_msigcom.fillna(0.03)**2 + df.w3mpro_error**2), np.nan)
df['chi4'] = np.where(w4ok, df.ex4/np.sqrt(df.KsW4_sd**2 + df.ks_msigcom.fillna(0.03)**2 + df.w4mpro_error**2), np.nan)
df['irx'] = ((df.chi3 > 5) & (df.ex3 > 0.25)) | ((df.chi4 > 5) & (df.ex4 > 0.5))
print('Branch A: stars with clean W3:', int(w3ok.sum()), 'clean W4:', int(w4ok.sum()), 'IR-excess flagged:', int(df.irx.sum()))

# rough fractional IR luminosity: star = blackbody at Teff(BP-RP) normalised at Ks; excess = blackbody through W3,W4
cb = np.array([-0.1,0.0,0.38,0.59,0.82,0.98,1.43,1.84,2.2,2.86,3.3,3.9,4.5])
tb = np.array([11000,9700,7220,6510,5770,5270,4440,3850,3560,3210,3060,2810,2600])
df['teff_c'] = np.interp(df.bp_rp, cb, tb)
h,c,k = 6.626e-34,2.998e8,1.381e-23
def Bnu(lam_um,T):
    nu=c/(lam_um*1e-6); return 2*h*nu**3/c**2/np.expm1(np.clip(h*nu/(k*T),1e-9,700))
def fnu(mag, zp): return zp*10**(-0.4*mag)
F_ks = fnu(df.ks_m, 666.7); F3 = fnu(df.w3mpro, 31.674); F4 = fnu(df.w4mpro, 8.363)
ph3 = F_ks*Bnu(11.56,df.teff_c)/Bnu(2.16,df.teff_c); ph4 = F_ks*Bnu(22.09,df.teff_c)/Bnu(2.16,df.teff_c)
e3 = (F3-ph3).clip(lower=0); e4 = (F4-ph4).clip(lower=0)
# temperature from W3/W4 excess ratio on a grid
Tg = np.arange(40, 1500, 5.0); rg = Bnu(22.09,Tg)/Bnu(11.56,Tg)
ratio = e4/e3
df['T_ex'] = np.where((e3>0)&(e4>0), np.interp(ratio, rg[::-1], Tg[::-1]), np.nan)
# L_IR/L* = (int B(T_ex)) scaled to W3 excess / (int B(Teff)) scaled to Ks  ; int B dnu = sigma T^4/pi
sig=5.67e-8
Lex = e3/Bnu(11.56,df.T_ex)*sig*df.T_ex**4; Ls = F_ks/Bnu(2.16,df.teff_c)*sig*df.teff_c**4
df['fIR'] = Lex/Ls

# ---------- Branch B: under-luminous ----------
dim = (df.good_phot & df.good_astr & (df.parallax_over_error > 20) & (df.dMG > 1.0) & (df.MG < df.wd_line)
       & (df.bp_rp > 0.3) & (df.ipd_gof_harmonic_amplitude < 0.1))
df['dim'] = dim
df['grey_resid'] = df.dMKs - df.dMG   # ~0 if the dimming is grey from G to Ks
print('Branch B: under-luminous by >1 mag:', int(dim.sum()), '| of which v_tan<60 km/s (disc-like):', int((dim & (df.vtan<60)).sum()))

# ---------- Branch C: cold excess (AKARI FIS + IRAS PSC) ----------
def read_viz(path):
    lines=[l for l in open(path) if not l.startswith('#') and l.strip()]
    hdr=lines[0].rstrip('\n').split('\t'); rows=[l.rstrip('\n').split('\t') for l in lines[3:]]
    return pd.DataFrame(rows, columns=hdr)
ak = read_viz('data/akari_fis.tsv')
for col in ['S65','S90','S140','S160','RAJ2000','DEJ2000']: ak[col]=pd.to_numeric(ak[col].str.strip(), errors='coerce')
ir = read_viz('data/iras_psc.tsv')
for col in ['Fnu_12','Fnu_25','Fnu_60','Fnu_100','_RAJ2000','_DEJ2000']: ir[col]=pd.to_numeric(ir[col].str.strip(), errors='coerce')
# propagate Gaia positions (epoch 2016) back to ~1996 roughly using proper motion (IRAS 1983 / AKARI 2006)
def pos_at(epoch):
    dt = epoch-2016.0
    dec = df.dec + df.pmdec.fillna(0)/3.6e6*dt
    ra = df.ra + df.pmra.fillna(0)/3.6e6*dt/np.cos(np.deg2rad(df.dec))
    return SkyCoord(ra.values*u.deg, dec.values*u.deg)
cg_ak = pos_at(2006.8); cak = SkyCoord(ak.RAJ2000.values*u.deg, ak.DEJ2000.values*u.deg)
idx, sep, _ = match_coordinates_sky(cg_ak, cak)
df['ak_sep'] = sep.arcsec; df['S90'] = ak.S90.values[idx]; df['q_S90'] = pd.Series(ak.q_S90.values[idx],index=df.index).astype(str); df['S140']=ak.S140.values[idx]; df['S65']=ak.S65.values[idx]
df['akari_name'] = ak.objName.values[idx]
m = df.ak_sep > 15; df.loc[m, ['S90','S140','S65']] = np.nan; df.loc[m,'q_S90']=''; df.loc[m,'akari_name']=''
cg_ir = pos_at(1983.5); cir = SkyCoord(ir._RAJ2000.values*u.deg, ir._DEJ2000.values*u.deg)
idx, sep, _ = match_coordinates_sky(cg_ir, cir)
df['iras_sep'] = sep.arcsec; df['F60']=ir.Fnu_60.values[idx]; df['F100']=ir.Fnu_100.values[idx]
df['q60']=pd.Series(ir.q_Fnu_60.values[idx],index=df.index).astype(str).str.strip(); df['q100']=pd.Series(ir.q_Fnu_100.values[idx],index=df.index).astype(str).str.strip(); df['iras_name']=ir.IRAS.values[idx]
m = df.iras_sep > 30; df.loc[m, ['F60','F100']] = np.nan; df.loc[m,['q60','q100','iras_name']]=''
# Rayleigh-Jeans photosphere from Ks
df['ph90'] = F_ks*(2.16/90)**2; df['ph60'] = F_ks*(2.16/60)**2
df['R90'] = np.where(df.q_S90.str.strip()=='3', df.S90/df.ph90, np.nan)
df['R60'] = np.where(df.q60=='3', df.F60/df.ph60, np.nan)
df['coldx'] = (df.R90 > 10) | (df.R60 > 10)
print('Branch C: AKARI 90um high-quality matches:', int((df.q_S90.str.strip()=='3').sum()), '| IRAS 60um q=3 matches:', int((df.q60=='3').sum()),
      '| far-IR excess >10x photosphere:', int(df.coldx.sum()))
df.to_pickle('data/merged.pkl')
json.dump({'ms_locus':[list(map(float,a)) for a in msl], 'KsW3_locus':[list(map(float,a)) for a in l3], 'KsW4_locus':[list(map(float,a)) for a in l4]}, open('data/loci.json','w'))
