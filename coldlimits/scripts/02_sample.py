"""Step 2: the Gaia DR3 100 pc sample from round 1 (372,226 stars), with luminosity, Teff, spectral class
and a far-infrared photosphere model. Output: work/sample.parquet"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
g = pd.read_csv(os.path.join(ROOT, '..', 'data', 'gaia.csv.gz'))
tm = pd.read_csv(os.path.join(ROOT, '..', 'data', 'tmass.csv.gz'))
df = g.merge(tm, on='source_id', how='left')
print('stars:', len(df))
df['dist_pc'] = 1000/df.parallax
# round-1 quality flags: corrected BP/RP flux excess C* (Riello+2021) within 3 sigma, G S/N > 50; RUWE < 1.4
x = df.bp_rp; C = df.phot_bp_rp_excess_factor
f = np.where(x<0.5, 1.154360+0.033772*x+0.032277*x**2,
     np.where(x<4, 1.162004+0.011464*x+0.049255*x**2-0.005879*x**3, 1.057572+0.140537*x))
sigC = 0.0059898 + 8.817481e-12*df.phot_g_mean_mag**7.618399
df['good_phot'] = ((C - f).abs() < 3*sigC) & (df.phot_g_mean_flux_over_error > 50) & df.bp_rp.notna()
df['good_astr'] = (df.ruwe < 1.4) & (df.ipd_frac_multi_peak <= 2)
df['MG'] = df.phot_g_mean_mag + 5*np.log10(df.parallax/100)
# Mamajek "modern mean dwarf" sequence (version in data/mamajek.txt): Bp-Rp -> Teff, BC_G = Mbol - M_G, SpT
rows = []
for l in open(D('mamajek.txt')):
    p = l.split()
    if len(p) > 20 and p[0][0] in 'OBAFGKMLTY' and p[0][-1] == 'V' and not l.startswith('#'):
        rows.append(p)
    if l.startswith('#SpT') and rows: break          # stop after the first (main) table
mm = pd.DataFrame(rows).iloc[:, [0, 1, 5, 11, 13]]; mm.columns = ['SpT', 'Teff', 'Mbol', 'BpRp', 'M_G']
for col in ['Teff', 'Mbol', 'BpRp', 'M_G']: mm[col] = num(mm[col])
mm = mm.dropna().sort_values('BpRp').drop_duplicates('BpRp')
mm['BCG'] = mm.Mbol - mm.M_G
print('Mamajek rows with Bp-Rp, M_G, Mbol:', len(mm), 'Bp-Rp range', mm.BpRp.min(), mm.BpRp.max())
x = df.bp_rp
inr = x.between(mm.BpRp.min(), mm.BpRp.max())
df['Teff'] = np.where(inr, np.interp(x, mm.BpRp, mm.Teff), np.nan)
df['BCG'] = np.where(inr, np.interp(x, mm.BpRp, mm.BCG), np.nan)
idx = np.searchsorted(mm.BpRp.values, x.fillna(-9).values).clip(0, len(mm)-1)
df['SpT_col'] = np.where(inr, mm.SpT.values[idx], '')
df['L_obs'] = 10**(-0.4*(df.MG + df.BCG - 4.74))               # Lsun, as observed (already dimmed by any swarm)
df['wd'] = df.MG > 2.9*df.bp_rp + 6.3                           # same white-dwarf divider as round 1
letter = df.SpT_col.str[0]
df['cls'] = np.select([df.wd, letter.isin(['O','B','A']), letter == 'F', letter == 'G', letter == 'K', letter == 'M',
                       letter.isin(['L','T','Y'])], ['WD', 'OBA', 'F', 'G', 'K', 'M', 'LTY'], 'none')
# photosphere: Rayleigh-Jeans from 2MASS Ks (round-1 method) when Ks is good, else a Teff blackbody scaled to L_obs
ksok = df.ks_m.notna() & df.tm_qual.astype(str).str[2].isin(['A', 'B', 'C'])
df['Fks_Jy'] = np.where(ksok, 666.7*10**(-0.4*df.ks_m), np.nan)  # Cohen+2003 Ks zero point
df['Fbol_obs'] = df.L_obs*Lsun/(4*np.pi*(df.dist_pc*pc)**2)       # W m^-2
use = df.wd | (df.cls == 'none')
df['analysis'] = ~use & df.good_phot & df.good_astr
print('analysis sample (not WD, colour in Mamajek range, good photometry and astrometry):', int(df.analysis.sum()))
print('dropped for photometry/astrometry quality:', int((~use & ~(df.good_phot & df.good_astr)).sum()))
print(df[df.analysis].cls.value_counts().to_string())
print('excluded from limits (white dwarfs / no usable Bp-Rp colour):', int(df.wd.sum()), int(((df.cls == 'none') & ~df.wd).sum()))
print(df[~use].cls.value_counts().to_string())
print('L_obs (Lsun) median by class:', df[~use].groupby('cls').L_obs.median().round(4).to_dict())
os.makedirs(W(), exist_ok=True)
keep = ['source_id','ra','dec','l','b','parallax','pmra','pmdec','dist_pc','phot_g_mean_mag','bp_rp','MG','ks_m','tm_qual',
        'Teff','BCG','SpT_col','L_obs','wd','cls','Fks_Jy','Fbol_obs','ruwe','good_phot','good_astr','analysis']
df[keep].to_parquet(W('sample.parquet'))
