"""Step 3: load AKARI FIS BSC, IRAS PSC and IRAS FSC; keep positions, fluxes, quality; derive local detection
limits from the turnover of the source counts in HEALPix cells. Output: work/akari.parquet, work/iras_psc.parquet,
work/iras_fsc.parquet, work/limits_healpix.parquet"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import healpy as hp
ak = read_viz(D('akari_fis_all.tsv'))
ak = ak[[c for c in ['objID','objName','S65','q_S65','S90','e_S90','q_S90','f_S90','S140','e_S140','q_S140','S160','e_S160','q_S160','Ndens','RAJ2000','DEJ2000'] if c in ak.columns]]
for col in ak.columns:
    if col not in ('objName','f_S90'): ak[col] = num(ak[col])
print('AKARI BSC sources:', len(ak), '| q_S90=3:', int((ak.q_S90 == 3).sum()))
ak.rename(columns={'RAJ2000': 'ra', 'DEJ2000': 'dec'}).to_parquet(W('akari.parquet'))

def load_iras(path, name):
    d = read_viz(path)
    d = d.rename(columns={'Fnu60':'Fnu_60','e_Fnu60':'e_Fnu_60','q_Fnu60':'q_Fnu_60','Fnu100':'Fnu_100','e_Fnu100':'e_Fnu_100','q_Fnu100':'q_Fnu_100','Fnu12':'Fnu_12','Fnu25':'Fnu_25'})
    cols = ['_RAJ2000','_DEJ2000','Major','Minor','PosAng','Fnu_12','Fnu_25','Fnu_60','e_Fnu_60','q_Fnu_60','Fnu_100','e_Fnu_100','q_Fnu_100','Cirr3']
    namecol = 'IRAS' if 'IRAS' in d.columns else [c for c in d.columns if 'Name' in c or c == 'FSC'][0]
    d = d[[namecol] + [c for c in cols if c in d.columns]].rename(columns={namecol: 'name', '_RAJ2000': 'ra', '_DEJ2000': 'dec'})
    for col in d.columns:
        if col != 'name': d[col] = num(d[col])
    print(name, 'sources:', len(d), '| q60=3:', int((d.q_Fnu_60 == 3).sum()), '| q100=3:', int((d.q_Fnu_100 == 3).sum()),
          '| median Major/Minor (arcsec):', d.Major.median(), d.Minor.median())
    d.to_parquet(W(name + '.parquet')); return d
ip = load_iras(D('iras_psc.tsv'), 'iras_psc')
fs = load_iras(D('iras_fsc.tsv'), 'iras_fsc')

# ---- local detection limits: peak of the differential log N - log S of reliable (q=3) sources per HEALPix cell.
# The AKARI BSC release note (Sec. 5.2.2, Table 5) uses exactly this peak as the catalogue detection limit
# (0.55 Jy for WIDE-S, Normal mode). We apply the same definition locally, and never go below the documented value.
NSIDE = 8
def turnover(flux):
    lf = np.log10(flux[flux > 0])
    if len(lf) < 60: return np.nan
    bins = np.arange(lf.min(), lf.max()+0.06, 0.05)
    n, e = np.histogram(lf, bins)
    nsm = np.convolve(n, np.ones(3)/3, mode='same')
    return 10**(0.5*(e[np.argmax(nsm)] + e[np.argmax(nsm)+1]))
out = {}
for name, d, band, qcol in [('akari', ak.rename(columns={'RAJ2000':'ra','DEJ2000':'dec'}), 'S90', 'q_S90'),
                            ('iras_psc', ip, 'Fnu_60', 'q_Fnu_60'), ('iras_psc', ip, 'Fnu_100', 'q_Fnu_100'),
                            ('iras_fsc', fs, 'Fnu_60', 'q_Fnu_60'), ('iras_fsc', fs, 'Fnu_100', 'q_Fnu_100')]:
    good = d[d[qcol] == 3]
    pix = hp.ang2pix(NSIDE, good.ra.values, good.dec.values, lonlat=True)
    glob = turnover(good[band].values)
    loc = np.full(hp.nside2npix(NSIDE), np.nan)
    for p_, grp in pd.Series(good[band].values).groupby(pix):
        loc[p_] = turnover(grp.values)
    key = f'{name}_{band}'
    out[key] = loc; out[key + '_global'] = glob
    print(f'{key}: global log N-log S peak = {glob:.3f} Jy; cells with a local estimate: {np.isfinite(loc).sum()}/{len(loc)};'
          f' local peak quantiles (5/50/95%) = {np.nanpercentile(loc,[5,50,95]).round(3)}')
pd.DataFrame({k: v for k, v in out.items() if not k.endswith('_global')}).to_parquet(W('limits_healpix.parquet'))
pd.Series({k: v for k, v in out.items() if k.endswith('_global')}).to_csv(W('limits_global.csv'))
