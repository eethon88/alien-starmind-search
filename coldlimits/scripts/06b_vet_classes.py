"""Step 6b: assign each far-IR candidate a vetting class, using (in order) known debris-disc / IR-excess catalogues
(Cotten & Song 2016, ApJS 225, 15; Chen et al. 2014, ApJS 211, 25; Herschel DEBRIS/DUNES excess flags), SIMBAD young-star
types, galaxies in the beam, ISM/IR sources in the beam or low Galactic latitude (cirrus/confusion), and compare the
remaining number with the chance-alignment expectation from the shifted-position runs. Rewrites tables/candidates_vetted.csv."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
np.seterr(all='ignore')
c = pd.read_csv(T_('candidates_vetted.csv'))
s = pd.read_parquet(W('perstar.parquet'))[['source_id', 'ra', 'dec', 'pmra', 'pmdec']]
c = c.merge(s, on='source_id', how='left')
dt = -16.0; cosd = np.cos(np.radians(c.dec))
ra0 = c.ra + c.pmra.fillna(0)/3.6e6*dt/cosd; de0 = c.dec + c.pmdec.fillna(0)/3.6e6*dt
def near(cat_ra, cat_de, names, rad=10.):
    out = []
    for a, d in zip(ra0, de0):
        sep = 3600*np.hypot((cat_ra - a)*np.cos(np.radians(d)), cat_de - d); i = np.nanargmin(sep)
        out.append(names[i] if sep[i] < rad else '')
    return out
tc = read_viz_tables(D('debris_cotten_song2016.tsv'))
cs = pd.concat([tc['J/ApJS/225/15/table3'].assign(lst='prime'), tc['J/ApJS/225/15/table4'].assign(lst='reserved')])
c['cotten_song16'] = near(num(cs._RAJ2000).values, num(cs._DEJ2000).values, (cs.Name + ' (' + cs.lst + ')').values)
ch = read_viz_tables(D('debris_chen2014.tsv'))['J/ApJS/211/25/catalog']
c['chen14'] = near(num(ch._RA).values, num(ch._DE).values, ch.Name.values)
mo = read_viz(D('herschel_debris_dunes_fgk.tsv')); mo = mo[mo.D == 'Y'] if 'D' in mo else mo.iloc[:0]
c['herschel_disc'] = near(num(mo._RA).values, num(mo._DE).values, mo.SimbadName.values, 20.)
hl = pd.read_csv(T_('herschel_perstar_limits.csv')); hl = hl[hl.disc_flag == 'Y']
c['herschel_disc'] = [a or b for a, b in zip(c.herschel_disc, near(hl.ra.values, hl.dec.values, hl.simbad.values, 20.))]
def cls(r):
    if r.cotten_song16 or r.chen14 or r.herschel_disc: return 'A: known IR-excess / debris-disc host'
    o = str(r.otype)
    if any(t in o for t in ['TT*', 'Y*O', 'Or*', 'Y*?', 'TT?', 'Ae*', 'Ae?']): return 'B: young star (SIMBAD)'
    if isinstance(r.galaxies_45as, str) and r.galaxies_45as: return 'C: galaxy within 45"'
    if (isinstance(r.ism_yso_ir_45as, str) and r.ism_yso_ir_45as) or abs(r.b) < 5: return 'D: IR/ISM source in beam or |b|<5 (confusion, cirrus)'
    return 'E: no identified natural source'
c['vetting'] = c.apply(cls, axis=1)
c = c.drop(columns=['ra', 'dec', 'pmra', 'pmdec'])
c.to_csv(T_('candidates_vetted.csv'), index=False, float_format='%.4g')
# chance expectation by spectral group
sh = []
for f in sorted(os.listdir(W())):
    if not f.startswith('perstar_shift'): continue
    x = pd.read_parquet(W(f)); ok = np.zeros(len(x), bool)
    for T in TGRID:
        ok |= candidate_mask(x, T)
    sh.append(x[ok].cls.value_counts())
sh = pd.concat(sh, axis=1).fillna(0).mean(axis=1)
tab = pd.crosstab(c.cls, c.vetting, margins=True)
tab['chance_expected'] = sh.reindex(tab.index).fillna(sh.sum())
print(tab.to_string())
tab.to_csv(T_('candidates_vetting_summary.csv'))
E = c[c.vetting.str.startswith('E')]
print('\nUnexplained, by allowed gamma at 50 K (lower end):')
lo = pd.to_numeric(E.allowed_range_50K.astype(str).str.split('-').str[0], errors='coerce')
print(pd.cut(lo, [0, 1e-3, 1e-2, 0.1, 1]).value_counts(dropna=False).sort_index().to_string())
pd.set_option('display.width', 250)
print(E[['main_id','cls','dist_pc','ak_S90','psc_Fnu_60','fsc_Fnu_60','b','allowed_range_50K']].sort_values('dist_pc').head(30).to_string())
print(c[c.vetting.str.startswith('A')][['main_id','cls','dist_pc','cotten_song16','chen14','herschel_disc','allowed_range_50K']].sort_values('dist_pc').to_string())
