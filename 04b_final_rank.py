"""Step 4b: fold the vetting into a final 'starmind score' and write the ranked tables."""
import pandas as pd, numpy as np
v = pd.read_csv('data/shortlist_vetted.csv')
v['otypes'] = v.otypes.fillna(''); v['radio_15as'] = v.radio_15as.fillna('')
young = v.otypes.str.contains(r'Y\*O|TT\*|Or\*|Y\*\?|Em\*|BY\*|YSO|Ae\*') 
wd = v.otypes.str.contains(r'WD') | (v.MG > 2.9*v.bp_rp + 6.3)
near_nb = v.gaia_nb_nearest.fillna('').str.extract(r'([\d.]+)"')[0].astype(float)
v['young'] = young; v['wd'] = wd
v['final'] = (v.score - young*3 - wd*3 - (v.radio_15as != '')*1.5 - (near_nb < 4).fillna(False)*1.0
              + (v.nbref.fillna(0) <= 5)*0.5)
def note(r):
    n = []
    if r.wd: n.append('white dwarf (dusty WD)')
    if r.young: n.append('young star per SIMBAD (' + '|'.join(t for t in r.otypes.split('|') if t in ['Y*O','TT*','Or*','Y*?','Em*','BY*']) + ')')
    if r.radio_15as: n.append('radio source: ' + r.radio_15as)
    if isinstance(r.gaia_nb_nearest, str) and r.gaia_nb_nearest: n.append('Gaia neighbour ' + r.gaia_nb_nearest)
    if r.dMG < -0.75: n.append('sits above the main sequence')
    if r.dMG > 0.3: n.append(f'{r.dMG:.1f} mag under-luminous')
    if r.nbref <= 5 or pd.isna(r.nbref): n.append('barely studied')
    return '; '.join(n)
v['notes'] = v.apply(note, axis=1)
v = v.sort_values(['branch','final'], ascending=[True, False])
v.to_csv('data/ranked_candidates.csv', index=False)
pd.set_option('display.width', 300); pd.set_option('display.max_colwidth', 90)
for b, g in v.groupby('branch'):
    print('==', b, 'young:', g.young.sum(), 'wd:', g.wd.sum(), 'radio:', (g.radio_15as!='').sum(), 'n:', len(g))
    print(g.head(12)[['source_id','main_id','sp_type','dist_pc','phot_g_mean_mag','bp_rp','dMG','ex3','chi3','chi4','T_ex','fIR','R90','final','notes']].round(2).to_string())
