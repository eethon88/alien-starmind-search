"""Step 9b: targeted VizieR (CfA mirror) cone searches around the target for spectroscopic and photometric catalogues."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
from astroquery.vizier import Vizier
from astropy.coordinates import SkyCoord
import astropy.units as u
c = SkyCoord(268.02005081, 59.01984102, unit='deg')
for cat, rad in [('I/349/ps1', 3), ('III/286/catalog', 5), ('V/164/dr5', 5), ('V/149/sdss12', 3), ('IV/39/tic82', 3), ('II/328/allwise', 3), ('J/AJ/142/138/table2', 5), ('III/283/ravedr6', 5), ('III/279/galah_dr2', 5), ('II/349/ps1', 3)]:
    def q(cat=cat, rad=rad):
        v = Vizier(columns=['**'], row_limit=10, timeout=120); v.VIZIER_SERVER = 'vizier.cfa.harvard.edu'
        r = v.query_region(c, radius=rad*u.arcsec, catalog=cat)
        return r[0].to_pandas() if len(r) else pd.DataFrame({'empty': []})
    t = remote('vz_' + cat.replace('/', '_') + f'_{rad}', q, tries=2, wait=5)
    if t is None: print(cat, '-> UNAVAILABLE')
    elif len(t) == 0: print(cat, '-> no source within', rad, 'arcsec')
    else:
        print(cat, '->', len(t), 'row(s)'); print(t.iloc[0].dropna().head(40).to_string()[:1800])
