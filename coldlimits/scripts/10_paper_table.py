"""Step 10: LaTeX rows for Table 1 of the note (f95 and number of testable stars) -> paper/table1_rows.tex"""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from common import *
P = pd.read_csv(T_('population_limits_by_class.csv'))
def cell(g, T, g0):
    d = P[(P.group == g) & (P['T'] == T)]; r = d.iloc[np.argmin(np.abs(np.log(d.gamma/g0)))]
    if r.n_testable < 100 or not np.isfinite(r.f95): return r'\nodata'
    m, e = f'{r.f95:.1e}'.split('e'); return rf'${m}{{\times}}10^{{{int(e)}}}$ ({int(r.n_testable):,})'.replace(',', '{,}')
rows = []
for T in [10, 15, 20, 30, 50, 100, 150]:
    rows.append(f'{T} & ' + ' & '.join(cell(g, T, g0) for g, g0 in [('all', 0.9), ('all', 0.01), ('FGK', 0.9), ('FGK', 0.01), ('M', 0.9), ('M', 0.1)]) + r' \\')
open(os.path.join(ROOT, 'paper', 'table1_rows.tex'), 'w').write('\n'.join(rows) + '\n'); print('\n'.join(rows))
