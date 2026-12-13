"""Shared helpers for the cold-radiator limits (coldlimits). Paths are relative to the coldlimits folder."""
import numpy as np, pandas as pd, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
D = lambda *p: os.path.join(ROOT, 'data', *p)
W = lambda *p: os.path.join(ROOT, 'work', *p)
T_ = lambda *p: os.path.join(ROOT, 'tables', *p)
F_ = lambda *p: os.path.join(ROOT, 'figs', *p)
h, k, c, sig = 6.62607015e-34, 1.380649e-23, 2.99792458e8, 5.670374419e-8
pc, Lsun = 3.0856776e16, 3.828e26

def read_viz(path):
    """Read a VizieR asu-tsv file into a DataFrame of stripped strings."""
    lines = [l.rstrip('\n') for l in open(path) if not l.startswith('#') and l.strip()]
    hdr = lines[0].split('\t'); rows = [l.split('\t') for l in lines[3:]]
    d = pd.DataFrame(rows, columns=hdr)
    for col in d.columns: d[col] = d[col].str.strip()
    return d

def num(s): return pd.to_numeric(s, errors='coerce')

def Bnu(lam_um, T):
    nu = c/(np.asarray(lam_um)*1e-6)
    x = np.clip(h*nu/(k*np.asarray(T, float)), 1e-8, 700)
    return 2*h*nu**3/c**2/np.expm1(x)

def bb_fraction_per_Hz(lam_um, T):
    """pi*B_nu(T)/(sigma T^4): fraction of a blackbody's bolometric flux per unit frequency (Hz^-1) at lam."""
    return np.pi*Bnu(lam_um, T)/(sig*np.asarray(T, float)**4)

# ---- band definitions -------------------------------------------------------------------------------
# AKARI FIS: catalogue fluxes are quoted for nu*F_nu = const; colour-correction K = F_cat/F_real(nu_c) for
# blackbodies is tabulated in the AKARI/FIS BSC v1 Release Note, Table 2 (from Shirahata et al. 2009).
AK_TBL_T = np.array([10, 30, 50, 70, 100, 300, 1000, 3000, 10000.])
AK_K = {'S65':  np.array([4.434, 1.050, 0.976, 0.978, 0.992, 1.029, 1.044, 1.048, 1.049]),
        'S90':  np.array([1.840, 0.892, 0.979, 1.066, 1.154, 1.320, 1.381, 1.398, 1.404]),
        'S140': np.array([1.549, 0.957, 0.937, 0.935, 0.935, 0.936, 0.937, 0.937, 0.937]),
        'S160': np.array([1.097, 0.986, 0.986, 0.988, 0.989, 0.992, 0.993, 0.993, 0.993])}
LAMC = {'S65': 65., 'S90': 90., 'S140': 140., 'S160': 160., 'F60': 60., 'F100': 100., 'P100': 100., 'P160': 160.}
# Approximate top-hat passbands (um) for bands without a tabulated K; validated against the AKARI table below.
TOPHAT = {'S65': (50, 80), 'S90': (50, 110), 'S140': (110, 180), 'S160': (140, 180),
          'F60': (40, 80), 'F100': (83, 120), 'P100': (85, 130), 'P160': (130, 210)}

def K_tophat(band, T):
    lo, hi = TOPHAT[band]; lam = np.linspace(lo, hi, 400); nu = c/(lam*1e-6)
    lc = LAMC[band]; nuc = c/(lc*1e-6)
    T = np.atleast_1d(np.asarray(T, float))
    out = []
    for t in T:
        f = Bnu(lam, t); fl = nuc/nu    # flat nu F_nu reference normalised at nu_c
        num_ = np.trapezoid(f, nu); den = np.trapezoid(fl, nu)
        out.append((num_/den)/Bnu(lc, t))
    return np.array(out)

def Kcorr(band, T):
    """Colour correction K = F_catalogue / F_true(lambda_c) for a blackbody of temperature T."""
    T = np.atleast_1d(np.asarray(T, float))
    if band in AK_K:
        return np.interp(np.log10(T), np.log10(AK_TBL_T), AK_K[band])
    return K_tophat(band, T)

# IRAS colour corrections K for blackbodies, IRAS Explanatory Supplement Table Suppl.VI.C.6 (60 and 100 um),
# tabulated for 40 K <= T <= 10000 K. Below 40 K we hold K at its 40 K value; K rises for colder sources in
# broad bands (cf. the AKARI table), so this under-predicts catalogue flux and is conservative.
IR_T  = np.array([40,45,50,55,60,65,70,75,80,85,90,95,100,110,120,130,140,150,160,170,180,190,200,250,300,500,1000,3000,10000.])
IR_K60  = np.array([0.93,0.92,0.91,0.92,0.93,0.94,0.95,0.96,0.97,0.99,1.00,1.01,1.02,1.04,1.06,1.08,1.09,1.11,1.12,1.13,1.14,1.15,1.16,1.19,1.21,1.26,1.29,1.31,1.32])
IR_K100 = np.array([0.98,0.98,0.99,1.00,1.00,1.01,1.01,1.02,1.02,1.03,1.03,1.03,1.04,1.04,1.04,1.05,1.05,1.05,1.06,1.06,1.06,1.06,1.06,1.07,1.07,1.08,1.08,1.09,1.09])

def Kband(band, T):
    T = np.atleast_1d(np.asarray(T, float))
    if band in AK_K: return np.interp(np.log10(T), np.log10(AK_TBL_T), AK_K[band])
    if band == 'F60':  return np.interp(np.log10(T), np.log10(IR_T), IR_K60)
    if band == 'F100': return np.interp(np.log10(T), np.log10(IR_T), IR_K100)
    # Herschel/PACS: approximate top-hat estimate, capped at 1 so that it can only weaken a limit
    return np.minimum(K_tophat(band, T), 1.0)

TGRID = np.array([10, 12, 15, 20, 25, 30, 40, 50, 60, 70, 80, 100, 120, 150.])
GGRID = np.logspace(-4, np.log10(0.9), 41)

def read_viz_tables(path):
    """Read a multi-table VizieR asu-tsv file; returns {table name: DataFrame of stripped strings}."""
    out, name, block = {}, None, []
    def flush():
        ls = [l for l in block if l.strip()]
        if name and len(ls) > 3:
            hdr = ls[0].split('\t'); rows = [l.split('\t') for l in ls[3:]]
            d = pd.DataFrame([r + ['']*(len(hdr) - len(r)) for r in rows], columns=hdr)
            for col in d.columns: d[col] = d[col].str.strip()
            out[name] = d
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('#Name:'): flush(); name, block = l.split(':', 1)[1].strip(), []
        elif not l.startswith('#'): block.append(l)
    flush(); return out

def candidate_mask(x, T):
    """A star is a far-IR 'candidate' at temperature T if it is testable somewhere on the gamma grid, has a reliable
    far-IR detection, and the detection leaves room for a swarm with gamma >= gdet and gamma >= the grid minimum
    (stars whose detected flux is just their photosphere therefore do not count)."""
    gm, gd = x[f'gmax_{int(T)}'].values, x[f'gdet_{int(T)}'].values
    return x.any_det.values & (gd <= GGRID[-1]) & (gm > gd*1.0001) & (gm >= GGRID[0])
