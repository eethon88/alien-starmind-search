"""Step 3b: pre-vetting score and shortlists for each branch."""
import pandas as pd, numpy as np
df = pd.read_pickle('data/merged.pkl')
bulge = (df.l.lt(30)|df.l.gt(330)) & df.b.abs().lt(15)
# Branch A shortlist: robust warm excess
A = df[df.w3ok & (df.chi3 > 5) & (df.ex3 > 0.25) & (df.w3mpro_error < 0.1)].copy()
A['score'] = (A.chi3.clip(upper=30)/10 + np.where(A.w4ok & (A.chi4>3), A.chi4.clip(upper=30)/10, 0)
              + (A.bp_rp > 1.4)*1.0 + (A.dMG > 0.3)*0.5 + (A.ruwe < 1.2)*0.5 - (A.b.abs() < 5)*1.0 - (A.dMG < -0.75)*1.5)  # over-luminous = pre-main-sequence, i.e. young
A['branch'] = 'A warm excess'
# Branch B shortlist: deep, grey, disc-kinematics dimming outside the bulge
B = df[df.dim & (df.dMG > 1.5) & (df.vtan < 40) & (df.grey_resid.abs() < 0.3) & ~bulge & (df.ruwe < 1.2)].copy()
B['score'] = B.dMG + (B.bp_rp > 1.4)*1.0 + (B.irx)*2.0
B['branch'] = 'B grey dimming'
# Branch C: cold far-IR excess, bright stars only (faint stars' far-IR matches are dominated by chance alignments)
C = df[df.coldx & (df.ks_m < 7)].copy()
C['score'] = np.log10(C[['R90','R60']].max(axis=1))
C['branch'] = 'C cold excess'
print('A', len(A), 'B', len(B), 'C', len(C))
# chance-coincidence estimate for AKARI 15" match
dens = 427071/41253; p = dens*np.pi*(15/3600)**2
print('expected chance AKARI matches in sample:', round(p*len(df)))
cols = ['branch','source_id','ra','dec','l','b','dist_pc','phot_g_mean_mag','bp_rp','MG','dMG','vtan','ruwe','ks_m','w3mpro','w4mpro',
        'ex3','chi3','ex4','chi4','T_ex','fIR','R90','R60','akari_name','iras_name','allwise_name','cc_flags','aw_qual','score','irx','dim']
sl = pd.concat([A.sort_values('score', ascending=False).head(60), B.sort_values('score', ascending=False).head(25),
                C.sort_values('score', ascending=False).head(25)])[cols]
sl.to_csv('data/shortlist.csv', index=False)
pd.set_option('display.width',250)
print(sl.groupby('branch').head(8)[['branch','source_id','dist_pc','bp_rp','dMG','ex3','chi3','chi4','T_ex','fIR','R90','score']].round(2).to_string())
