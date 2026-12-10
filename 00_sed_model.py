"""Step 0: toy SED model of a star wrapped in a partial compute swarm.
Star = blackbody (Teff, L); swarm intercepts fraction f of starlight and re-radiates it isotropically
as a blackbody at T_w (energy conserved: L_IR = f L*). Output: band fluxes for charts + detectability grid."""
import numpy as np, json
h,c,k,sig = 6.626e-34,2.998e8,1.381e-23,5.670e-8
Lsun, pc, AU = 3.828e26, 3.086e16, 1.496e11
def Bnu(nu,T): 
    x = h*nu/(k*T); return 2*h*nu**3/c**2/np.expm1(np.clip(x,1e-12,700))
def nuFnu(lam_um, T, L, d_pc):
    """nu*F_nu (W/m^2) at distance d of a blackbody of temperature T and luminosity L."""
    nu = c/(lam_um*1e-6); d=d_pc*pc
    # pi*B_nu / (sigma T^4) is the fraction of total flux per unit frequency
    return nu*np.pi*Bnu(nu,T)/(sig*T**4) * L/(4*np.pi*d**2)
bands = {'BP':0.51,'G':0.62,'RP':0.78,'J':1.24,'H':1.66,'Ks':2.16,'W1':3.35,'W2':4.6,'W3':11.6,'W4':22.1,
         'IRAS60':60,'AKARI90':90,'PACS100':100,'IRAS100':100,'PACS160':160,'SPIRE250':250,'SPIRE500':500,'SCUBA850':850}
stars = {'Sun-like G2V (5772 K, 1 Lsun)':(5772,1.0),'M dwarf (3300 K, 0.02 Lsun)':(3300,0.02)}
lam = np.logspace(np.log10(0.3),np.log10(1500),120)
out = {'lam':lam.round(4).tolist(),'models':[]}
d=10.0
for sname,(Ts,Ls) in stars.items():
    L=Ls*Lsun
    for f in [0.0,0.01,0.1,0.5,0.9]:
        for Tw in [300,100,50,30]:
            if f==0 and Tw!=300: continue
            tot = (1-f)*nuFnu(lam,Ts,L,d) + (f*nuFnu(lam,Tw,L,d) if f>0 else 0)
            out['models'].append({'star':sname,'f':f,'Tw':Tw,'nuFnu':tot.tolist()})
json.dump(out,open('data/sed_models.json','w'))
# detectability grid: excess (mag) relative to bare photosphere in each band
rows=[]
for sname,(Ts,Ls) in stars.items():
    L=Ls*Lsun
    for f in [0.001,0.01,0.1,0.5,0.9]:
        for Tw in [300,100,50,30,10]:
            r={'star':sname,'f':f,'Tw':Tw,'dG_mag':round(-2.5*np.log10(1-f),3)}
            for b in ['Ks','W3','W4','IRAS60','PACS100','PACS160','SPIRE250','SCUBA850']:
                lb=bands[b]; ph=nuFnu(lb,Ts,L,d); sw=f*nuFnu(lb,Tw,L,d)
                r[b+'_ratio']=float(((1-f)*ph+sw)/ph)  # flux relative to bare star
            # orbit radius where a grey element (absorb one face, emit both) sits at Tw
            r['radius_AU']=float(np.sqrt(L/(16*np.pi*sig*Tw**4))/AU)
            rows.append(r)
import pandas as pd
g=pd.DataFrame(rows); g.to_csv('data/detectability_grid.csv',index=False)
pd.set_option('display.width',250); print(g.round(3).to_string())
# Landauer: bit erasures per joule at radiator temperature
for T in [300,100,30,10,3]: print(T,'K', f"{1/(k*T*np.log(2)):.2e} bits/J")
