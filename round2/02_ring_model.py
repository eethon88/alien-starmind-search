"""Round 2, step 2: toy light curves over one orbit for an edge-on clumpy ring of collectors.
Collectors face the star; radiators face radially outward (or towards the orbital poles).
Optical dimming = clump density inside the transit window; outward-radiator IR = sum of projected
radiator area max(0, cos phi) seen by the observer (phi = 0: element between us and the star)."""
import numpy as np, json
phi = np.radians(np.arange(0, 360, 1.0)); a_over_R = 20; win = np.arcsin(1/a_over_R)
sig = np.radians(25)
def dens(p, centre):  # wrapped Gaussian clump of elements
    d = np.angle(np.exp(1j*(p-centre))); return np.exp(-0.5*(d/sig)**2)
t = np.arange(0, 361, 5.0); opt, ir_out, ir_pole_edge, ir_dust = [], [], [], []
for ti in np.radians(t):
    rho = dens(phi, ti - np.pi)            # clump starts on the far side (t=0), transits at t=180 deg
    rho = rho/rho.sum()
    infront = (np.abs(np.angle(np.exp(1j*phi))) < win)
    opt.append(rho[infront].sum())
    ir_out.append((rho*np.clip(np.cos(phi), 0, None)).sum())
    ir_dust.append(rho.sum())              # isotropic emitter: constant
opt = np.array(opt); ir_out = np.array(ir_out)
res = {'t': t.tolist(), 'optical': (-opt/opt.max()).round(3).tolist(),
       'ir_outward': ((ir_out-ir_out.min())/(ir_out.max()-ir_out.min())).round(3).tolist()}
json.dump(res, open('ring_model.json','w')); print(res['optical'][30:44], res['ir_outward'][::6])
