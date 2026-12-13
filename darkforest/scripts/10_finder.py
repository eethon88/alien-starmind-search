"""Step 10: finder chart for 2MASS J17520480+5901114: Pan-STARRS1 stack cutouts (gri colour, 2') and DSS2 red (5').
Output: followup/charts/*.fits/.gif, followup/finder_chart.png (+pdf)"""
import sys, os, subprocess; sys.path.insert(0, os.path.dirname(__file__))
from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astropy.visualization import ZScaleInterval, AsinhStretch, ImageNormalize
from astropy.coordinates import SkyCoord
import astropy.units as u
RA, DEC = 268.02005081, 59.01984102      # J2000
PMRA, PMDE = -24.024, 20.156             # mas/yr (Gaia DR3)
CH = os.path.join(ROOT, 'followup', 'charts'); os.makedirs(CH, exist_ok=True)
def sh(cmd): return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout
names = {}
for line in sh(f'curl -sS -m 60 "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra={RA}&dec={DEC}&filters=gri&type=stack"').splitlines()[1:]:
    p = line.split(); names[p[4]] = p[7]
for f in 'gri':
    out = os.path.join(CH, f'ps1_{f}.fits')
    if not os.path.exists(out) or os.path.getsize(out) < 5000:
        subprocess.run(f'curl -sS -m 120 -o {out} "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?ra={RA}&dec={DEC}&size=480&format=fits&red={names[f]}"', shell=True)
d = {f: fits.open(os.path.join(CH, f'ps1_{f}.fits'))[0] for f in 'gri'}
dss = os.path.join(CH, 'dss2_red.fits')
if not os.path.exists(dss) or os.path.getsize(dss) < 5000:
    subprocess.run(f'curl -sS -m 120 -o {dss} "https://archive.stsci.edu/cgi-bin/dss_search?v=poss2ukstu_red&r={RA}&d={DEC}&e=J2000&h=5&w=5&f=fits&c=none&fov=NONE&v3="', shell=True)
hd = fits.open(dss)[0]
fig = plt.figure(figsize=(12, 6.3))
def prep(ax, wcs, size_arcsec, label):
    c = SkyCoord(RA, DEC, unit='deg'); px = wcs.world_to_pixel(c)
    ax.plot([px[0]]*2, [px[1]+size_arcsec*0.05/ (abs(wcs.wcs.cdelt[1])*3600 if wcs.wcs.has_cd() is False else 1)]*2, alpha=0) if False else None
    return px
# PS1 colour
ax1 = fig.add_subplot(1, 2, 1, projection=WCS(d['i'].header))
rgb = np.zeros(d['i'].data.shape + (3,))
for k, f in enumerate(['i', 'r', 'g']):
    a = d[f].data.astype(float); a = np.nan_to_num(a)
    lo, hi = ZScaleInterval(contrast=0.25).get_limits(a); rgb[..., k] = np.clip(np.arcsinh(8*(a-lo)/(hi-lo))/np.arcsinh(8), 0, 1)
ax1.imshow(rgb, origin='lower')
w1 = WCS(d['i'].header); px = w1.world_to_pixel(SkyCoord(RA, DEC, unit='deg')); scale = abs(w1.proj_plane_pixel_scales()[0].to(u.arcsec).value)
ax1.add_patch(plt.Circle((px[0], px[1]), 14/scale, fill=False, ec='yellow', lw=1.2))
ax1.annotate('target', (px[0], px[1]), xytext=(px[0]+30/scale, px[1]+30/scale), color='yellow', arrowprops=dict(arrowstyle='-', color='yellow'))
ax1.set_title("Pan-STARRS1 stack (i,r,g as RGB), 2' x 2'", fontsize=10); ax1.set_xlabel('RA'); ax1.set_ylabel('Dec')
# DSS red
ax2 = fig.add_subplot(1, 2, 2, projection=WCS(hd.header))
a = np.nan_to_num(hd.data.astype(float)); n = ImageNormalize(a, interval=ZScaleInterval(), stretch=AsinhStretch(0.3))
ax2.imshow(a, origin='lower', cmap='gray_r', norm=n)
w2 = WCS(hd.header); px2 = w2.world_to_pixel(SkyCoord(RA, DEC, unit='deg')); sc2 = abs(w2.proj_plane_pixel_scales()[0].to(u.arcsec).value)
ax2.add_patch(plt.Circle((px2[0], px2[1]), 18/sc2, fill=False, ec='red', lw=1.2))
ax2.set_title("DSS2 red, 5' x 5' (POSS-II, epoch c.1990s)", fontsize=10); ax2.set_xlabel('RA'); ax2.set_ylabel('Dec')
fig.suptitle("2MASS J17520480+5901114 = Gaia DR3 1422997676770676096   RA 17:52:04.81  Dec +59:01:11.4 (J2000)   G = 15.37   N up, E left", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'followup', 'finder_chart.png'), dpi=150); fig.savefig(os.path.join(ROOT, 'followup', 'finder_chart.pdf'))
print('pixel scales', scale, sc2, 'sizes', d['i'].data.shape, hd.data.shape)
