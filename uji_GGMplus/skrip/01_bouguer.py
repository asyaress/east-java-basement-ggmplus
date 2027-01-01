"""GGMplus S10E110 -> elevasi, koreksi terrain, gangguan Bouguer lengkap (mGal)."""
import numpy as np, sys
from scipy.fft import rfft2, irfft2, next_fast_len
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
base = sys.argv[1]
RHO, G = 2670.0, 6.67430e-11
def tile(p, dt, nd):
    a = np.fromfile(p, dt); assert a.size == 2500*2500
    a = a.reshape(2500, 2500).T.astype(float)      # [lat S->N, lon W->E]
    a[a == nd] = np.nan
    return a/10
dg = tile(f"{base}/data/S10E110.dg", ">i2", -2**15)
ga = tile(f"{base}/data/S10E110.ga", ">i4", -2**31)
lat = -10 + 0.001 + 0.002*np.arange(2500); lon = 110 + 0.001 + 0.002*np.arange(2500)
js = (lat > -8.9) & (lat < -5.6); is_ = lon < 114.0
dg, ga, lat, lon = dg[js][:, is_], ga[js][:, is_], lat[js], lon[is_]
LON, LAT = np.meshgrid(lon, lat)

# GRS80: gamma(phi,h) = ga - dg ; dicari h ellipsoidal (Newton)
a, f, m, ge, k, e2 = 6378137., 1/298.257222101, 0.00344978600308, 978032.67715, 0.001931851353, 0.00669438002290
s2 = np.sin(np.radians(LAT))**2
g0 = ge*(1+k*s2)/np.sqrt(1-e2*s2)
c1, c2 = 2/a*(1+f+m-2*f*s2), 3/a**2
t, h = ga-dg, np.zeros_like(dg)
for _ in range(6): h -= (g0*(1-c1*h+c2*h*h)-t)/(g0*(-c1+2*c2*h))

# undulasi N: di laut elevasi = 0 sehingga h = N. Laut = sel datar bertetangga no-data, dicari iteratif
def design(x, y):
    x, y = x-112, y+7.2
    return np.stack([np.ones_like(x), x, y, x*x, x*y, y*y], -1)
from scipy.ndimage import distance_transform_edt
ok = np.isfinite(h)
near = ok & (distance_transform_edt(ok) < 20)      # <4,4 km dari batas no-data = pasti laut (zona laut ~10 km)
near[[0,-1]] = False; near[:, [0,-1]] = False
near &= (LAT > -6.95) | (LAT < -8.2)
c, *_ = np.linalg.lstsq(design(LON[near], LAT[near]), h[near], rcond=None)
N = design(LON, LAT)@c
res = h[near]-N[near]
print("N (m) di laut: min/max %.1f/%.1f, rms residu %.2f" % (h[near].min(), h[near].max(), res.std()))
H = np.where(ok, h-N, 0.0)
print("H maks %.0f m di lon %.3f lat %.3f" % (H.max(), *(v.flat[H.argmax()] for v in (LON, LAT))))

# koreksi terrain (pendekatan linear, FFT, radius 60 km)
dy = np.radians(.002)*6371e3; dx = dy*np.cos(np.radians(7.2)); R = 60e3
ny, nx = H.shape; my, mx = int(R/dy), int(R/dx)
yy, xx = np.mgrid[-my:my+1, -mx:mx+1]; r = np.hypot(yy*dy, xx*dx)
K = np.where((r > 0) & (r <= R), 1/np.maximum(r, 1)**3, 0)*dx*dy
sh = [next_fast_len(ny+2*my, True), next_fast_len(nx+2*mx, True)]
FK = rfft2(K, sh, workers=-1)
conv = lambda q: irfft2(rfft2(q, sh, workers=-1)*FK, sh, workers=-1)[my:my+ny, mx:mx+nx]
Hp = np.maximum(H, 0)
TC = .5*G*RHO*1e5*(conv(Hp**2)-2*Hp*conv(Hp)+Hp**2*K.sum())
BD = dg - 2*np.pi*G*RHO*1e5*Hp + TC
BD[~ok] = np.nan
np.savez_compressed(f"{base}/hasil/bouguer.npz", lon=lon, lat=lat, dg=dg, H=np.where(ok, H, np.nan), TC=TC, BD=BD)
w = (LON > 110.7) & (LON < 112.8) & (LAT > -7.7) & (LAT < -6.4) & ok
print("Wilayah studi: TC maks %.1f; BD min/max %.1f/%.1f mGal; H median %.0f m" % (TC[w].max(), BD[w].min(), BD[w].max(), np.median(H[w])))
assert TC[ok].min() > -0.01

kota = {"Purwodadi":(110.91,-7.09),"Cepu":(111.59,-7.15),"Bojonegoro":(111.88,-7.15),"Lamongan":(112.42,-7.12),"Ngimbang":(112.21,-7.28),"Rembang":(111.34,-6.71),"Pati":(111.04,-6.75)}
fig, ax = plt.subplots(1, 2, figsize=(15, 5.6))
for A, Z, cm, tt in ((ax[0], np.where(ok, H, np.nan), "terrain", "Elevasi turunan GGMplus (m)"), (ax[1], BD, "RdYlBu_r", "Gangguan Bouguer lengkap (mGal), rho=2,67")):
    lv = np.linspace(0, 1000, 21) if cm == "terrain" else np.arange(-60, 81, 5)
    q = A.contourf(lon[::3], lat[::3], Z[::3, ::3], lv, cmap=cm, extend="both"); fig.colorbar(q, ax=A, shrink=.8)
    for n, (x, y) in kota.items(): A.plot(x, y, "k^", ms=4); A.text(x+.02, y, n, fontsize=8)
    for n, x in zip(("GRV1","GRV2","GRV3","GRV4"), (111.0, 111.43, 111.75, 112.2)): A.plot([x,x],[-7.6,-6.7],"k--",lw=.8); A.text(x,-7.66,n,fontsize=7,ha="center")
    A.set(xlim=(110.6,112.9), ylim=(-7.8,-6.35), title=tt, aspect=1/np.cos(np.radians(7.1)))
fig.tight_layout(); fig.savefig(f"{base}/hasil/peta_bouguer.png", dpi=130)
