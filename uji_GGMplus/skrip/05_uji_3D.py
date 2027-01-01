"""Argumen: folder [tapis_km] [geser_x,geser_y] [jumlah_blok; negatif = blok menurut lintang; -2 = Kendeng (selatan -7,3) lawan sisanya] [skala_kedalaman] [tinggi_upward_continuation_km].
Uji 3D: gravitasi dihitung dari peta basement seismik (Mubin 2018) lalu dibandingkan dengan GGMplus; validasi silang antarblok."""
import sys, colorsys, numpy as np, scipy.fft as sfft
from PIL import Image
from scipy.ndimage import median_filter, gaussian_filter, distance_transform_edt as edt
from scipy.interpolate import RegularGridInterpolator as RGI
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
base = sys.argv[1]; D, DZ, NZ = 1.5, .5, 22; C = 2*np.pi*6.6743e-11*1e8
im = np.asarray(Image.open(f"{base}/data/mubin2018_fig7c_basement.png").convert("RGB"))/255.
hsv = np.array([colorsys.rgb_to_hsv(*p) for p in im.reshape(-1, 3)]).reshape(im.shape)
ly = np.arange(18, 136); lh = np.maximum.accumulate([colorsys.rgb_to_hsv(*np.median(im[y, 4:13], 0))[0] for y in ly])
zm = np.where((hsv[..., 1] > .45) & (hsv[..., 2] > .35), np.interp(hsv[..., 0], lh, 1+(ly-23.7)/14.17), np.nan); zm[:142, :40] = np.nan   # buang legenda
lon = np.arange(110.5, 113.2, D/110.0); lat = np.arange(-8.0, -5.9, D/110.6); LO, LA = np.meshgrid(lon, lat)
shift0 = [float(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 else [0, 0]
X = np.rint(210.7+shift0[0]*.87+(LO-112.66)*110.9*.87).astype(int); Y = np.rint(93.3+shift0[1]*.87+(-5.80-LA)*110.6*.87).astype(int)
ok = (X >= 2) & (Y >= 2) & (X < im.shape[1]-2) & (Y < im.shape[0]-2); Zs = np.full(LO.shape, np.nan)
for j, i in zip(*np.nonzero(ok)):
    w = zm[Y[j, i]-1:Y[j, i]+2, X[j, i]-1:X[j, i]+2]
    if np.isfinite(w).sum() >= 6: Zs[j, i] = np.nanmedian(w)
cov = np.isfinite(Zs); idx = edt(~cov, return_distances=False, return_indices=True); NB = int(sys.argv[4]) if len(sys.argv) > 4 else 5; SC = float(sys.argv[5]) if len(sys.argv) > 5 else 1.; UC = float(sys.argv[6]) if len(sys.argv) > 6 else 0.
Z = median_filter(Zs[tuple(idx)], 3)*SC
d = np.load(f"{base}/hasil/bouguer.npz"); bd = d["BD"]; q = np.isfinite(bd); n = 6
def low(a, m, s):   # konvolusi Gauss ternormalisasi, aman terhadap NaN
    return gaussian_filter(np.where(m, a, 0.), s)/np.maximum(gaussian_filter(m.astype(float), s), 1e-6)
bs = low(bd, q, n/2)[::n, ::n]; qs = q[::n, ::n]
itp = lambda a: RGI((d["lat"][::n], d["lon"][::n]), a, bounds_error=False, fill_value=0)(np.c_[LA.ravel(), LO.ravel()]).reshape(LO.shape)
B0, land = itp(bs), itp(qs.astype(float)) > .99; B0 = np.where(land, B0, 0)
P = 60; ny, nx = LO.shape; ky = 2*np.pi*np.fft.fftfreq(ny+2*P, D)[:, None]; kx = 2*np.pi*np.fft.rfftfreq(nx+2*P, D); k = np.hypot(ky, kx)
def layers(z):   # mGal per kg/m3 tiap lapis
    o = []
    for m in range(NZ):
        t = m*DZ; f = np.pad(np.clip((z-t)/DZ, 0, 1), P, mode="edge")
        o.append(np.fft.irfft2(np.fft.rfft2(f)*np.exp(-k*(t+DZ/2)), s=(ny+2*P, nx+2*P))[P:-P, P:-P]*C*DZ)
    return np.array(o)
tt = np.arange(NZ)[:, None, None]*DZ; EK = (np.exp(-k*(tt+DZ/2))*C*DZ).astype(np.float32)
def maju(z, w):   # = np.tensordot(w, layers(z), 1), tetapi satu FFT balik
    f = sfft.rfft2(np.pad(np.clip((z-tt)/DZ, 0, 1).astype(np.float32), ((0, 0), (P, P), (P, P)), mode="edge"))
    return sfft.irfft2((f*EK*w[:, None, None].astype(np.float32)).sum(0), s=(ny+2*P, nx+2*P))[P:-P, P:-P].astype(float)
zc = (np.arange(NZ)+.5)*DZ; law = lambda r0, lam: -r0*np.exp(-zc/lam)
slab = layers(np.full(LO.shape, 1.))[:, 50, 50]@np.full(NZ, -100.); print("uji lempeng 1 km, -100 kg/m3: %.2f mGal (teori -4.19)" % slab); assert abs(slab+4.19) < .05
inner = (edt(cov)*D > 4) & (LA < -6.5);   # tanpa P. Bawean
LAWS = [(r, l) for r in range(50, 901, 50) for l in (2, 3, 4, 6, 8, 12, 20, 1e3)]
s_km = float(sys.argv[2]) if len(sys.argv) > 2 else 4.; shift = [float(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else [0, 0]
m = inner & land; AX = LA if NB < 0 else LO; NS = NB < 0; NB = abs(NB); edge = [-7.3] if NS and NB == 2 else np.quantile(AX[m], np.arange(1, NB)/NB); blk = np.digitize(AX, edge); one = np.ones(LO.size)
TR = {"level": np.c_[one], "level+tren": np.c_[one, (LO-111.7).ravel()*110, (LA+7.1).ravel()*110.6]}
q1, q2 = (LO-111.7).ravel(), (LA+7.1).ravel(); TR["level+orde2"] = np.c_[TR["level+tren"], q1*q1*100, q1*q2*100, q2*q2*100]
def fit(G, B, m, T):
    best = None
    for r, l in LAWS:
        p = np.tensordot(law(r, l), G, 1); c, *_ = np.linalg.lstsq(T[m.ravel()], (B-p)[m], rcond=None); e = (B-p)[m]-T[m.ravel()]@c; s = e.std()
        if best is None or s < best[0]: best = (s, r, l, c)
    return best
def invertz(z, free, B, r, l, c, s, T, it=40, reg_km=0):
    reg = (T@c).reshape(LO.shape); z = z.copy()
    for _ in range(it):
        g = op(maju(z, law(r, l))); z = np.where(free, np.clip(z+.5*(g+reg-B)/(C*r*np.exp(-np.minimum(z, 8)/l)), .1, 11), z)
        if reg_km: z = np.where(free, gaussian_filter(z, reg_km/D), z)
    return z
print("cakupan uji: %d sel (%.0f km2), seismik %.1f-%.1f km, simpangan baku %.1f km" % ((inner & land).sum(), (inner & land).sum()*D*D, *np.percentile(Z[inner & land], [2, 98]), Z[inner & land].std()))
s = s_km/D; DEN = np.maximum(gaussian_filter(land.astype(float), s), 1e-6); near = edt(~land, return_distances=False, return_indices=True)
def op(a):   # tapis; bila UC>0 dikurangi regional upward continuation setinggi UC km (operator sama untuk data dan model)
    o = gaussian_filter(np.where(land, a, 0.), s)/DEN   # = low(a, land, s)
    if UC: o = o-np.fft.irfft2(np.fft.rfft2(np.pad(o[tuple(near)], P, mode="edge"))*np.exp(-k*UC), s=(ny+2*P, nx+2*P))[P:-P, P:-P]
    return o
a_ = np.tensordot(law(300, 1e3), layers(Z), 1); assert abs(a_-maju(Z, law(300, 1e3))).max() < .01   # jalur cepat = jalur lapisan
def isi(tr, known):   # kedalaman yang boleh dipakai saat kalibrasi: "known" dari seismik, sisanya regresi gravitasi wilayah latih, laut = nilai known terdekat
    zr = np.clip(np.polyval(np.polyfit(B[tr], Z[tr], 1), B), .5, 10); zn = Z[tuple(edt(~known, return_distances=False, return_indices=True))]
    return np.where(known, Z, np.where(land, zr, zn))
B = op(B0); G = np.array([op(g) for g in layers(Z)]); rm = lambda a, w: np.sqrt(np.mean((a-Z)[w]**2))
print(f"tapis Gauss {s_km} km, geser peta {shift} km, skala kedalaman {SC}, upward continuation {UC} km; korelasi Bouguer-kedalaman {np.corrcoef(B[m], Z[m])[0,1]:.2f}"); out = {}
for n_, T in TR.items():
    sd, r, l, c = fit(G, B, m, T); flat = (B[m]-T[m.ravel()]@np.linalg.lstsq(T[m.ravel()], B[m], rcond=None)[0]).std()
    print(f"  maju 3D, regional={n_}: kontras {r} kg/m3, lam {l} km, sisa {sd:.1f} dari {flat:.1f} mGal (varians terjelaskan {100*(1-sd**2/flat**2):.0f}%)")
    if n_ == "level": out["p"] = np.tensordot(law(r, l), G, 1)+(T@c).reshape(LO.shape)
pred = {k: np.full(LO.shape, np.nan) for k in ("rata-rata", "seismik terdekat", "lintang saja", "Bouguer saja", "Bouguer+lintang", "inversi level", "inversi level+tren", "inversi level halus", "inversi level+tren halus", "inversi level+orde2", "inversi level+orde2 halus")}
for b in range(NB):
    fr = blk == b; te, tr = m & fr, m & ~fr; far = cov & ~fr; ii = edt(~far, return_distances=False, return_indices=True)
    pred["rata-rata"][te] = Z[tr].mean(); pred["seismik terdekat"][te] = Z[tuple(ii)][te]
    for k_, cols in (("lintang saja", [LA]), ("Bouguer saja", [B]), ("Bouguer+lintang", [B, LA])):
        A = np.stack([v for v in cols]+[np.ones_like(B)], -1); w = np.linalg.lstsq(A[tr], Z[tr], rcond=None)[0]; pred[k_][te] = (A@w)[te]
    K = isi(tr, far); GK = np.array([op(g) for g in layers(K)])   # tanpa kedalaman blok uji
    for n_, T in TR.items():
        _, r, l, c = fit(GK, B, tr, T); pred["inversi "+n_][te] = invertz(np.where(fr, Z[tr].mean(), K), fr, B, r, l, c, s, T)[te]
        pred["inversi "+n_+" halus"][te] = invertz(np.where(fr, Z[tr].mean(), K), fr, B, r, l, c, s, T, 25, 4.)[te]
print(f"  uji silang {NB} blok (RMSE km tiap blok {'selatan->utara, batas lintang '+str(np.round(edge, 2)) if NS else 'barat->timur'} | gabungan | r | bias tiap blok)")
for k_, v in pred.items(): print(f"  {k_:24s}", " ".join("%4.1f" % rm(v, m & (blk == b)) for b in range(NB)), "| %.2f | %.2f |" % (rm(v, m), np.corrcoef(v[m], Z[m])[0, 1]), " ".join("%+.1f" % np.mean((v-Z)[m & (blk == b)]) for b in range(NB)))
for b in range(NB):
    w_ = m & (blk == b); print("  blok %d: n=%d, seismik rata-rata %.1f km, Bouguer %.0f..%.0f mGal, r dalam blok (Bouguer, kedalaman) %.2f" % (b+1, w_.sum(), Z[w_].mean(), *np.percentile(B[w_], [2, 98]), np.corrcoef(B[w_], Z[w_])[0, 1]))
w = np.polyfit(B[m], Z[m], 1); e = pred["Bouguer saja"]-Z
print(f"  regresi: kedalaman = {w[1]:.2f} {w[0]:+.4f}*Bouguer (km, mGal); rentang Bouguer latih {B[m].min():.0f}..{B[m].max():.0f} mGal; galat uji silang P5..P95 {np.percentile(e[m], 5):+.1f}..{np.percentile(e[m], 95):+.1f} km")
for n_, x, y in (("GRV1", 111.0, -7.38), ("GRV2", 111.43, -7.47), ("GRV3", 111.78, -7.48), ("GRV4", 112.2, -7.56)):
    j, i = abs(lat-y).argmin(), abs(lon-x).argmin(); print(f"    rendahan {n_}: Bouguer {B[j, i]:.0f} mGal -> {np.polyval(w, B[j, i]):.1f} km")
if s_km != 4 or shift != [0, 0] or NB != 5 or NS or SC != 1 or UC: sys.exit()
p = out["p"]; fig, ax = plt.subplots(2, 2, figsize=(15, 9)); ext = [lon[0], lon[-1], lat[0], lat[-1]]
for a, v, t, cm in zip(ax.flat, (np.where(cov & land, Z, np.nan), np.where(land, B, np.nan), np.where(m, p, np.nan), np.where(m, B-p, np.nan)), ("basement seismik (km)", "Bouguer GGMplus (mGal)", "dihitung dari seismik (mGal)", "sisa (mGal)"), ("viridis_r", "viridis", "viridis", "RdBu_r")):
    h = a.imshow(v, origin="lower", extent=ext, cmap=cm, aspect="auto"); plt.colorbar(h, ax=a); a.set_title(t)
fig.tight_layout(); fig.savefig(f"{base}/hasil/uji_D_3D.png", dpi=80)
