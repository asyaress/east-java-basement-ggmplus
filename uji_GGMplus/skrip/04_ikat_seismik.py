"""Uji titik ikat dari peta basement seismik Mubin dkk. 2018 (Gambar 7c) terhadap ensemble gravitasi."""
import sys, numpy as np, colorsys
from concurrent.futures import ProcessPoolExecutor
from PIL import Image
base = sys.argv[1]
exec(open(f"{base}/skrip/03_ensemble_basement.py", encoding="utf8").read().split("fig, ax =")[0].replace('print("', 'if __name__ == "__main__": print("'))
im = np.asarray(Image.open(f"{base}/data/mubin2018_fig7c_basement.png").convert("RGB"))/255.
hs = lambda p: colorsys.rgb_to_hsv(*p)
# georeferensi: pusat P. Bawean (112,66; -5,80) di piksel (210,7; 93,3); 0,85 piksel/km dari skala batang
px = lambda lon, lat: (210.7+(lon-112.66)*110.9*.87, 93.3+(-5.80-lat)*110.6*.87)
ly = np.arange(18, 136); lh = np.maximum.accumulate([hs(np.median(im[y, 4:13], 0))[0] for y in ly]); lz = 1+(ly-23.7)/14.17
def peta(lon, lat):
    x, y = px(lon, lat); x, y = int(round(x)), int(round(y)); h = [hs(p) for p in im[y-2:y+3, x-2:x+3].reshape(-1, 3)]
    h = [a for a, s, v in h if s > .45 and v > .35]
    return float(np.interp(np.median(h), lh, lz)) if len(h) > 12 else np.nan
PROF = dict(GRV1=111.0, GRV2=111.43, GRV3=111.78, GRV4=112.2)
def profil(x):
    la = np.arange(-7.60, -6.0, DX/KM); g = np.mean([f(np.c_[la, np.full(len(la), x+o)]) for o in (-.02, 0, .02)], 0); k = np.isfinite(g); la, g = la[k], g[k]
    return la, g, np.argmax(np.where((la > -7.3) & (la < -6.95), g, -99)), np.argmin(g), np.array([peta(x, a) for a in la])
def ens(a):
    n, zt_, rl, M, sd = a; la, g, hi, lo, s = profil(PROF[n]); rng = np.random.default_rng(7); nx = len(g); K = kernel(nx+2*NP)
    if rl is None: r0, lam = rng.uniform(400, 870, M), rng.uniform(3, 12, M)
    else: r0, lam = np.array(rl)[:, rng.integers(0, len(rl[0]), M)]
    ns = gaussian_filter1d(rng.standard_normal((nx+60, M)), 6, axis=0)[30:-30]; ns *= 4/ns.std(0)
    zh = np.maximum(zt_*(1+sd*rng.standard_normal(M)), .3); gg = g[:, None]+ns+rng.uniform(-.2, .2, M)*(np.arange(nx)-hi)[:, None]
    gg = np.pad(gg-gg[hi], ((NP, NP), (0, 0)), mode="edge"); lev = -C*r0*lam*(1-np.exp(-zh/lam)); z = np.full_like(gg, 2.)
    for _ in range(5):
        z, mis = invert(gg+lev, K, r0, lam, z, 20); lev = lev+.8*(z[NP+hi]-zh)*C*r0*np.exp(-zh/lam)
    z = z[NP:-NP]; k = (z.max(0) < ZM-.01) & (mis < 3); return z[:, k], r0[k], lam[k]
P = lambda v: "%4.1f-%4.1f-%4.1f" % tuple(np.percentile(v, [5, 50, 95]))
if __name__ == "__main__":
    print("cek peta vs sumur (lokasi sumur = perkiraan dari nama desa): Kujung-1 TD 1,28 km -> peta %.1f; Dander-1 TD 3,24 km -> peta %.1f" % (peta(112.08, -6.96), peta(111.83, -7.22)))
    Q = {n: profil(x) for n, x in PROF.items()}
    for n, (la, g, hi, lo, s) in Q.items():
        c = np.isfinite(s); print(f"{n}: peta seismik mencakup {c.sum()} km, lat {la[c].min():.2f}..{la[c].max():.2f}; di tinggian {s[hi]:.1f} km; di rendahan ({la[lo]:.2f}) {s[lo]:.1f} km; maks {np.nanmax(s):.1f}")
    with ProcessPoolExecutor(4) as ex:
        zt0 = {n: (q[4][q[2]] if np.isfinite(q[4][q[2]]) else 1.5) for n, q in Q.items()}
        A = dict(zip(Q, ex.map(ens, [(n, zt0[n], None, 500, .15) for n in Q]))); RL = []
        print("\nP5-P50-P95 di rendahan (km). A = ikat di tinggian saja (peta +-15%)")
        for n, (la, g, hi, lo, s) in Q.items():
            z, r, l = A[n]; c = np.isfinite(s); p5, p50, p95 = np.percentile(z, [5, 50, 95], 1)
            print(f"{n} A n={z.shape[1]:3d}: {P(z[lo])} | dalam cakupan seismik: {100*np.mean((s[c] >= p5[c]) & (s[c] <= p95[c])):.0f}% titik di dalam P5-P95, selisih median(gravitasi-seismik) {np.median((p50-s)[c]):+.1f} km, RMS {np.sqrt(np.mean((p50-s)[c]**2)):.1f}")
            if np.isfinite(s[lo]):
                k = abs(z[lo]/s[lo]-1) < .15; rest = la < -7.0
                print(f"{n} B + ikat rendahan {s[lo]:.1f} km +-15%: lolos {k.sum()}; r0*lam {P((r*l)[k]/1000) if k.sum() > 4 else '-'} (sebelum {P(r*l/1000)})")
                if k.sum() >= 15: RL.append((n, r[k], l[k]))
        for src, r, l in RL:
            T = [n for n in Q if n != src]
            for n, (z, _, _) in zip(T, ex.map(ens, [(n, zt0[n], (r, l), 300, .15) for n in T])):
                if z.shape[1] < 20: print(f"{n} C densitas dari {src}: lolos hanya {z.shape[1]}"); continue
                print(f"{n} C densitas dari {src} n={z.shape[1]:3d}: {P(z[Q[n][3]])}  (lebar P5-P95 {np.ptp(np.percentile(z[Q[n][3]], [5, 95])):.1f} vs A {np.ptp(np.percentile(A[n][0][Q[n][3]], [5, 95])):.1f})")
