"""Apakah kontras densitas (dari gravitasi lawan kedalaman seismik) berbeda antara utara dan Kendeng? Deskriptif: seluruh peta seismik dipakai.
Kontras = kemiringan kuadrat terkecil Bouguer terhadap gravitasi model 1 kg/m3; rentang = bootstrap blok 20 km. Argumen sama dengan skrip 05."""
import sys, numpy as np
base = sys.argv[1]
exec(open(f"{base}/skrip/05_uji_3D.py", encoding="utf8").read().split("sd, r, l, c = fit(G, B, m, T)")[0].rsplit("print(f\"tapis", 1)[0])
p = -np.tensordot(law(1, 1e6), G, 1); rng = np.random.default_rng(0)   # p > 0: besarnya defisit gravitasi per kg/m3
kx_, ky_ = ((LO-110.5)*110/20).astype(int), ((LA+8)*110.6/20).astype(int); cell = kx_*100+ky_
def r_(w): return -np.polyfit(p[w], B[w], 1)[0]
def boot(w, n=1000):
    ids = [np.flatnonzero((cell == c) & w) for c in np.unique(cell[w])]; pf, bf = p.ravel(), B.ravel(); o = []
    for _ in range(n): i = np.concatenate([ids[j] for j in rng.integers(len(ids), size=len(ids))]); o.append(-np.polyfit(pf[i], bf[i], 1)[0])
    return np.array(o), len(ids)
syn = -400*p; assert abs(-np.polyfit(p[m], syn[m], 1)[0]-400) < 1e-6
for cut in (-7.2, -7.3, -7.4):
    N, S = m & (LA >= cut), m & (LA < cut); (a, na), (b, nb) = boot(N), boot(S); q = lambda v: "%.0f..%.0f" % tuple(np.percentile(v, [5, 95]))
    print(f"batas {cut}: kontras utara {r_(N):.0f} [{q(a)}] ({na} blok) | Kendeng {r_(S):.0f} [{q(b)}] ({nb} blok) | selisih {r_(S)-r_(N):+.0f} [{q(b-a)}] | peluang Kendeng lebih besar {np.mean(b > a):.2f}")
# Kontrol: kontras sebenarnya seragam 400, tetapi kedalaman "seismik" diberi galat berkorelasi 10 km. Berapa selisih semu yang muncul?
def field(L, sd):
    f = gaussian_filter(rng.standard_normal(LO.shape), L/D, mode="wrap"); return f/f[m].std()*sd
g0 = op(maju(Z, law(400, 1e6)))
for sd in (0., .7, 1.):
    o = []
    for _ in range(1 if sd == 0 else 200):
        pz = -op(maju(np.clip(Z+field(10, sd) if sd else Z, .1, 11), law(1, 1e6)))
        o.append([[-np.polyfit(pz[w], g0[w], 1)[0] for w in (m & (LA >= c), m & (LA < c))] for c in (-7.2, -7.3, -7.4)])
    o = np.array(o); df = o[..., 1]-o[..., 0]
    if sd == 0: assert abs(o-400).max() < 1
    print(f"kontrol galat seismik {sd} km, kontras seragam 400: " + " | ".join(f"batas {c}: utara {o[:, i, 0].mean():.0f}, Kendeng {o[:, i, 1].mean():.0f}, selisih semu {df[:, i].mean():+.0f} [{np.percentile(df[:, i], 5):.0f}..{np.percentile(df[:, i], 95):.0f}]" for i, c in enumerate((-7.2, -7.3, -7.4))))
