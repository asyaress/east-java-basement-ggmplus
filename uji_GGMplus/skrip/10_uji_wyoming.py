"""Uji pada data yang belum pernah dilihat: cekungan Wyoming. Aturan: ATURAN_UJI_WYOMING.md. Metode diambil langsung dari skrip 05, 06, 09.
Urutan: python 10_uji_wyoming.py <folder> siap | gravitasi | sintetis | uji [tapis_km] [bidang]"""
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
base, MODE = sys.argv[1], sys.argv[2]; W = f"{base}/data/wyoming/isi"; KD = f"{base}/hasil/wyoming_kedalaman.npz"; D = 2.5
KOTAK = {"Bighorn": (-109.2, -107.3, 43.7, 44.8), "Wind River": (-109.2, -106.9, 42.6, 43.5), "Powder River": (-106.8, -104.1, 42.8, 44.8), "Green River": (-110.4, -107.0, 41.1, 42.5)}
if MODE == "siap":   # raster 50 m (kaki) -> sel 2,5 km; tepi 40 km tanpa kedalaman
    import rasterio; from pyproj import Transformer
    def baca(n):
        with rasterio.open(f"{W}/{n}.tif") as r: a = r.read(1); a = np.where((a == r.nodata) | (abs(a) > 6e4), np.nan, a)*.3048e-3; return a[:, :11750], r.bounds
    z, b = baca("PrecambrianDepthFromGroundElevation"); e, _ = baca("PrecambrianElevationFromMeanSeaLevel")
    z2 = np.where(z > 0, np.maximum(z-.1524, 0), z)   # poligon 1.000 kaki diisi ketinggian terendah -> geser setengah interval
    def sel(a):
        a = a.reshape(180, 50, 235, 50); n = np.isfinite(a).sum((1, 3)); return np.where(n > 1250, np.nansum(a, (1, 3))/np.maximum(n, 1), np.nan)
    M = 16; f = lambda a: np.pad(sel(a)[::-1], M, constant_values=np.nan); Z, S = f(z2), f(z+e)   # baris 0 = selatan
    x = b.left+(np.arange(Z.shape[1])-M+.5)*2500; y = b.bottom+(np.arange(Z.shape[0])-M+.5)*2500; X, Y = np.meshgrid(x, y)
    LO, LA = Transformer.from_crs(32159, 4326, always_xy=True).transform(X, Y); np.savez_compressed(KD, Z=Z, S=S, LO=LO, LA=LA)
    print("sel berisi", np.isfinite(Z).sum(), "| kedalaman min/maks %.2f/%.2f km | muka tanah %.2f..%.2f km" % (np.nanmin(Z), np.nanmax(Z), np.nanmin(S), np.nanmax(S)), "| lintang %.2f..%.2f bujur %.2f..%.2f" % (LA.min(), LA.max(), LO.min(), LO.max()))
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(13, 9)); q = ax.pcolormesh(LO, LA, Z, cmap="viridis_r"); fig.colorbar(q, label="kedalaman basement dari muka tanah (km)"); ax.contour(LO, LA, Z, [.5], colors="r", linewidths=.6)
    for n, (a, b_, c, d) in KOTAK.items():
        ax.plot([a, b_, b_, a, a], [c, c, d, d, c], "k-"); ax.text(a+.05, d-.12, n); v = Z[(LO > a) & (LO < b_) & (LA > c) & (LA < d)]; u = v[v >= .5]
        print("%-13s sel uji %d, di bawah 0,5 km %.0f%%, kedalaman P2/P50/P98 %.1f/%.1f/%.1f km" % (n, u.size, np.mean(~(v >= .5))*100, *np.percentile(u, [2, 50, 98])))
    ax.set_aspect(1.37); fig.savefig(f"{base}/hasil/peta_wyoming_kedalaman.png", dpi=75, bbox_inches="tight"); sys.exit()
d = np.load(KD); Zs, LO, LA = d["Z"], d["LO"], d["LA"]
if MODE == "gravitasi":   # koreksi sama dengan skrip 01; geoid dari muka tanah WSGS
    from scipy.fft import rfft2, irfft2, next_fast_len
    from scipy.ndimage import gaussian_filter; from scipy.interpolate import RegularGridInterpolator as RGI
    RHO, G = 2670.0, 6.67430e-11; T01 = open(f"{base}/skrip/01_bouguer.py", encoding="utf8").read(); ptg = lambda a, b: T01[T01.index(a):T01.index(b)]
    exec(ptg("def tile", "dg = tile")); ub = lambda e, t, nd: np.concatenate([tile(f"{base}/data/N40W{w}.{e}", t, nd) for w in (115, 110, 105)], 1)
    lat = 40+.001+.002*np.arange(2500); lon = -115+.001+.002*np.arange(7500); i_ = (lon > -112.6) & (lon < -102.5)
    dg, ga, lon = ub("dg", ">i2", -2**15)[:, i_], ub("ga", ">i4", -2**31)[:, i_], lon[i_]; LON, LAT = np.meshgrid(lon, lat)
    exec(ptg("# GRS80", "# undulasi")); ok = np.isfinite(h); assert ok.all()
    pt = np.c_[LA.ravel(), LO.ravel()]; ke = lambda a, s=5.6: RGI((lat, lon), gaussian_filter(a, (s, s/.73)), bounds_error=False, fill_value=np.nan)(pt).reshape(LO.shape)
    q = lambda x, y: np.stack([(x+107.5)**i*(y-43)**j for i in range(4) for j in range(4-i)], -1); r = ke(h)-d["S"]*1e3; w = np.isfinite(r)
    c = np.linalg.lstsq(q(LO[w], LA[w]), r[w], rcond=None)[0]; e = (r-q(LO, LA)@c)[w]; H = h-q(LON, LAT)@c
    print("undulasi N %.1f..%.1f m; sisa thd muka tanah: rms %.1f m, maks %.0f m (1 m = 0,1 mGal)" % (*np.percentile(r[w], [1, 99]), e.std(), abs(e).max()))
    U = (280, 400); HA, H = H, np.pad(H, ((U[0],)*2, (U[1],)*2), "reflect")   # skrip 01 menganggap luar peta setinggi 0 (laut); di sini topografi dicerminkan
    exec(ptg("# koreksi terrain", "BD =").replace("radians(7.2)", "radians(43)")); assert my < U[0] and mx < U[1]
    H, TC = HA, TC[U[0]:-U[0], U[1]:-U[1]]; BD = dg-2*np.pi*G*RHO*1e5*H+TC; assert -.01 < TC.min() and TC.max() < 150
    B0 = ke(BD); B0[LA > 44.97] = np.nan; np.savez_compressed(f"{base}/hasil/wyoming_bouguer.npz", B0=B0, TC=ke(TC)); print("Bouguer %.0f..%.0f mGal; koreksi medan maks %.0f" % (np.nanmin(B0), np.nanmax(B0), TC.max())); sys.exit()
import scipy.fft as sfft; from matplotlib.path import Path
from scipy.ndimage import gaussian_filter, distance_transform_edt as edt
LUAS = {"Bighorn": [(-109.6, 43.65), (-107.2, 43.65), (-107.2, 45.1), (-109.6, 45.1)], "Wind River": [(-109.6, 42.6), (-106.5, 42.6), (-106.5, 43.6), (-109.6, 43.6)],
        "Powder River": [(-106.9, 42.7), (-104, 42.7), (-104, 45.1), (-106.9, 45.1)], "Green River": [(-111.1, 40.9), (-107, 40.9), (-107, 42.5), (-109.2, 42.5), (-110.6, 43.5), (-111.1, 43.5)]}
FR = {n: Path(v).contains_points(np.c_[LO.ravel(), LA.ravel()]).reshape(LO.shape) for n, v in LUAS.items()}
KOT = {n: (LO > a) & (LO < b) & (LA > c) & (LA < e) for n, (a, b, c, e) in KOTAK.items()}; assert all((KOT[n] & ~FR[n]).sum() == 0 for n in FR)
DZ, NZ, UC = .5, 28, 0.; C = 2*np.pi*6.6743e-11*1e8; cov = np.isfinite(Zs); Z = Zs[tuple(edt(~cov, return_distances=False, return_indices=True))]; land = LA < 44.97
s_km = float(sys.argv[3]) if len(sys.argv) > 3 else 4.; BIDANG = "bidang" in sys.argv; B0 = np.zeros_like(Z)
def kode(f, a, b): t = open(f"{base}/skrip/{f}", encoding="utf8").read(); t = t[t.index(a):]; return t[:t.index(b)].replace(", 11)", ", 14)").replace(".5, 10)", ".5, 13)")
exec(kode("05_uji_3D.py", "P = 60;", "slab =")); m = (edt(cov)*D > 4) & land & (Zs >= .5); TR = {"level": np.ones((LO.size, 1))}
exec(kode("05_uji_3D.py", "def fit(", 'print("cakupan')); exec(kode("05_uji_3D.py", "s = s_km/D", 'print(f"tapis'))
exec(kode("06_uji_kalibrasi.py", "T = TR", "if __name__").replace("te, tr = m & fr,", "te, tr = m & KOT[name],")); SATU, ITS = law(1, 1e6), (0, 10)
exec(kode("09_uji_itresc.py", "def aic", "def nilai"))
def satu(a):   # -> korelasi latih, [kontras, RMSE, bias] untuk (a) gravitasi (b) kedalaman (c) ITRESC; regresi, ITRESC penuh, rata-rata
    global B, Z
    n, b, z = a; fr = FR[n]; tr, te, far = m & ~fr, m & KOT[n], cov & ~fr; B, Z = b, z
    if BIDANG: A = np.stack([np.ones_like(B), LO+107.5, LA-43], -1); B = B-(A@np.linalg.lstsq(A[tr], B[tr], rcond=None)[0])
    o = job((n, fr)); it, w = itresc(B, Z, tr, far, 1, (0, 10)); r = w[0]; K = isi(tr, far); c = np.array([np.mean((B-op(maju(K, law(r, 1e3))))[tr])])
    v = invertz(np.where(fr, Z[tr].mean(), K), fr, B, r, 1e3, c, s, TR["level"], 25, 4.); g = lambda x: (rm(x, te), np.mean((x-Z)[te]))
    return n, np.corrcoef(B[tr], Z[tr])[0, 1], np.corrcoef(B[te], Z[te])[0, 1], (o[1], o[3], o[4]), (o[2], o[5], o[6]), (r, *g(v)), g(it[0]), g(it[10]), g(np.full_like(Z, Z[tr].mean())), te.sum()
def cetak(R):
    print("cekungan | r latih, r uji | (a) gravitasi | (b) kedalaman | (c) ITRESC : kontras RMSE/bias | regresi | ITRESC penuh | rata-rata")
    for o in R: print("%-13s| %.2f %.2f | %s | %s | %s | %s | %s | %s" % (*o[:3], *("%.0f %.2f/%+.1f" % x for x in o[3:6]), *("%.2f/%+.1f" % x for x in o[6:9])))
    N = np.array([o[9] for o in R]); q = lambda f: np.sqrt(np.sum(N*np.array([f(o) for o in R])**2)/N.sum()); G_ = [q(lambda o: o[i][1]) for i in (3, 4, 5)]+[q(lambda o: o[i][0]) for i in (6, 7, 8)]
    print("gabungan RMSE: (a) %.2f (b) %.2f (c) %.2f | regresi %.2f | ITRESC penuh %.2f | rata-rata %.2f" % tuple(G_)); menang = sum(o[5][1] < min(o[3][1], o[4][1]) for o in R)
    print("(c) terbaik di %d/4 cekungan; gabungan %s; syarat korelasi <= -0,5 di %d/4 pembagian" % (menang, "terbaik" if G_[2] < min(G_[:2]) else "bukan terbaik", sum(o[1] <= -.5 for o in R)), flush=True); return menang >= 3 and G_[2] < min(G_[:2])
def buatan(seed, ragam):   # kontras 400 seragam atau berubah antardaerah (simpangan baku 80, 80 km); gangguan 8 mGal/30 km; galat peta 0,5 km/10 km
    g = np.random.default_rng(seed); f = lambda L, sd: (lambda x: x/x[m].std()*sd)(gaussian_filter(g.standard_normal(LO.shape), L/D, mode="wrap"))
    return op(maju(Z, SATU)*(400+ragam*f(80, 80))+f(30, 8)), np.clip(Z+f(10, .5)*(Z > .5), 0, 13.5)
if __name__ == "__main__":
    slab = layers(np.ones(LO.shape))[:, 50, 50]@np.full(NZ, -100.); assert abs(slab+4.19) < .05
    if MODE == "sintetis":
        J = [(n, *buatan(i, rg)) for rg in (0, 1) for i in range(3) for n in FR]
        with ProcessPoolExecutor(4) as ex: R = list(ex.map(satu, J))
        for k_ in range(6): print("\nbuatan, kontras", ("seragam 400", "beragam 400+-80")[k_//3], "ulangan", k_ % 3+1); print("DIDUKUNG" if cetak(R[4*k_:4*k_+4]) else "TIDAK DIDUKUNG")
    if MODE == "uji":
        B0 = np.load(f"{base}/hasil/wyoming_bouguer.npz")["B0"]; B = op(np.where(land, B0, 0)); assert np.isfinite(B).all()
        fr = FR["Bighorn"]; zp = np.where(fr, 2., Z); tr, far = m & ~fr, cov & ~fr; x, y = (itresc(B, z_, tr, far, 1, (0, 5)) for z_ in (Z, zp)); assert abs(x[1]-y[1]).max() < 1e-9 and abs(x[0][5]-y[0][5]).max() < 1e-9   # cek kebocoran
        with ProcessPoolExecutor(4) as ex: R = list(ex.map(satu, [(n, B, Z) for n in FR]))
        print(f"\ngravitasi asli | tapis {s_km} km | bidang miring {'dibuang' if BIDANG else 'tidak'}"); print("DIDUKUNG" if cetak(R) else "TIDAK DIDUKUNG")
