"""Uji sintetis: gangguan apa yang membuat kalibrasi densitas ke GRAVITASI salah, sementara kalibrasi ke KEDALAMAN lebih baik?
Basement benar = peta seismik; gravitasi buatan = model maju + gangguan. Lalu langkah skrip 06 diulang: latih di utara, tebak Kendeng, dan sebaliknya.
Kedalaman di luar peta dan di wilayah yang disisihkan diisi regresi, seperti skrip 05-06; "| bocor" = cara lama yang memakai kedalaman wilayah uji.
Argumen: folder [jumlah_ulangan acak | cek] [hanya skenario yang memuat kata ini]. Grid 3 km (skrip 05: 1,5 km) supaya cepat; baris "DATA ASLI" membuktikan polanya sama."""
import sys, time, numpy as np, scipy.fft as sfft
from concurrent.futures import ProcessPoolExecutor
base, NS_ = sys.argv[1], int(sys.argv[2]) if sys.argv[2:] not in ([], ["cek"]) else 10; av = sys.argv; sys.argv = av[:2]
src = open(f"{base}/skrip/05_uji_3D.py", encoding="utf8").read().split("sd, r, l, c = fit(G, B, m, T)")[0].rsplit("print(f\"tapis", 1)[0]
for a, b in (("D, DZ, NZ = 1.5, .5, 22", "D, DZ, NZ = 3., 1., 11"), ("P = 60", "P = 33"), ('print("uji lempeng', '0 and print("uji lempeng'), ('print("cakupan', '0 and print("cakupan')):
    assert src.count(a) == 1, a; src = src.replace(a, b)
exec(src); sys.argv = av
T = TR["level"]; RS = (100, 150, 200, 250, 300, 350, 400, 500, 600, 800); SOUTH = LA < -7.3; U = 1e6
Ztrue, Breal = Z.copy(), B.copy(); fwd = lambda z, r, l: cepat(z, r) if l == U else np.tensordot(law(r, l), layers(z), 1)
tt = np.arange(NZ)[:, None, None]*DZ; EK = (np.exp(-k*(tt+DZ/2))*C*DZ).astype(np.float32)
DEN = np.maximum(gaussian_filter(land.astype(float), s), 1e-6); op = lambda a: gaussian_filter(np.where(land, a, 0.), s)/DEN   # = op() skrip 05 tanpa upward continuation
def cepat(z, r):   # sama dengan law(r, U)@layers(z), tetapi satu FFT balik
    f = sfft.rfft2(np.pad(np.clip((z-tt)/DZ, 0, 1).astype(np.float32), ((0, 0), (P, P), (P, P)), mode="edge"))
    return -r*sfft.irfft2((f*EK).sum(0), s=(ny+2*P, nx+2*P))[P:-P, P:-P].astype(float)
def inversi(z, free, r, c):   # = invertz() skrip 05 untuk kontras seragam, 25 iterasi, penghalusan 4 km
    z = z.copy()
    for _ in range(25):
        z = np.where(free, np.clip(z+.5*(op(cepat(z, r))+c-B)/(C*r), .1, 11), z); z = np.where(free, gaussian_filter(z, 4./D), z)
    return z
def field(rng, L, sd):   # medan acak berkorelasi, simpangan baku sd di wilayah uji
    f = gaussian_filter(rng.standard_normal((ny+2*P, nx+2*P)), L/D, mode="wrap")[P:-P, P:-P]; return (f-f[m].mean())/f[m].std()*sd
def upc(a, h): return np.fft.irfft2(np.fft.rfft2(np.pad(a, P, mode="edge"))*np.exp(-k*h), s=(ny+2*P, nx+2*P))[P:-P, P:-P]
Zluar = isi(m, cov); Zluar = np.where(cov, Ztrue, gaussian_filter(Zluar, 1.5))   # struktur "nyata" di luar peta seismik
def scen(name, seed):   # -> gravitasi (sebelum tapis), kedalaman yang "diketahui"
    rng = np.random.default_rng(1000+seed); g = fwd(Ztrue, 400, U); z = Ztrue
    if name.startswith("acak"): _, L, sd = name.split(); g = g+field(rng, float(L), float(sd))
    if "galat seismik" in name: z = np.clip(Ztrue+field(rng, 10, float(name.split("galat seismik ")[1].split()[0])), .1, 11)
    if name.startswith("isostasi"): g = g-float(name.split()[1])*upc(g, 30)      # akar Moho di bawah cekungan, arah berlawanan
    if name.startswith("pemadatan"): g = fwd(Ztrue, 700, 4.)
    if name.startswith("densitas utara"): w = gaussian_filter(SOUTH.astype(float), 10/D); g = g*w+fwd(Ztrue, float(name.split()[2]), U)*(1-w)
    if name.startswith("Kendeng tambahan"): g = g+float(name.split()[2])*gaussian_filter(SOUTH.astype(float), 10/D)   # massa ringan non-basement di selatan
    if name.startswith("luar peta beda"): g = fwd(Zluar, 400, U)
    if "+ acak" in name: g = g+field(rng, 30, 8)
    return g, z
def work(a):
    global Z, G, B
    name, seed = a
    bersih = not name.endswith("| bocor"); name = name.replace(" | bocor", "")
    if name == "DATA ASLI": Z, B = Ztrue, Breal
    else: g, Z = scen(name, seed); B = op(g)
    o = []
    for fr in (SOUTH, ~SOUTH):
        te, tr = m & fr, m & ~fr; rows = []; K = isi(tr, cov & ~fr) if bersih else Z; G = np.array([op(x) for x in layers(K)]); par = lambda r: np.array([np.mean((B-np.tensordot(law(r, U), G, 1))[tr])])
        inv = lambda r, free: inversi(np.where(free, Z[tr].mean(), K), free, r, par(r)[0])
        for r in RS: rows.append((r, (B-np.tensordot(law(r, U), G, 1))[tr].std(), rm(inv(r, tr), tr)))
        rg, rz = (min(rows, key=lambda t: t[i])[0] for i in (1, 2))
        for r in (rg, rz): zi = inv(r, fr); o += [r, rm(zi, te), np.mean((zi-Z)[te])]
        z = np.polyval(np.polyfit(B[tr], Z[tr], 1), B); o += [rm(z, te), np.mean((z-Z)[te])]
    return a[0], o
if __name__ == "__main__":
    a_ = np.tensordot(law(300, U), layers(Z), 1); assert abs(a_-cepat(Z, 300)).max() < .01   # jalur cepat = jalur skrip 05
    if sys.argv[2:] == ["cek"]:
        x = invertz(np.where(SOUTH, 4., Z), SOUTH, B, 300, U, np.array([20.]), s, T, 25, 4.); assert abs(x-inversi(np.where(SOUTH, 4., Z), SOUTH, 300, 20.)).max() < .02; t_ = time.time(); work(("DATA ASLI", 0)); print("cek lulus; satu pekerjaan %.1f s" % (time.time()-t_)); sys.exit()
    t0 = time.time(); one_ = ["DATA ASLI", "DATA ASLI | bocor", "kontrol", "luar peta beda", "isostasi 0.5", "isostasi 1", "pemadatan", "densitas utara 200"]
    rnd = ["acak 10 10", "acak 30 10", "acak 60 10", "galat seismik 1", "isostasi 0.5 + acak", "pemadatan + acak", "luar peta beda + acak", "densitas utara 200 + acak", "densitas utara 300 + acak", "Kendeng tambahan -15 + acak", "densitas utara 300 + galat seismik 0.7 + acak", "densitas utara 300 + galat seismik 1 + acak"]
    J = [(n, 0) for n in one_]+[(n, i) for n in rnd for i in range(NS_)]; R_ = {}
    if len(sys.argv) > 3: J = [j for j in J if j[0] in ("DATA ASLI", "kontrol") or sys.argv[3] in j[0]]
    with ProcessPoolExecutor(4) as ex:
        for n, o in ex.map(work, J): R_.setdefault(n, []).append(o)
    print("kontras benar 400 kg/m3; median [P10..P90] antarulangan; menang = % ulangan dengan RMSE kalibrasi kedalaman < kalibrasi gravitasi")
    for j, t in ((0, "TEBAK KENDENG (latih utara)"), (8, "TEBAK UTARA (latih Kendeng)")):
        print(f"\n{t}\n{'skenario':28s} n | r0 grav | r0 dalam | RMSE grav  dalam  regresi | bias grav  dalam  regresi | menang")
        for n, o in R_.items():
            a = np.array(o)[:, j:j+8]; q = np.median(a, 0); lo, hi = np.percentile(a[:, 0], [10, 90])
            print(f"{n:28s}{len(a):2d} | {q[0]:.0f} [{lo:.0f}..{hi:.0f}] | {q[3]:.0f} | {q[1]:.2f} {q[4]:.2f} {q[6]:.2f} | {q[2]:+.1f} {q[5]:+.1f} {q[7]:+.1f} | {100*np.mean(a[:, 4] < a[:, 1]):.0f}%  (seri {100*np.mean(a[:, 4] == a[:, 1]):.0f}%)")
    print("\nmirip data asli = % ulangan dengan: Kendeng bias kalibrasi gravitasi > +1,5 km, |bias regresi| < 0,7 km, kalibrasi kedalaman menang")
    for n, o in R_.items(): a = np.array(o); print(f"{n:32s}{100*np.mean((a[:, 2] > 1.5) & (abs(a[:, 7]) < .7) & (a[:, 4] < a[:, 1])):.0f}%")
    k0 = R_["kontrol"][0]; assert k0[0] == 400 and abs(k0[3]-400) <= 50 and k0[1] < .5, "kontrol tanpa gangguan harus memulihkan 400 kg/m3"
    print("\nkontrol lulus; waktu %.0f s" % (time.time()-t0))
