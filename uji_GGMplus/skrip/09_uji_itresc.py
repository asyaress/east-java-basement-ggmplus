"""ITRESC (Florio 2018; rumus dari Florio 2020, Surv. Geophys. 41:935-961) sebagai pembanding ketiga, dengan wilayah uji disisihkan seluruhnya.
Langkah: (1) polinom orde p kedalaman-gravitasi dari wilayah latih, diterapkan ke seluruh peta; (2) kontras densitas dari gravitasi teramati lawan gravitasi model
berdensitas satuan; (3) iterasi b += (g_obs - g_model)*s. Iterasi 0 = regresi. Kedalaman wilayah uji tidak pernah dipakai; gravitasinya dipakai, seperti pada inversi lain.
Ditetapkan sebelum melihat hasil: varian utama = orde 1 (kontras seragam), 10 iterasi. Argumen sama dengan skrip 05; "cek" = uji sintetis;
"sebab" = pemeriksaan sesudah hasil terlihat: pengaruh penghalusan 4 km, jumlah iterasi kecil, dan kontras ITRESC dipakai di inversi skrip 06;
"sintetis" = inversi yang sama dengan dua cara memilih kontras (kecocokan gravitasi, ITRESC) pada data buatan, Kendeng disisihkan, 20 ulangan."""
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
CEK, SEBAB, SINT = "cek" in sys.argv, "sebab" in sys.argv, "sintetis" in sys.argv; sys.argv = [a for a in sys.argv if a not in ("cek", "sebab", "sintetis")]; base = sys.argv[1]
exec(open(f"{base}/skrip/05_uji_3D.py", encoding="utf8").read().split("sd, r, l, c = fit(G, B, m, T)")[0].rsplit("print(f\"tapis", 1)[0].replace('print("', '0 and print("'))
ITS = (0, 5, 10, 25); SATU = law(1, 1e6)
def aic(x, y, ps): return min(ps, key=lambda p: len(x)*np.log(np.mean((y-np.polyval(np.polyfit(x, y, p), x))**2))+2*(p+1))
def itresc(B, Z, tr, far, p, its=ITS, halus=0.):   # -> {iterasi: peta kedalaman}, kontras tiap lapis
    h = np.polyfit(B[tr], Z[tr], p); s1 = np.polyfit(B[tr], Z[tr], 1)[0]
    laut = Z[tuple(edt(~far, return_distances=False, return_indices=True))]; b = np.where(land, np.clip(np.polyval(h, B), .1, 11), laut)
    u = op(maju(b, SATU)); q = 1 if p == 1 else aic(u[m], B[m], (1, 2, 3)); f = np.polyfit(u[m], B[m], q)
    if q == 1: w = SATU*f[0]
    else:   # kontras tiap lapis = kemiringan lengkung g_obs(u) pada kedalaman lapis; shortcut: turunan polinom menggantikan ruas Douglas-Peucker (limit ruas sangat pendek)
        uu = np.linspace(u[m].min(), u[m].max(), 400); zz = np.clip(np.polyval(h, np.polyval(f, uu)), .1, 11); o = np.argsort(zz)
        w = -np.clip(np.interp(zc, zz[o], np.polyval(np.polyder(f), uu)[o]), 20, 1000)
    g0 = op(maju(b, w)); c = np.mean((B-g0)[m]); out = {}
    for i in range(max(its)+1):
        if i in its: out[i] = b.copy()
        b = np.where(land, np.clip(b+(B-c-op(maju(b, w)))*s1, .1, 11), laut)
        if halus: b = np.where(land, gaussian_filter(b, halus/D), laut)
    return out, -w
def nilai(a):
    nama, fr = a; te, tr, far = m & fr, m & ~fr, cov & ~fr; r = {}
    for p in (1, 2, 3, 4):
        o, w = itresc(B, Z, tr, far, p); r[p] = [(rm(v, te), np.mean((v-Z)[te])) for v in o.values()]+[w]
    return nama, aic(B[tr], Z[tr], (1, 2, 3, 4)), r, te.sum()
def sebab(a):
    nama, fr = a; te, tr, far = m & fr, m & ~fr, cov & ~fr; q = lambda v: "%.2f/%+.1f" % (rm(v, te), np.mean((v-Z)[te]))
    o, w = itresc(B, Z, tr, far, 1, (0, 1, 2, 3, 10)); h, _ = itresc(B, Z, tr, far, 1, (5, 10, 25), 4.); K = isi(tr, far); r = w[0]
    c = np.array([np.mean((B-op(maju(K, law(r, 1e3))))[tr])]); v = invertz(np.where(fr, Z[tr].mean(), K), fr, B, r, 1e3, c, s, TR["level"], 25, 4.)
    return f"{nama:14s} iterasi 0/1/2/3/10: {' '.join(q(x) for x in o.values())} | dihaluskan 4 km, iterasi 5/10/25: {' '.join(q(x) for x in h.values())} | inversi skrip 06 dengan kontras ITRESC {r:.0f}: {q(v)}"
def sintetis(a):   # basement benar Z; kontras benar 400 di Kendeng dan "utara" di utara; kedalaman yang diketahui diberi galat; semua diperlakukan seperti data asli
    utara, gs, gg, seed = a; rng = np.random.default_rng(seed); fr = LA < -7.3; tr, te, far = m & ~fr, m & fr, cov & ~fr
    def f(L, sd): x = gaussian_filter(rng.standard_normal(LO.shape), L/D, mode="wrap"); return x/x[m].std()*sd
    w = gaussian_filter(fr.astype(float), 10/D); g = op(maju(Z, SATU)*(400*w+utara*(1-w))+f(30, gg)); zk = np.clip(Z+f(10, gs), .1, 11)
    zr = np.clip(np.polyval(np.polyfit(g[tr], zk[tr], 1), g), .5, 10); K = np.where(far, zk, np.where(land, zr, zk[tuple(edt(~far, return_distances=False, return_indices=True))]))
    u = op(maju(K, SATU)); rg = np.polyfit(u[tr], g[tr], 1)[0]; rt = itresc(g, zk, tr, far, 1, (0,))[1][0]; o = [rg, rt]
    for r in (rg, rt): v = invertz(np.where(fr, zk[tr].mean(), K), fr, g, r, 1e3, np.array([np.mean((g-op(maju(K, law(r, 1e3))))[tr])]), s, TR["level"], 25, 4.); o += [rm(v, te), np.mean((v-Z)[te])]
    z = np.polyval(np.polyfit(g[tr], zk[tr], 1), g); return o+[rm(z, te), np.mean((z-Z)[te])]
if __name__ == "__main__":
    KD = [(f"Kendeng <{c_}", LA < c_) for c_ in (-7.2, -7.3, -7.4)]
    if CEK:   # gravitasi buatan dari Z: kontras harus pulih dan iterasi harus memperbaiki regresi
        rng = np.random.default_rng(0)
        for nama, lw in (("seragam 400", law(400, 1e6)), ("pemadatan 700 exp(-z/4)", law(700, 4.))):
            g = op(maju(Z, lw)); print(f"sintetis {nama}; latih seluruh peta")
            for p in (1, 2, 3, 4):
                o, w = itresc(g, Z, m, cov, p); e = [rm(v, m) for v in o.values()]; print(f"  orde {p}: RMSE iterasi {ITS} = " + " ".join("%.2f" % x for x in e), "| kontras 1/4/8 km: %.0f %.0f %.0f (benar %.0f %.0f %.0f)" % (*w[[1, 7, 15]], *-lw[[1, 7, 15]]))
                if p == 1 and nama[0] == "s": assert abs(w[0]-400) < 60 and e[2] < e[0]
            for L, sd in ((0, 0), (30, 8)):   # Kendeng disisihkan, tanpa dan dengan gangguan acak
                a = []
                for i in range(1 if not sd else 20):
                    n_ = gaussian_filter(rng.standard_normal(LO.shape), 30/D, mode="wrap") if sd else 0*LO; gg = g+op(n_/max(n_[m].std(), 1e-9)*sd); fr = LA < -7.3; o, w = itresc(gg, Z, m & ~fr, cov & ~fr, 1); a.append([f_(v) for v in o.values() for f_ in (lambda v: rm(v, m & fr), lambda v: np.mean((v-Z)[m & fr]))])
                a = np.median(np.array(a), 0); print(f"  Kendeng disisihkan, orde 1, gangguan {sd} mGal: " + " ".join("it%d %.2f/%+.1f" % (i, a[2*j], a[2*j+1]) for j, i in enumerate(ITS)))
        sys.exit()
    if SINT:
        print("utara, galat seismik km, gangguan mGal (kontras benar Kendeng 400) | median: kontras dari gravitasi, ITRESC | RMSE/bias inversi kontras gravitasi, inversi kontras ITRESC, regresi | ITRESC lebih baik dari kecocokan gravitasi")
        with ProcessPoolExecutor(4) as ex:
            for sk in ((400, 0., 0.), (400, 0., 8.), (400, .7, 8.), (400, 1., 8.), (300, 0., 8.), (300, .7, 8.)):
                a = np.array(list(ex.map(sintetis, [(*sk, i) for i in range(20 if sk[1]+sk[2] else 1)]))); q = np.median(a, 0)
                print(sk, "| %.0f %.0f | %.2f/%+.1f %.2f/%+.1f %.2f/%+.1f |" % tuple(q), "%.0f%%" % (100*np.mean(a[:, 4] < a[:, 2])), flush=True)
        sys.exit()
    if SEBAB:
        fr = LA < -7.3; Zp = np.where(fr, 2., Z); tr, far = m & ~fr, cov & ~fr; a_, b_ = (itresc(B, x, tr, far, 1, (0, 5)) for x in (Z, Zp))   # kedalaman Kendeng diganti 2 km palsu
        assert abs(a_[1]-b_[1]).max() < 1e-9 and abs(a_[0][5]-b_[0][5]).max() < 1e-9; print("cek kebocoran lulus | argumen", sys.argv[2:])
        if len(sys.argv) > 2: print("\n".join(map(sebab, KD))); sys.exit()
        with ProcessPoolExecutor(4) as ex: print("\n".join(ex.map(sebab, KD+[(f"bujur blok {b+1}", blk == b) for b in range(5)]))); sys.exit()
    V = len(sys.argv) > 2; J = KD if V else KD+[("utara >-7.3", LA >= -7.3)]+[(f"bujur blok {b+1}", blk == b) for b in range(5)]
    print("argumen", sys.argv[2:], "| RMSE/bias (km) pada iterasi", ITS, "; iterasi 0 = regresi orde itu; UTAMA = orde 1, iterasi 10")
    with ProcessPoolExecutor(2) as ex: R_ = list(ex.map(nilai, J))
    for nama, pa, r, n in R_:
        for p in r: print(f"{nama:14s} orde {p}{' (pilihan AIC)' if p == pa else '':14s}", " ".join("%.2f/%+.1f" % x for x in r[p][:-1]), "| kontras 1/4/8 km: %.0f %.0f %.0f" % tuple(r[p][-1][[1, 7, 15]]))
    if not V:
        n = np.array([x[3] for x in R_[-5:]])
        for p in (1, 2, 3, 4): print(f"gabungan 5 blok bujur, orde {p}:", " ".join("%.2f" % np.sqrt(np.sum(n*np.array([x[2][p][i][0] for x in R_[-5:]])**2)/n.sum()) for i in range(len(ITS))))
