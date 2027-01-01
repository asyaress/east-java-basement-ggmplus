"""Pemeriksaan sesudah hasil terlihat: berapa sel uji yang menabrak batas kedalaman inversi (Jawa 11 km, Wyoming 14 km), dan berapa RMSE bila batasnya dinaikkan. Argumen: folder jawa | wyoming.
Keputusan uji tidak diubah; RMSE dengan batas semula harus sama dengan log."""
import sys, re, numpy as np
base, MODE = sys.argv[1], sys.argv[2]; rd = lambda f: open(f"{base}/skrip/{f}", encoding="utf8").read()
def hitung(nama, fr, te, lama, kontras, cek):
    tr, far = m & ~fr, cov & ~fr; K = isi(tr, far); src = rd("05_uji_3D.py"); src = src[src.index("def invertz"):src.index('print("cakupan')]
    for n_, r, ck in zip("abc", kontras, cek):
        r = itresc(B, Z, tr, far, 1, (0,))[1][0] if n_ == "c" else r; c = np.array([np.mean((B-op(maju(K, law(r, 1e3))))[tr])]); o = []
        for bts in (lama, lama+4, lama+8):
            g = dict(globals()); exec(src.replace("np.minimum(z, 8)", "np.minimum(z, 8)").replace(", .1, 11)", f", .1, {bts})"), g)
            v = g["invertz"](np.where(fr, Z[tr].mean(), K), fr, B, r, 1e3, c, s, TR["level"], 25, 4.); o.append("batas %d: %.2f/%+.1f, %.0f%% sel >= batas-0,2" % (bts, rm(v, te), np.mean((v-Z)[te]), 100*np.mean(v[te] >= bts-.2)))
            if bts == lama: assert abs(rm(v, te)-ck) < .006, (nama, n_, rm(v, te), ck)
        print(f"{nama:13s} ({n_}) {r:.0f} |", " | ".join(o), flush=True)
t9 = rd("09_uji_itresc.py")
if MODE == "jawa":
    a_ = sys.argv; sys.argv = a_[:2]; exec(rd("05_uji_3D.py").split("sd, r, l, c = fit(G, B, m, T)")[0].rsplit("print(f\"tapis", 1)[0]); NZ0 = NZ
    exec("tt = np.arange(38)[:, None, None]*DZ; NZ = 38; EK = (np.exp(-k*(tt+DZ/2))*C*DZ).astype(np.float32); zc = (np.arange(NZ)+.5)*DZ")   # lapisan ditambah agar model di bawah 11 km tetap dihitung
    SATU = law(1, 1e6); ITS = (0, 10); exec(t9[t9.index("def aic"):t9.index("def nilai")]); fr = LA < -7.3; te = m & fr
    print("kedalaman seismik di Kendeng: maks %.2f km, %.0f%% sel >= 8,5 km" % (Z[te].max(), 100*np.mean(Z[te] >= 8.5))); hitung("Kendeng", fr, te, 11, (250, 300, 0), (2.58, 2.02, 1.00))
else:
    sys.argv = [sys.argv[0], base, "x"]; exec(rd("10_uji_wyoming.py").split('if __name__ == "__main__":')[0])
    tt = np.arange(44)[:, None, None]*DZ; NZ = 44; EK = (np.exp(-k*(tt+DZ/2))*C*DZ).astype(np.float32); zc = (np.arange(NZ)+.5)*DZ; SATU = law(1, 1e6)
    B = op(np.where(land, np.load(f"{base}/hasil/wyoming_bouguer.npz")["B0"], 0)); ks = {"Bighorn": (350, 600, 0), "Wind River": (350, 600, 0), "Powder River": (250, 400, 0), "Green River": (300, 800, 0)}; ck = {"Bighorn": (1.54, 1.39, 1.40), "Wind River": (1.69, 1.79, 1.84), "Powder River": (3.17, 2.48, 2.21), "Green River": (2.74, 1.92, 2.26)}
    for n in FR: hitung(n, FR[n], m & KOT[n], 14, ks[n], ck[n])
