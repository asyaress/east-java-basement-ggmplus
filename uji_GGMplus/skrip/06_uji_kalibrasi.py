"""Uji ekstrapolasi ke Kendeng: regresi lawan inversi yang densitasnya dikalibrasi terhadap KEDALAMAN (bukan gravitasi) di wilayah latih.
Argumen sama dengan skrip 05. Bila ada argumen selain folder: hanya uji Kendeng pada tiga batas lintang."""
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
base = sys.argv[1]
exec(open(f"{base}/skrip/05_uji_3D.py", encoding="utf8").read().split("sd, r, l, c = fit(G, B, m, T)")[0].rsplit("print(f\"tapis", 1)[0])
T = TR["level"]; RS = (150, 200, 250, 300, 350, 400, 500, 600, 800)
def job(a):
    name, fr = a; te, tr = m & fr, m & ~fr; rows = []; K = isi(tr, cov & ~fr); G = np.array([op(g) for g in layers(K)])   # tanpa kedalaman wilayah uji
    for r in RS:
        p = np.tensordot(law(r, 1e3), G, 1); c = np.array([np.mean((B-p)[tr])]); mis = (B-p)[tr].std()
        zi = invertz(np.where(tr, Z[tr].mean(), K), tr, B, r, 1e3, c, s, T, 25, 4.); e = rm(zi, tr); rows.append((r, mis, e))
    rz = min(rows, key=lambda t: t[2])[0]; rg = min(rows, key=lambda t: t[1])[0]; out = [name, rg, rz]
    for r in (rg, rz):
        p = np.tensordot(law(r, 1e3), G, 1); c = np.array([np.mean((B-p)[tr])])
        zi = invertz(np.where(fr, Z[tr].mean(), K), fr, B, r, 1e3, c, s, T, 25, 4.); out += [rm(zi, te), np.mean((zi-Z)[te])]
    w = np.polyfit(B[tr], Z[tr], 1); z = np.polyval(w, B); return out+[rm(z, te), np.mean((z-Z)[te]), te.sum()]
if __name__ == "__main__":
    J = [("Kendeng (<-7,3)", LA < -7.3), ("utara (>-7,3)", LA >= -7.3)]+[(f"bujur blok {b+1}", blk == b) for b in range(5)]
    V = len(sys.argv) > 2
    if V: J = [(f"Kendeng <{c_}", LA < c_) for c_ in (-7.2, -7.3, -7.4)]; print("argumen", sys.argv[2:])
    print("blok | densitas dari gravitasi: r0, RMSE, bias | densitas dari kedalaman: r0, RMSE, bias | regresi: RMSE, bias")
    with ProcessPoolExecutor(3 if V else 4) as ex: R_ = list(ex.map(job, J))
    for o in R_: print("%-16s | %d %.2f %+.1f | %d %.2f %+.1f | %.2f %+.1f" % (o[0], o[1], o[3], o[4], o[2], o[5], o[6], o[7], o[8]))
    if V: sys.exit()
    L = R_[2:]; n = np.array([o[9] for o in L]); g = lambda i: np.sqrt(np.sum(n*np.array([o[i] for o in L])**2)/n.sum())
    print("gabungan 5 blok bujur: %.2f | %.2f | %.2f" % (g(3), g(5), g(7)))
    print("\nregresi, Kendeng disisihkan: batas lintang x tapis -> RMSE/bias (pembanding lintang saja)")
    for cut in (-7.2, -7.3, -7.4):
        o = []
        for sk in (1.5, 4., 8.):
            b_ = low(B0, land, sk/D); te, tr = m & (LA < cut), m & (LA >= cut); w = np.polyfit(b_[tr], Z[tr], 1); z = np.polyval(w, b_); o.append("%.2f/%+.1f" % (rm(z, te), np.mean((z-Z)[te])))
        w = np.polyfit(LA[tr], Z[tr], 1); print(cut, o, "lintang %.2f" % rm(np.polyval(w, LA), te), "n", te.sum())
