"""(A) kurva observasi GRV lama (didigitasi kasar dari gambar) vs GGMplus; (B) ensemble kedalaman basement 2D."""
import numpy as np, sys
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.ndimage import gaussian_filter
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
base = sys.argv[1]; d = np.load(f"{base}/hasil/bouguer.npz"); lon, lat, BD = d["lon"], d["lat"], d["BD"]
f = RGI((lat, lon), BD, bounds_error=False, fill_value=np.nan); KM = 110.6
ok = np.isfinite(BD); sm = gaussian_filter(np.where(ok, BD, 0), (20.3, 20.5))/np.maximum(gaussian_filter(ok*1., (20.3, 20.5)), .01)
w = ok & (lat[:, None] > -7.5) & (lat[:, None] < -6.8) & (lon > 110.8) & (lon < 112.6)
print("RMS komponen pendek (sisa penghalusan sigma 4,5 km): %.1f mGal; SD total %.1f" % ((BD-sm)[w].std(), BD[w].std()))

old = {  # nama: (panjang km, lon peta lama, y0 px, mGal di y0, mGal/px, y piksel lingkaran, selatan->utara)
 "GRV1": (97.7, 111.00, 172, 12, .889, [219,226,230,233,234,231,209,192,171,151,129,125,125,134,147,160,165,165,162,159,157,154,152]),
 "GRV2": (84.0, 111.61, 180, 10, .714, [254,252,247,235,219,205,186,170,163,161,160,158,158,155,154,165,153,151,147,142]),
 "GRV3": (75.0, 111.78, 180, 18, .571, [236,233,219,205,195,200,205,189,172,163,157,152,152,154,154,154,168,170,168,169,172,175,178,177,175,173,171,169,166,160,152,144,137,134,137]),
 "GRV4": (62.0, 112.22, 200, 10, .645, [265,257,246,222,189,155,152,172,191,197,201,200,186,170,145])}
fig, ax = plt.subplots(1, 4, figsize=(18, 4), squeeze=False)
print("\n(A) profil lama vs GGMplus (bujur digeser maks 0,15 der; ujung selatan dan level bebas)")
for i, (n, (L, x0, y0, g0, sc, px)) in enumerate(old.items()):
    g = g0+(y0-np.array(px))*sc; s = np.linspace(0, L, len(g)); best = None
    X, S0 = (v.ravel() for v in np.meshgrid(np.arange(x0-.15, x0+.151, .01), np.arange(-7.85, -7.2, .01)))
    P = f(np.stack([S0[:, None]+s/KM, np.repeat(X[:, None], len(s), 1)], -1)); E = P-g; rm = E.std(1)
    if np.isfinite(rm).any():
        j = np.nanargmin(rm); best = (rm[j], X[j], S0[j], E[j].mean(), np.corrcoef(P[j], g)[0, 1], P[j])
    if best is None: print(n, "tidak muat di darat"); continue
    print(f"{n}: RMS {best[0]:.1f} mGal (rentang {np.ptp(g):.0f}), r={best[4]:.2f}, lon {best[1]:.2f}, lintang selatan {best[2]:.2f}, beda level {best[3]:+.0f}")
    A = ax[0, i]; A.plot(s, g, "ko", ms=4, label="GRV lama (digitasi)"); A.plot(s, best[5]-best[3], "r-", label="GGMplus (level disamakan)")
    A.set(title=f"{n}: r={best[4]:.2f}, RMS {best[0]:.1f} mGal", xlabel="km dari selatan", ylabel="mGal"); A.legend(fontsize=8)

fig.tight_layout(); fig.savefig(f"{base}/hasil/uji_A_profil_lama.png", dpi=110)
