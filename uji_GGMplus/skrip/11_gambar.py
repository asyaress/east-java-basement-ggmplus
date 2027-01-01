"""Gambar final naskah (JPG 600 dpi, Arial, terbaca hitam-putih). Argumen: folder. Metode diambil dari skrip 05, 06, 09; angka Kendeng dihitung ulang dan dicocokkan dengan log."""
import sys, re, numpy as np
base = sys.argv[1]; OUT = f"{base}/../naskah/gambar"
T05 = open(f"{base}/skrip/05_uji_3D.py", encoding="utf8").read()
sys.argv = sys.argv[:2]; exec(T05.split("sd, r, l, c = fit(G, B, m, T)")[0].rsplit("print(f\"tapis", 1)[0])
t9 = open(f"{base}/skrip/09_uji_itresc.py", encoding="utf8").read(); SATU, ITS = law(1, 1e6), (0, 5, 10, 25); exec(t9[t9.index("def aic"):t9.index("def nilai")])
from gaya import *; from scipy.interpolate import RegularGridInterpolator; from matplotlib.patheffects import withStroke; from matplotlib.colors import LightSource; from matplotlib.patches import Patch, Rectangle; from matplotlib.lines import Line2D; from matplotlib.ticker import FuncFormatter, MultipleLocator
T = TR["level"]; asp = 1/np.cos(np.radians(7.1)); LOWS = (("L1", 110.85, -7.40), ("L2", 111.47, -7.48), ("L3", 112.07, -7.59), ("L4", 112.98, -7.58)); LAUT = "#e6eef4"
def simpan(f, n): f.savefig(f"{OUT}/{n}.jpg", dpi=600, pil_kwargs={"quality": 93}); plt.close(f)
NAN = lambda v, w: np.where(w, v, np.nan)
HB = np.load(f"{base}/hasil/bouguer.npz"); hlo, hla, HH = HB["lon"], HB["lat"], HB["H"]; RL = LightSource(315, 40).hillshade(np.nan_to_num(HH), vert_exag=5, dx=220, dy=220)
LAH = RegularGridInterpolator((lat, lon), land.astype(float), bounds_error=False, fill_value=0)(np.stack(np.meshgrid(hla, hlo, indexing="ij"), -1)) > .5
def dasar(a, kuat=.35):   # laut, relief GGMplus, garis pantai, skala
    a.set_facecolor(LAUT); g = np.clip(.93+kuat*(RL-RL[LAH].mean()), .35, 1); im = np.dstack([g, g, g*.985, LAH.astype(float)]); a.imshow(im, extent=(hlo[0], hlo[-1], hla[0], hla[-1]), origin="lower", interpolation="antialiased", zorder=0)
    a.contour(LO, LA, land, [.5], colors="#5b6b78", linewidths=.5, zorder=3); a.set(aspect=asp, xlim=(110.5, 113.2), ylim=(-7.95, -6.3))
    a.xaxis.set_major_locator(MultipleLocator(.5)); a.yaxis.set_major_locator(MultipleLocator(.4)); a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.1f}° E")); a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{-v:.1f}° S"))
def skala(a, x, y, km=50):
    d = km/(111.32*np.cos(np.radians(7.1))); a.plot([x, x+d], [y, y], color=INK, lw=1.6, solid_capstyle="butt", zorder=6); a.text(x+d/2, y+.025, f"{km} km", ha="center", va="bottom", fontsize=6.5, zorder=6)
def batang(q, ax, lab, **k): c = plt.colorbar(q, ax=ax, shrink=.86, aspect=24, pad=.015, label=lab, **k); c.outline.set_linewidth(.4); c.ax.tick_params(labelsize=7, width=.5, size=2); return c
def peta(a, v, lv, cm, lab, garis, h, title, fmt="%g"):
    dasar(a); q = a.contourf(LO, LA, v, lv, cmap=cm, extend="both", zorder=1); q.set_edgecolor("face"); q.set_linewidth(.1); c = a.contour(LO, LA, v, garis, colors=INK, linewidths=.4, alpha=.75, zorder=2, negative_linestyles="solid")
    for t_ in a.clabel(c, fmt=fmt, fontsize=5.8, inline_spacing=2): t_.set_alpha(1)
    batang(q, a, lab); judul(a, h, title)
def garistepi(a, w, **k): a.contour(LO, LA, w, [.5], **{"colors": "k", "linewidths": .9, "zorder": 4, **k})
HALO = [withStroke(linewidth=1.8, foreground="w")]

# 1 lokasi
f, a = plt.subplots(figsize=(16*CM, 11.6*CM), layout="constrained"); dasar(a, .75); a.set_ylim(-8, -6.18); S_ = m & (LA < -7.3)
for w, co in ((m & ~S_, WARNA["c"]), (S_, WARNA["a"])): a.contourf(LO, LA, w, [.5, 1.5], colors=[co], alpha=.34, zorder=1)
garistepi(a, m, colors="#123a6b", linewidths=.8); a.plot([110.5, 113.2], [-7.3, -7.3], color=POT, ls=(0, (5, 2)), lw=1, zorder=4); a.text(110.53, -7.285, "7.3° S", color=POT, fontsize=7, va="bottom", path_effects=HALO)
for e in edge: a.plot([e, e], [-7.74, -6.6], color=INK, ls=(0, (1, 2)), lw=.8, zorder=4)
for b_, x in enumerate((np.r_[110.6, edge]+np.r_[edge, 113.2])/2): a.text(x, -6.57, f"B{b_+1}", ha="center", fontsize=7.5, weight="bold", color=ABU, path_effects=HALO, zorder=6)
for n_, x, y in LOWS: a.plot(x, y, "v", color=INK, ms=5.5, mec="w", mew=.6, zorder=6); a.text(x+.035*(1 if n_ != "L4" else -1), y+.03, n_, fontsize=7.5, weight="bold", ha="left" if n_ != "L4" else "right", path_effects=HALO, zorder=6)
for n_, (x, y) in {"Purwodadi": (110.91, -7.09), "Cepu": (111.59, -7.15), "Bojonegoro": (111.88, -7.15), "Lamongan": (112.42, -7.12), "Rembang": (111.34, -6.71), "Pati": (111.04, -6.75), "Surabaya": (112.74, -7.25)}.items(): a.plot(x, y, "o", color="w", mec=INK, mew=.7, ms=3, zorder=6); a.text(x+.025, y+.018, n_, fontsize=6.3, path_effects=HALO, zorder=6)
for n_, x, y in (("Muria", 110.88, -6.62), ("Lawu", 111.19, -7.63), ("Wilis", 111.76, -7.81), ("Arjuno-Welirang", 112.58, -7.76)):
    w = (abs(hlo-x) < .08, abs(hla-y) < .08); z_ = HH[np.ix_(w[1], w[0])]; i, j = np.unravel_index(np.nanargmax(z_), z_.shape); x, y = hlo[w[0]][j], hla[w[1]][i]; print("puncak", n_, round(x, 2), round(y, 2), int(np.nanmax(z_))); a.plot(x, y, "^", color="0.2", ms=5, mec="w", mew=.5, zorder=5); a.text(x, y-.04, n_, fontsize=6.3, style="italic", ha="center", va="top", path_effects=HALO, zorder=6)
a.text(111.62, -6.42, "Java Sea", style="italic", color="#4a6a85", ha="center"); a.text(112.96, -7.42, "Madura\nStrait", style="italic", color="#4a6a85", fontsize=6, ha="center", va="center", zorder=6); skala(a, 110.56, -7.95)
a.annotate("", (110.6, -6.24), (110.6, -6.38), arrowprops=dict(arrowstyle="-|>", lw=1, color=INK, shrinkA=0, shrinkB=0)); a.text(110.6, -6.4, "N", ha="center", va="top", fontsize=8, weight="bold")
b = a.inset_axes([.625, .815, .37, .18]); p_ = np.load(f"{base}/hasil/pantai_jawa.npz"); b.set_facecolor("w")
for s_ in np.split(p_["xy"], np.cumsum(p_["n"])[:-1]): b.fill(*s_.T, fc="0.78", ec="0.45", lw=.3)
b.add_patch(Rectangle((110.5, -8), 2.7, 1.7, fc=POT, alpha=.25, ec="none")); b.add_patch(Rectangle((110.5, -8), 2.7, 1.7, fc="none", ec=POT, lw=.9)); b.set(xlim=(104.9, 116.2), ylim=(-9.1, -5.3), xticks=[], yticks=[], aspect=asp, anchor="NE"); b.text(108.1, -7.1, "Java", fontsize=6.5, ha="center", va="center", style="italic"); 
f.legend(handles=[Patch(fc=WARNA["c"], alpha=.4, label="Test cells north of 7.3° S"), Patch(fc=WARNA["a"], alpha=.4, label="Withheld Kendeng zone"), Line2D([], [], color=INK, ls=(0, (1, 2)), lw=.8, label="Block limits"), Line2D([], [], ls="", marker="v", color=INK, ms=5, label="Gravity lows"), Line2D([], [], ls="", marker="^", color="0.25", ms=4, label="Volcanoes"), Line2D([], [], ls="", marker="o", mfc="w", mec=INK, ms=3.5, label="Towns")], loc="outside lower center", ncol=6, columnspacing=1.1, handletextpad=.5, fontsize=6.8); simpan(f, "Figure_1")

# 3 data
DU = dict(figsize=(13.5*CM, 16*CM), sharex=True, layout="constrained")
f, ax = plt.subplots(2, 1, **DU)
peta(ax[0], NAN(Z, cov & land & (LA < -6.5)), np.arange(1, 9.1, .5), DALAM, "Depth (km)", [2, 4, 6, 8], "a", "Seismic basement depth"); peta(ax[1], NAN(B, land), np.arange(-50, 101, 10), GRAV, "Bouguer disturbance (mGal)", [-40, -20, 0, 20, 40, 60, 80], "b", "Complete Bouguer disturbance, GGMplus")
garistepi(ax[1], m, colors="w", linewidths=1.1); skala(ax[0], 110.58, -7.88); simpan(f, "Figure_3")

# 4 model maju
sd, r, l, c = fit(G, B, m, T); p = np.tensordot(law(r, l), G, 1)+(T@c).reshape(LO.shape); assert r == 350 and abs(sd-10.4) < .05
f, ax = plt.subplots(2, 1, **DU)
peta(ax[0], NAN(p, m), np.arange(-50, 101, 10), GRAV, "Bouguer disturbance (mGal)", [-20, 0, 20, 40, 60], "a", "Calculated from the seismic basement"); peta(ax[1], NAN(B-p, m), np.arange(-30, 31, 5), SELISIH, "Residual (mGal)", [-20, -10, 0, 10, 20], "b", "Observed minus calculated")
skala(ax[0], 110.58, -7.88); simpan(f, "Figure_4")

# 5 sebaran
S = m & (LA < -7.3); U_ = m & ~S; wa, wn = np.polyfit(B[m], Z[m], 1), np.polyfit(B[U_], Z[U_], 1); x = np.array([-42, 60]); assert abs(wa[1]-6.09) < .006 and abs(wa[0]+.0669) < 6e-5
f, a = plt.subplots(figsize=(11.5*CM, 9*CM), layout="constrained"); a.grid(color="0.92", lw=.5); a.set_axisbelow(True)
a.plot(B[U_][::2], Z[U_][::2], "o", ms=2.3, color=WARNA["c"], alpha=.32, mew=0); a.plot(B[S][::2], Z[S][::2], "^", ms=2.7, color=WARNA["a"], alpha=.55, mew=0)
a.plot(x, np.polyval(wa, x), "-", color=INK, lw=1.7, label="Regression, all cells"); a.plot(x, np.polyval(wn, x), ls=(0, (4, 1.6)), color=INK, lw=1.2, label="Regression, northern cells only")
h_ = [Line2D([], [], ls="", marker="o", color=WARNA["c"], alpha=.7, ms=4, label="North of 7.3° S"), Line2D([], [], ls="", marker="^", color=WARNA["a"], ms=4.5, label="Kendeng (south of 7.3° S)")]+a.get_legend_handles_labels()[0]
a.set(xlabel="Complete Bouguer disturbance (mGal)", ylabel="Seismic basement depth (km)", ylim=(9.6, 0), xlim=(-45, 62)); a.spines[["top", "right"]].set_visible(False); a.legend(handles=h_, loc="lower right", frameon=True, framealpha=.9, edgecolor="none"); simpan(f, "Figure_5")
print("regresi utara: %.2f %+.4f; n Kendeng %d, utara %d" % (wn[1], wn[0], S.sum(), U_.sum()))

# 6 Kendeng disisihkan: dihitung ulang
fr = LA < -7.3; te, tr, far = m & fr, m & ~fr, cov & ~fr; K = isi(tr, far); GK = np.array([op(g) for g in layers(K)]); rc = itresc(B, Z, tr, far, 1, (0,))[1][0]; V = {}
for n_, r in (("a", 250), ("b", 300), ("c", rc)):
    c = np.array([np.mean((B-np.tensordot(law(r, 1e3), GK, 1))[tr])]); V[n_] = invertz(np.where(fr, Z[tr].mean(), K), fr, B, r, 1e3, c, s, T, 25, 4.)
V["reg"] = np.polyval(np.polyfit(B[tr], Z[tr], 1), B); e = {k_: rm(v, te) for k_, v in V.items()}; print("Kendeng", {k_: round(v, 2) for k_, v in e.items()}, "kontras c %.0f" % rc)
for k_, v in (("a", 2.58), ("b", 2.02), ("c", 1.00), ("reg", 1.04)): assert abs(e[k_]-v) < .006, k_
f, ax = plt.subplots(2, 1, figsize=(16*CM, 15*CM), height_ratios=(1.1, 1), layout="constrained"); i = abs(lon-112.1).argmin(); w = land[:, i] & (lat > -7.69) & (lat < -6.75); y = lat[w]; kn = m[w, i]
a = ax[0]; a.axvspan(-7.72, -7.3, color="0.955", lw=0); a.grid(axis="y", color="0.9", lw=.5); a.set_axisbelow(True); a.plot(y, np.where(kn, Z[w, i], np.nan), "-", color="0.55", lw=3.6, solid_capstyle="round"); s_ = y < -7.3; a.text(-7.05, 4.75, "Seismic", color=ABU, weight="bold", ha="left")
for k_, st, lb in (("a", "-", "Inversion (a) gravity-fitted, 250 kg/m³"), ("b", (0, (5, 1.5)), "Inversion (b) depth-fitted, 300 kg/m³"), ("c", "-", "Inversion (c) relation-derived, 437 kg/m³"), ("reg", (0, (1.2, 1.2)), "Regression")): a.plot(y[s_], V[k_][w, i][s_], ls=st, color=WARNA[k_], lw=1.7, label=lb)
a.axvline(-7.3, color=POT, lw=1, ls=(0, (5, 2))); a.text(-7.31, 1.15, "withheld", ha="right", fontsize=7.5, style="italic"); a.text(-7.29, 1.15, "calibration", fontsize=7.5, style="italic"); a.set(ylim=(11.6, .5), xlim=(-7.7, -6.75), ylabel="Depth (km)"); a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{-v:.1f}° S")); a.spines[["top", "right"]].set_visible(False); judul(a, "a", "Section at 112.1° E, Kendeng zone withheld"); a.legend(loc="lower right", bbox_to_anchor=(1, .03))
a = ax[1]; L = ["Inversion (a) gravity-fitted", "Inversion (b) depth-fitted", "Inversion (c) relation-derived", "Regression", "Full ITRESC", "Latitude", "Nearest seismic depth"]; X1, X2 = [2.58, 2.02, 1.00, 1.04, 1.45, 1.65, 2.4], [1.13, 1.10, 1.07, 1.13, 1.25, 1.35, 1.26]
for n_, (v1, v2) in enumerate(zip(X1, X2)):
    a.plot([v1, v2], [n_, n_], color="0.8", lw=2.2, zorder=1, solid_capstyle="round"); a.plot(v2, n_, "o", mfc="w", mec=INK, mew=1, ms=6.5, zorder=2); a.plot(v1, n_, "o", color=POT, ms=7, mec="w", mew=.6, zorder=3); s1 = 1 if v1 > v2 else -1
    a.text(v1+s1*.045, n_, ("%.1f" if v1 == 2.4 else "%.2f") % v1, ha="left" if s1 > 0 else "right", va="center", fontsize=7.2, weight="bold"); a.text(v2-s1*.045, n_, "%.2f" % v2, ha="right" if s1 > 0 else "left", va="center", fontsize=7.2, color=ABU)
a.set_yticks(range(7), L); a.set(xlabel="RMSE (km)", xlim=(.7, 2.85), ylim=(6.6, -.6)); a.grid(axis="x", color="0.92", lw=.5); a.set_axisbelow(True); a.tick_params(axis="y", length=0); a.spines[["top", "right", "left"]].set_visible(False); judul(a, "b", "Error of each method")
a.legend(handles=[Line2D([], [], ls="", marker="o", color=POT, ms=6, label="Kendeng zone withheld (extrapolation)"), Line2D([], [], ls="", marker="o", mfc="w", mec=INK, ms=6, label="Five longitudinal blocks, pooled")], loc="center right", bbox_to_anchor=(1, .56)); simpan(f, "Figure_6")

# 7 peta prediksi dan galat uji silang regresi
P_ = np.polyval(wa, B); E_ = np.full(LO.shape, np.nan)
for b_ in range(5): v_ = m & (blk == b_); w_ = np.polyfit(B[m & (blk != b_)], Z[m & (blk != b_)], 1); E_[v_] = (np.polyval(w_, B)-Z)[v_]
assert abs(np.sqrt(np.mean(E_[m]**2))-1.13) < .006; luar = land & ((B < B[m].min()) | (B > B[m].max())); batas = land & (LA > -7.75)
f, ax = plt.subplots(2, 1, **DU)
peta(ax[0], NAN(P_, batas & (B <= B[m].max())), np.arange(1, 10.1, .5), DALAM, "Depth (km)", [2, 4, 6, 8], "a", "Basement depth predicted by regression"); q_ = ax[0].contourf(LO, LA, np.where(luar & batas, 1., 0.), [.5, 1.5], colors="none", hatches=["////"], zorder=2); q_.set_edgecolor("0.75"); garistepi(ax[0], m, colors="w", linewidths=1.1)
for n_, x, y in LOWS: ax[0].plot(x, y, "v", color="w", ms=5.5, mec=INK, mew=.6, zorder=6); ax[0].text(x+(.035 if n_ != "L4" else -.035), y+.03, n_, color="w", weight="bold", fontsize=7.5, ha="left" if n_ != "L4" else "right", zorder=6, path_effects=[withStroke(linewidth=1.5, foreground=INK)])
peta(ax[1], E_, np.arange(-3, 3.1, .5), "RdBu", "Error (km)", [-2, -1, 1, 2], "b", "Cross-validated error (predicted minus seismic)"); skala(ax[1], 110.58, -7.88); simpan(f, "Figure_9")
print("rendahan", [(n_, round(float(P_[abs(lat-y).argmin(), abs(lon-x).argmin()]), 1)) for n_, x, y in LOWS])

# 8 Wyoming
t = open(f"{base}/hasil/log_J_wyoming.txt", encoding="utf8").read().split("gravitasi asli")[1]; D_ = {}
for n_ in ("Bighorn", "Wind River", "Powder River", "Green River"): D_[n_] = [float(v) for v in re.findall(r"(\d\.\d\d)/", next(z for z in t.splitlines() if z.startswith(n_)))]
D_["Pooled"] = [float(v) for v in re.findall(r"\d\.\d\d", next(z for z in t.splitlines() if z.startswith("gabungan")))]; assert all(len(v) == 6 for v in D_.values())
w = np.load(f"{base}/hasil/wyoming_kedalaman.npz"); KOT = {"Bighorn": (-109.2, -107.3, 43.7, 44.8), "Wind River": (-109.2, -106.9, 42.6, 43.5), "Powder River": (-106.8, -104.1, 42.8, 44.8), "Green River": (-110.4, -107.0, 41.1, 42.5)}
f = plt.figure(figsize=(16*CM, 18.5*CM), layout="constrained"); atas, bawah = f.subfigures(2, 1, height_ratios=(1.75, 1)); a = atas.subplots(); q = a.contourf(w["LO"], w["LA"], w["Z"], np.arange(0, 13.1, .5), cmap=DALAM, extend="max"); q.set_edgecolor("face"); q.set_linewidth(.1); batang(q, a, "Basement depth (km)", ticks=range(0, 13, 2)); c = a.contour(w["LO"], w["LA"], w["Z"], [2, 4, 6, 8, 10], colors=INK, linewidths=.3, alpha=.6)
for n_, (x0, x1, y0, y1) in KOT.items(): a.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, fc="none", ec="w", lw=2.6)); a.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, fc="none", ec=POT, lw=1.3)); a.text(x0+.06, y1-.06, n_, fontsize=7.8, weight="bold", va="top", path_effects=HALO)
d_ = 100/(111.32*np.cos(np.radians(43))); a.plot([-105.5, -105.5+d_], [41.12]*2, color=INK, lw=1.8, solid_capstyle="butt"); a.text(-105.5+d_/2, 41.15, "100 km", ha="center", va="bottom", fontsize=6.8, path_effects=HALO)
a.set(aspect=1.37, xlim=(-111.1, -104.0), ylim=(40.95, 45.05)); a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{-v:.0f}° W")); a.yaxis.set_major_locator(MultipleLocator(1)); a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}° N")); judul(a, "a", "Basement depth below ground and test basins, Wyoming")
ax = bawah.subplots(1, 5, sharey=True, sharex=True); LB = ("Inversion (a) gravity-fitted", "Inversion (b) depth-fitted", "Inversion (c) relation-derived", "Regression", "Full ITRESC", "Calibration mean"); CO = (WARNA["a"], WARNA["b"], WARNA["c"], INK, "0.5", "0.5")
for a, (n_, v) in zip(ax, D_.items()):
    if n_ == "Pooled": a.set_facecolor("0.955")
    a.hlines(range(6), 0, v, color=CO, lw=1.8); [a.plot(x_, j, "o", ms=5.5, color=CO[j], mfc="w" if j == 5 else CO[j], mew=1.2) for j, x_ in enumerate(v)]; [a.text(x_+.34, j, f"{x_:.2f}", va="center", fontsize=6.8) for j, x_ in enumerate(v)]
    a.set_title(n_, fontsize=7.8, weight="bold", loc="left"); a.set(xlim=(0, 4.6), ylim=(5.6, -.6), xticks=range(5)); a.set_yticks(range(6), LB); a.tick_params(axis="y", length=0); a.grid(axis="x", color="0.9", lw=.5); a.set_axisbelow(True); a.spines[["top", "right"]].set_visible(False)
bawah.supxlabel("RMSE (km)", fontsize=8); bawah.suptitle("$\\bf{(b)}$ Error in each withheld basin", x=.01, ha="left", fontsize=8.5); simpan(f, "Figure_8")

# bahan gambar 3D (skrip 13)
hh = low(np.nan_to_num(HH), np.isfinite(HH), 3)[::n, ::n]
np.savez_compressed(f"{base}/hasil/bahan_3D.npz", lon=lon, lat=lat, Z=Z, B=B, H=itp(hh), P=P_, m=m, land=land, te=te, luar=luar, Bmax=B[m].max(), **{f"V_{k}": v for k, v in V.items()}, persen=np.percentile(E_[m], [5, 95])); print("selesai")
