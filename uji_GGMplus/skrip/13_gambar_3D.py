"Gambar 3D naskah: Figure_2 (skema), 7 (Kendeng), 10 (blok regional + penampang), abstrak grafis. Jalankan SESUDAH 11_gambar.py, dengan Python yang punya PyVista: py -3.13 13_gambar_3D.py <folder uji_GGMplus>"""
import sys, numpy as np, pyvista as pv, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt; sys.path.insert(0, sys.argv[1]+"/skrip"); from gaya import *
from matplotlib.colors import LinearSegmentedColormap; from matplotlib.lines import Line2D; from matplotlib.patches import Patch; from scipy.ndimage import binary_fill_holes, minimum_filter, gaussian_filter, zoom, distance_transform_edt
from vtkmodules.vtkRenderingCore import vtkCoordinate
base = sys.argv[1]; OUT = f"{base}/../naskah/gambar"; Q = np.load(f"{base}/hasil/bahan_3D.npz"); lon, lat, Z, B, H, PR, m, land, te = (Q[k] for k in ("lon", "lat", "Z", "B", "H", "P", "m", "land", "te"))
LO, LA = np.meshgrid(lon, lat); KX, KY = 110.9*np.cos(np.radians(7.1)), 110.6; gx = lambda o: (np.asarray(o)-111.85)*KX; gy = lambda a: (np.asarray(a)+7.1)*KY
LOWS = (("L1", 110.85, -7.40), ("L2", 111.47, -7.48), ("L3", 112.07, -7.59), ("L4", 112.98, -7.58)); CMD = DALAM; DINDING = "#cfc6b8"
TOPO = LinearSegmentedColormap.from_list("t", ["#dfe6cf", "#e9dcb2", "#c9a877", "#9a7a5c", "#f7f5f2"]); mm = binary_fill_holes(m) & land   # lubang kecil di peta seismik diisi nilai terdekat, hanya untuk tampilan
at = lambda A, o, a: float(A[abs(lat-a).argmin(), abs(lon-o).argmin()])

K = 4   # penghalusan grid hanya untuk tampilan; semua angka tetap dihitung dari grid asli 1,5 km
def halus(v, o=3): return zoom(v, [(K*(n-1)+1)/n for n in v.shape], order=o)
LO_, LA_ = np.meshgrid(np.linspace(lon[0], lon[-1], K*(len(lon)-1)+1), np.linspace(lat[0], lat[-1], K*(len(lat)-1)+1))
class Adegan:   # render PyVista; semua tulisan ditaruh Matplotlib lewat proyeksi titik supaya hurufnya Arial dan tajam
    def __init__(s, w, h, ve): s.p = pv.Plotter(off_screen=True, window_size=(w, h)); s.p.set_background("white"); s.ve = ve; s.p.enable_anti_aliasing("ssaa")
    def permukaan(s, v, ok, cmap, clim, z=None, dasar=None, warna=DINDING, kontur=(), **k):
        dk = tuple(distance_transform_edt(~ok, return_distances=False, return_indices=True)); z = halus((-v*s.ve if z is None else z)[dk]); v = halus(v[dk]); ok = halus(gaussian_filter(ok.astype(float), .8), 1) > .5; g = pv.StructuredGrid(gx(LO_), gy(LA_), z); g["v"] = v.ravel(order="F"); g["ok"] = ok.ravel(order="F").astype(float)
        t = g.threshold(.999, scalars="ok", all_scalars=True).extract_surface(algorithm="dataset_surface"); s.p.add_mesh(t, scalars="v", cmap=cmap, clim=clim, smooth_shading=True, show_scalar_bar=False, ambient=.42, diffuse=.68, specular=.12, specular_power=18, **k)
        if len(kontur): s.p.add_mesh(t.contour(list(kontur), scalars="v").translate((0, 0, .25)), color="#1b2a3a", line_width=2.5)
        if dasar is not None:
            X = np.stack([gx(LO_)]*2, 2); Y = np.stack([gy(LA_)]*2, 2); b = pv.StructuredGrid(X, Y, np.stack([z-.15, np.full_like(z, dasar)], 2)); b["ok"] = np.stack([ok]*2, 2).ravel(order="F").astype(float)
            s.p.add_mesh(b.threshold(.999, scalars="ok", all_scalars=True).extract_surface(algorithm="dataset_surface"), color=warna, ambient=.5, diffuse=.55)
    def garis(s, o, a, z, c="black", w=4): s.p.add_mesh(pv.lines_from_points(np.c_[gx(o)*np.ones(len(z)), gy(a)*np.ones(len(z)), z]), color=c, line_width=w)
    def kamera(s, az, el, zoom, fokus=None):
        s.p.enable_parallel_projection(); b = s.p.bounds; f = fokus or ((b[0]+b[1])/2, (b[2]+b[3])/2, (b[4]+b[5])/2); a, e = np.radians(az), np.radians(el)
        s.p.camera_position = [(f[0]+900*np.sin(a)*np.cos(e), f[1]-900*np.cos(a)*np.cos(e), f[2]+900*np.sin(e)), f, (0, 0, 1)]; s.p.camera.parallel_scale = zoom; s.p.renderer.ResetCameraClippingRange()
    def ambil(s): s.im = s.p.screenshot(None, return_img=True); s.h = s.im.shape[0]; return s.im
    def px(s, o, a, z):
        c = vtkCoordinate(); c.SetCoordinateSystemToWorld(); c.SetValue(float(gx(o)), float(gy(a)), float(z)); x, y = c.GetComputedDoubleDisplayValue(s.p.renderer); r = s.im.shape[1]/s.p.window_size[0]; return x*r, s.h-y*r
    def ke(s, ax): ax.imshow(s.im, interpolation="lanczos"); ax.axis("off"); return ax
    def tulis(s, ax, o, a, z, t, dx=0, dy=0, **k): x, y = s.px(o, a, z); ax.annotate(t, (x, y), (dx, dy), textcoords="offset points", **{"ha": "center", "va": "center", "fontsize": 7, **k})

def bar(f, rect, cmap, lim, lab, ori="horizontal", **k):
    a = f.add_axes(rect); c = plt.colorbar(plt.cm.ScalarMappable(plt.Normalize(*lim), cmap), cax=a, orientation=ori, label=lab, **k); c.ax.tick_params(labelsize=7); return c
def simpan(f, n): f.savefig(f"{OUT}/{n}.jpg", dpi=600, pil_kwargs={"quality": 93}); plt.close(f)
def tepi(s, o0, o1, a0, a1, z, **k):
    for o, a in (((o0, o1), (a0, a0)), ((o1, o1), (a0, a1)), ((o0, o1), (a1, a1)), ((o0, o0), (a0, a1))): s.garis(o, a, [z, z], **k)
def sumbuz(s, ax, o, a, ds, **k):
    for d in ds: s.tulis(ax, o, a, -d*s.ve, f"{d:g}", -8, 0, fontsize=6.5, **k)

# ---------- 2 skema: lapisan 3D nyata + alur ----------
ROI = land & (LA > -7.75) & (LA < -6.3); OK2 = ROI & (B <= Q["Bmax"]); S = Adegan(2700, 2120, 2.6); T0, G0, D0 = 146., 72., 0.
S.permukaan(H, ROI, TOPO, (0, 2600), z=T0+H/1000*6)
S.permukaan(B, ROI, GRAV, (-45, 60), z=G0+B*.16, kontur=(-20, 0, 20, 40)); S.permukaan(Z, mm, CMD, (1, 9), z=D0-Z*S.ve, dasar=-11*S.ve, kontur=(4, 6, 8))
bb = (110.55, 113.15)
for z, a0 in ((T0, -7.74), (G0, -7.74), (-11*S.ve, -7.74)): tepi(S, *bb, a0, -6.33, z, c="#888888", w=2)
for o in bb:
    for a in (-7.74, -6.33): S.garis([o, o], [a, a], [-11*S.ve, T0], c="#bbbbbb", w=2)
xs = lon[(lon > 111.84) & (lon < 112.6)]; S.garis(xs, np.full(len(xs), -7.3), np.array([-at(Z, o, -7.3)*S.ve+.8 for o in xs]), c=POT, w=9)
S.kamera(-10, 23, 130); S.ambil(); f = plt.figure(figsize=(16*CM, 21.2*CM)); ax = S.ke(f.add_axes([.0, .508, .84, .47])); f.text(.02, .982, "$\\bf{(a)}$ Data layers, East Java", fontsize=8.5)
for z, t in ((T0+6, "Topography\n(height from\nGGMplus)"), (G0+2, "Complete\nBouguer\ndisturbance"), (-16, "Seismic\nbasement\ndepth")): S.tulis(ax, 113.15, -6.9, z, t, 16, 4, ha="left", fontsize=8, weight="bold", annotation_clip=False)
S.tulis(ax, 111.84, -7.3, -at(Z, 111.84, -7.3)*S.ve, "7.3° S", -16, -3, color=POT, fontsize=7.5, weight="bold"); S.tulis(ax, 112.2, -7.74, -11*S.ve, "withheld Kendeng zone", 0, -8, color=POT, fontsize=7.5); S.tulis(ax, 110.55, -7.74, -11*S.ve, "110.5° E", 26, 4, fontsize=7); S.tulis(ax, 113.15, -7.74, -11*S.ve, "113.2° E", -4, -7, fontsize=7)
bar(f, [.1, .497, .22, .007], GRAV, (-45, 60), "Bouguer (mGal)"); bar(f, [.42, .497, .22, .007], CMD, (1, 9), "Basement depth (km)")
a = f.add_axes([0, 0, 1, .455]); a.axis("off"); a.set(xlim=(0, 160), ylim=(0, 98)); a.text(3.2, 95.5, "$\\bf{(b)}$ Workflow", fontsize=8.5)
def kotak(x, y, w, h, tebal, isi="", fc="w", lw=.8, gaya="-", dy=0):   # judul tebal di atas, keterangan di bawah; hanya hitam, putih, abu-abu
    a.add_patch(plt.Rectangle((x, y), w, h, fc=fc, ec=INK, lw=lw, ls=gaya, zorder=3)); n = isi.count("\n")+1 if isi else 0; c = y+h/2+dy
    a.text(x+w/2, c+1.55*n, tebal, ha="center", va="center", fontsize=7.6, weight="bold", zorder=4)
    if n: a.text(x+w/2, c-1.75, isi, ha="center", va="center", fontsize=7, zorder=4, linespacing=1.25)
def garis(*p, panah=True, **k):
    x, y = zip(*p); k = {"color": INK, "lw": .8, **k}; a.plot(x, y, zorder=2, solid_joinstyle="miter", **k)
    if panah: a.annotate("", p[-1], (p[-1][0]-np.sign(p[-1][0]-p[-2][0])*.1, p[-1][1]-np.sign(p[-1][1]-p[-2][1])*.1), arrowprops=dict(arrowstyle="-|>,head_width=.16,head_length=.36", lw=.8, color=INK, shrinkA=0, shrinkB=0), zorder=5)
for y, h, s_ in ((79, 13, "Data"), (59, 13, "Preparation"), (20.5, 32, "Prediction"), (1, 14, "Evaluation")): a.add_patch(plt.Rectangle((3, y), 6, h, fc="0.86", ec="none")); a.text(6, y+h/2, s_, rotation=90, ha="center", va="center", fontsize=6.6, weight="bold")
kotak(14, 79, 62, 13, "GGMplus gravity field", "disturbance and acceleration\non a 0.002° grid", dy=.3); kotak(84, 79, 62, 13, "Known basement depth", "East Java: seismic map\nWyoming: WSGS surface", dy=.3)
kotak(14, 59, 62, 13, "Complete Bouguer disturbance", "Bouguer and terrain corrections\nGaussian filter, $\\sigma$ = 4 km", dy=.3); kotak(84, 59, 62, 13, "Spatial split", "withhold one block, zone or basin\ncalibrate on the remaining cells", dy=.3)
garis((45, 79), (45, 72)); garis((115, 79), (115, 72))
kotak(14, 20.5, 29, 26, "Regression", "depth = $a$ + $b$ $\\times$ Bouguer"); kotak(117, 20.5, 29, 26, "Baselines", "mean, latitude,\nnearest known depth")
a.add_patch(plt.Rectangle((48, 20.5), 64, 26, fc="0.95", ec=INK, lw=.8, zorder=3)); a.text(80, 43.4, "3D gravity inversion", ha="center", va="center", fontsize=7.6, weight="bold", zorder=4); a.text(80, 39.9, "one density contrast, chosen in three ways", ha="center", va="center", fontsize=7, zorder=4)
for x, h_, s_ in ((50, "(a)", "gravity-fitted\nsmallest\ngravity misfit"), (70.7, "(b)", "depth-fitted\nsmallest\ndepth error"), (91.4, "(c)", "relation-derived\nITRESC\nscaling")):
    a.add_patch(plt.Rectangle((x, 22.3), 18.6, 15, fc="w", ec=INK, lw=.6, zorder=4)); a.text(x+9.3, 35, h_, ha="center", va="center", fontsize=7.4, weight="bold", zorder=5); a.text(x+9.3, 28.4, s_, ha="center", va="center", fontsize=6.7, zorder=5, linespacing=1.25)
garis((45, 59), (45, 52.5), (115, 52.5), (115, 59), panah=False); garis((28.5, 52.5), (131.5, 52.5), panah=False)
for x in (28.5, 80, 131.5): garis((x, 52.5), (x, 46.5)); garis((x, 20.5), (x, 14))
kotak(14, 1, 132, 13, "Predicted minus known depth in the withheld area", "RMSE and bias, compared between methods", lw=1.5)
garis((146, 65.5), (152.5, 65.5), (152.5, 8), (146, 8), ls=(0, (3, 2))); a.text(155.3, 37, "withheld depths, used only for evaluation", rotation=270, ha="center", va="center", fontsize=6.8, style="italic")
simpan(f, "Figure_2")

# ---------- 7 Kendeng: empat blok ----------
DOM = mm & (LO > 111.72) & (LO < 112.72) & (LA < -6.95); MOD = {"Seismic": Z, **{k: np.where(te, Q[f"V_{k}"], Z) for k in "abc"}}
def blok(v, w=1500, h=1000):
    s = Adegan(w, h, 3.); s.permukaan(v, DOM, CMD, (2, 11), dasar=-12*s.ve, kontur=(4, 6, 8, 10)); g = lon[(lon > 111.86) & (lon < 112.6)]
    s.garis(g, np.full(len(g), -7.3), np.array([-at(v, o, -7.3)*s.ve+.9 for o in g]), c=POT, w=9); tepi(s, 111.72, 112.72, -7.72, -6.95, -12*s.ve, c="#888888", w=2)
    for z in (0, -12): s.garis([111.72, 111.72], [-6.95, -7.72], [z*s.ve]*2, c="#888888", w=2)
    for o, a in ((111.72, -7.72), (111.72, -6.95)): s.garis([o, o], [a, a], [-12*s.ve, 0], c="#888888", w=2)
    s.kamera(-25, 32, 49, (float(gx(112.2)), float(gy(-7.33)), -20.)); s.ambil(); return s
g_ = lon[(lon > 111.86) & (lon < 112.6)]; SC = {k: blok(v) for k, v in MOD.items()}
f = plt.figure(figsize=(16*CM, 13*CM)); ttl = {"Seismic": "$\\bf{(a)}$ Seismic basement", "a": "$\\bf{(b)}$ Inversion (a), gravity-fitted: RMSE 2.58 km", "b": "$\\bf{(c)}$ Inversion (b), depth-fitted: RMSE 2.02 km", "c": "$\\bf{(d)}$ Inversion (c), relation-derived: RMSE 1.00 km"}
for i, (k, s) in enumerate(SC.items()):
    ax = s.ke(f.add_axes([.0+.5*(i % 2), .555-.455*(i//2), .5, .42])); ax.set_title(ttl[k], loc="left", fontsize=8, x=.03, pad=1); s_ = s; sumbuz(s, ax, 111.72, -6.95, (0, 4, 8, 12)); s.tulis(ax, 111.72, -6.95, 0, "km", 2, 7, fontsize=6.5)
    s.tulis(ax, 112.2, -7.72, -36, "112.2° E", 0, -8, fontsize=6.5); v = MOD[k]; s.tulis(ax, g_[-1], -7.3, -at(v, g_[-1], -7.3)*3, "7.3° S", 15, 5, fontsize=6.5, color=POT)
bar(f, [.3, .075, .4, .016], CMD, (2, 11), "Basement depth (km)"); simpan(f, "Figure_7")

# ---------- 10 regional: blok + penampang ----------
R = Adegan(2700, 1350, 3.2); R.permukaan(np.where(OK2, PR, 3), OK2, CMD, (1, 10), dasar=-12*R.ve, kontur=(4, 6, 8)); tepi(R, 110.5, 113.2, -7.76, -6.3, -12*R.ve, c="#888888", w=2)
c = plt.figure().gca().contour(LO, LA, m.astype(float), [.5])
for p_ in c.allsegs[0]:
    if len(p_) > 25: R.garis(p_[:, 0], p_[:, 1], np.array([-at(PR, *q)*R.ve+.9 for q in p_]), c="white", w=6)
plt.close("all")
for n_, o, a_ in LOWS: z = -at(PR, o, a_)*R.ve; R.garis([o, o], [a_, a_], [z, 16.], c="black", w=5); R.p.add_mesh(pv.Sphere(radius=1.6, center=(float(gx(o)), float(gy(a_)), z)), color=POT)
R.kamera(-10, 42, 84); R.ambil(); f = plt.figure(figsize=(16*CM, 16.4*CM)); ax = R.ke(f.add_axes([0, .515, 1, .46])); f.text(.02, .978, "$\\bf{(a)}$ Basement predicted by regression, seen from the south", fontsize=8.5)
for n_, o, a_ in LOWS: R.tulis(ax, o, a_, 16, f"{n_}\n{at(PR, o, a_):.1f} km", 0, 9, weight="bold", fontsize=7)
R.tulis(ax, 110.5, -7.76, -12*R.ve, "110.5° E", 0, -7, fontsize=6.5); R.tulis(ax, 113.2, -7.76, -12*R.ve, "113.2° E", 0, -7, fontsize=6.5); R.tulis(ax, 113.2, -6.3, -12*R.ve, "6.3° S", 12, 0, fontsize=6.5); bar(f, [.36, .512, .3, .01], CMD, (1, 10), "Basement depth (km)")
from matplotlib.patheffects import withStroke; SEIS = dict(color="w", lw=1.7, solid_capstyle="round", path_effects=[withStroke(linewidth=3.1, foreground=POT)]); p5, p95 = Q["persen"]; Bmin = B[m].min()
for i, (n_, o, a_) in enumerate(LOWS):
    j = abs(lon-o).argmin(); w = (lat > -7.75) & (lat < -6.55); y = lat[w]; darat = np.where(land[w, j], 1, np.nan); x0 = .105+.224*i; g, d = f.add_axes([x0, .345, .205, .085]), f.add_axes([x0, .1, .205, .235]); g.plot(y, B[w, j]*darat, "k-", lw=1.1); g.set(xlim=(-7.75, -6.55), ylim=(-68, 82), xticks=[]); g.axhline(0, color="0.7", lw=.5); g.axhline(Bmin, color=POT, lw=.6, ls=":"); judul(g, "bcde"[i], f"{n_}, {o:.2f}° E", fontsize=7.8, pad=3)
    pr, top = PR[w, j]*darat, -H[w, j]/1000*darat; d.fill_between(y, top, pr, color="#f3ead0", lw=0); d.fill_between(y, pr, 13, color=DINDING, lw=0); d.fill_between(y, pr-p95, pr-p5, color="0.25", alpha=.22, lw=0); d.plot(y, top, color="#5c6b4a", lw=1); d.plot(y, pr, color=WARNA["reg"], lw=1.5); d.plot(y, np.where(m[w, j], Z[w, j], np.nan), **SEIS)
    d.axvline(-7.3, color="0.3", lw=.6, ls="--"); d.plot(a_, at(PR, o, a_), "^", color=POT, ms=4); d.set(xlim=(-7.75, -6.55), ylim=(12.5, -2), xticks=[-7.6, -7.2, -6.8], xticklabels=["7.6° S", "7.2° S", "6.8° S"]); d.tick_params(labelsize=7); g.tick_params(labelsize=7)
    if i: g.set_yticklabels([]); d.set_yticklabels([])
    else: g.set_ylabel("Bouguer\n(mGal)", fontsize=7.5); d.set_ylabel("Depth (km)", fontsize=7.5); d.text(-7.55, 2.6, "basin fill", fontsize=7); d.text(-7.1, 10.7, "basement", fontsize=7)
f.legend(handles=[Line2D([], [], color=WARNA["reg"], lw=1.5, label="Regression"), Patch(color="0.25", alpha=.3, lw=0, label="5 - 95 % error range"), Line2D([], [], label="Seismic", **SEIS), Line2D([], [], color=POT, lw=.8, ls=":", label="Lowest calibrated gravity")], loc="lower center", ncol=4, frameon=False, fontsize=7, bbox_to_anchor=(.54, .022)); simpan(f, "Figure_10")

# ---------- abstrak grafis (persegi 1:1, syarat templat TiS) ----------
f = plt.figure(figsize=(14*CM, 14*CM)); f.text(.5, .945, "Same gravity, same algorithm,\ndifferent density contrast", ha="center", va="center", fontsize=13, weight="bold")
for r_, k, t in (([.2, .5, .6, .32], "Seismic", "Seismic basement, Kendeng zone, East Java\n(withheld south of the red line)"), ([0, .12, .5, .28], "a", "Contrast fitted to gravity:\nerror 2.58 km"), ([.5, .12, .5, .28], "c", "Contrast from gravity-depth\nrelation: error 1.00 km")): ax = SC[k].ke(f.add_axes(r_)); ax.set_title(t, fontsize=9.5, weight="bold", pad=3)
bar(f, [.25, .085, .5, .018], CMD, (2, 11), "Basement depth (km)"); f.savefig(f"{OUT}/Graphical_abstract.png", dpi=300); plt.close(f)

# ---------- angka untuk teks ----------
with open(f"{base}/hasil/log_L_bentuk.txt", "w", encoding="utf8") as F:
    def cetak(*a): print(*a); print(*a, file=F)
    cetak("zona Kendeng disisihkan, %d sel" % te.sum())
    for k, v in MOD.items(): cetak(f"{k:8s} rata {v[te].mean():.2f} km | terdalam {v[te].max():.2f} | luas >8 km {100*(v[te] > 8).mean():.0f}% | >9 km {100*(v[te] > 9).mean():.0f}% | volume sedimen {v[te].sum()*2.25:.0f} km3 | r thd seismik {np.corrcoef(v[te], Z[te])[0, 1]:.2f}")
    cetak("persentil galat 5/95: %.2f %.2f ; Bouguer terendah sel kalibrasi %.1f" % (p5, p95, Bmin)); pal = []
    for o in lon: w = land[:, abs(lon-o).argmin()] & (lat < -7.3) & (lat > -7.7); i = abs(lon-o).argmin(); k = np.where(w)[0]; q = k[PR[k, i].argmax()]; pal.append((o, lat[q], PR[q, i], B[q, i]))
    pal = np.array(pal)
    for (n1, o1, _), (n2, o2, _) in zip(LOWS, LOWS[1:]): s_ = pal[(pal[:, 0] > o1) & (pal[:, 0] < o2)]; q = s_[s_[:, 2].argmin()]; cetak(f"pelana {n1}-{n2}: bujur {q[0]:.2f} lintang {q[1]:.2f} kedalaman {q[2]:.1f} km Bouguer {q[3]:.0f}")
    for n_, o, a_ in LOWS:
        i = abs(lon-o).argmin(); u = PR[abs(lat+7.0).argmin(), i]; b_ = land[:, i] & (lat > -7.75) & (lat < -6.9); k = np.where(b_)[0]; q = k[PR[k, i].argmax()]; g = np.gradient(PR[:, i], lat*KY); sel = k[k > q]; h_ = sel[abs(g[sel]).argmax()]; se = k[k < q]; h2 = se[abs(g[se]).argmax()] if len(se) else q
        cetak(f"{n_}: Bouguer {at(B, o, a_):.0f}; seismik {at(Z, o, a_) if at(m, o, a_) else float('nan'):.1f}; di titik {at(PR, o, a_):.1f} km; terdalam pada bujur itu {PR[q, i]:.1f} km di {lat[q]:.2f}; 7.0 LS {u:.1f}; lereng utara maks {abs(g[h_])*1000:.0f} m/km di {lat[h_]:.2f}; lereng selatan maks {abs(g[h2])*1000:.0f} m/km di {lat[h2]:.2f}; topografi maks {H[b_, i].max():.0f} m")
    ok = land & (LA > -7.7) & (LA < -7.25); W = np.where(ok, B, 999); low_ = (W == minimum_filter(W, 15)) & ok
    for y, x in zip(*np.nonzero(low_)): cetak(f"minimum Bouguer setempat: {lon[x]:.2f} {lat[y]:.2f} {B[y, x]:.0f} mGal, regresi {PR[y, x]:.1f} km, {'di dalam' if m[y, x] else 'di luar'} peta seismik")
