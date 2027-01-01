"""Ensemble kedalaman basement 2D (prisma tak hingga, kontras densitas eksponensial), semua realisasi sekaligus."""
import numpy as np, sys
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.ndimage import gaussian_filter1d
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
base = sys.argv[1]; only = sys.argv[2:]   # mis. "densitas" untuk satu mode saja
MODES = [m for m in (("bebas", .2), ("ikat", .35), ("densitas", .6)) if not only or m[0] in only]; d = np.load(f"{base}/hasil/bouguer.npz"); f = RGI((d["lat"], d["lon"]), d["BD"], bounds_error=False, fill_value=np.nan)
KM, G, DX, DZ, ZM, NP, M = 110.6, 6.6743e-11, 1.0, .25, 18.0, 40, 250
zt = np.arange(0, ZM, DZ); nz = len(zt); rng = np.random.default_rng(1); C = 2*np.pi*G*1e8   # mGal per (kg/m3 * km)
def kernel(nx):
    """gz prisma 2D tak hingga, mGal per (kg/m3); bentuk [stasiun, lapis*sel]"""
    xs = (np.arange(nx)+.5)*DX; K = np.zeros((nx, nz, nx))
    def F(x, z):
        return .5*x*np.log(np.maximum(x*x+z*z, 1e-12))+z*np.arctan2(x, np.maximum(z, 1e-9))
    for k, z in enumerate(zt):
        for sg in (1, -1):
            xe = xs[None]+sg*DX/2-xs[:, None]; K[:, k] += sg*(F(xe, z+DZ)-F(xe, max(z, 1e-6)))
    return (2*G*K*1e8).reshape(nx, -1)
def fwd(z, K, dr):            # z [sel, M], dr [lapis, M]
    return K@(dr[:, None]*np.clip((z[None]-zt[:, None, None])/DZ, 0, 1)).reshape(-1, z.shape[1])
def invert(g, K, r0, lam, z, it):
    dr = -r0*np.exp(-(zt[:, None]+DZ/2)/lam)
    for _ in range(it): z = np.clip(z+.7*(fwd(z, K, dr)-g)/(C*r0*np.exp(-z/lam)), .02, ZM)
    return z, (fwd(z, K, dr)-g).std(0)
K = kernel(160); z0 = (2+2.5*np.exp(-((np.arange(160)-80)/15)**2))[:, None]; r, l = np.array([450.]), np.array([5.])
gs = fwd(z0, K, -r*np.exp(-(zt[:, None]+DZ/2)/l)); zr, _ = invert(gs, K, r, l, np.full_like(z0, 2), 40)
slab = fwd(np.full((160, 1), 1.), K, np.full((nz, 1), -100.))[80, 0]; err = abs(zr-z0)[20:140].max()
print("uji sintetis: lempeng %.2f mGal (teori -4.19); galat inversi maks %.2f km" % (slab, err)); assert abs(slab+4.19) < .15 and err < .3
print("kedalaman basement P5-P50-P95 (km); bebas = tanpa titik ikat; ikat = kedalaman tinggian diasumsikan 2,2 +-0,2 km")
fig, ax = plt.subplots(1, 4, figsize=(18, 4))
for A, (n, x) in zip(ax, (("GRV1", 111.0), ("GRV2", 111.43), ("GRV3", 111.78), ("GRV4", 112.2))):
    la = np.arange(-7.60, -6.0, DX/KM); g = np.mean([f(np.c_[la, np.full(len(la), x+o)]) for o in (-.02, 0, .02)], 0)
    la, g = la[np.isfinite(g)], g[np.isfinite(g)]; nx = len(g); K = kernel(nx+2*NP)
    hi = np.argmax(np.where((la > -7.3) & (la < -6.95), g, -99)); lo = np.argmin(g); X = (la-la[0])*KM
    for mode, al in MODES:
        r0, lam = rng.uniform(400, 870, M), rng.uniform(3, 12, M)   # dilebarkan dari 350-700/3-8: rentang awal tak mampu menjelaskan rendahan Kendeng
        if mode == "densitas": r0, lam = 650*rng.uniform(.9, 1.1, M), 7*rng.uniform(.9, 1.1, M)   # ikat + fungsi densitas diketahui +-10% (nilai tengah = asumsi)
        ns = gaussian_filter1d(rng.standard_normal((nx+60, M)), 6, axis=0)[30:-30]; ns *= 4/ns.std(0)
        zh = rng.uniform(.8, 3.5, M) if mode == "bebas" else 2.2+.2*rng.standard_normal(M)
        gg = g[:, None]+ns+rng.uniform(-.2, .2, M)*(np.arange(nx)-hi)[:, None]
        gg = np.pad(gg-gg[hi], ((NP, NP), (0, 0)), mode="edge"); lev = -C*r0*lam*(1-np.exp(-zh/lam)); z = np.full_like(gg, 2.)
        for _ in range(5):
            z, mis = invert(gg+lev, K, r0, lam, z, 20); lev = lev+.8*(z[NP+hi]-zh)*C*r0*np.exp(-zh/lam)
        sat, bad = z[NP:-NP].max(0) >= ZM-.01, mis >= 3
        print(f"   {n} {mode}: jenuh di {ZM:.0f} km {sat.sum()}, misfit>=3 mGal {bad.sum()} (median {np.median(mis):.1f}); r0*lam lolos/jenuh {np.median((r0*lam)[~sat]) if (~sat).any() else np.nan:.0f}/{np.median((r0*lam)[sat]) if sat.any() else np.nan:.0f}")
        q = z[NP:-NP].T; keep = ~sat & ~bad; q = q[keep]
        if len(q) < 20: continue
        p = np.percentile(q, [5, 50, 95], 0); rel = np.percentile(q[:, lo]-q[:, hi], [5, 50, 95])
        print(f"{n} {mode:5s} n={keep.sum():3d}/{M}: rendahan lat {la[lo]:.2f} ({g[lo]:.0f} mGal) {p[0,lo]:.1f}-{p[1,lo]:.1f}-{p[2,lo]:.1f} | tinggian lat {la[hi]:.2f} ({g[hi]:.0f}) {p[0,hi]:.1f}-{p[1,hi]:.1f}-{p[2,hi]:.1f} | selisih {rel.round(1)}", flush=True)
        A.fill_between(X, p[0], p[2], alpha=al, label=f"P5-P95 {mode}")
    A.invert_yaxis(); A.set(title=f"{n}, lon {x}", xlabel="km dari lintang -7,60", ylabel="basement (km)")
    if A.get_legend_handles_labels()[0]: A.legend(fontsize=8)
fig.tight_layout(); fig.savefig(f"{base}/hasil/uji_B_basement{'_'+only[0] if only else ''}.png", dpi=110)
