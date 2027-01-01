"Gaya bersama gambar naskah (dipakai skrip 11 dan 13): ukuran huruf, warna tetap per metode, peta warna."
import numpy as np, matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap as L
CM = 1/2.54; INK, ABU, SAMAR = "#191919", "#666666", "#b5b5b5"
WARNA = {"a": "#f47230", "b": "#00b894", "c": "#257de0", "reg": INK}   # kontras (a), (b), (c), regresi: sama di semua gambar; tiga warna lulus uji buta warna
POT = "#c0182b"   # batas 7,3 LS dan titik rendahan
def potong(nama, a, b): return L.from_list(nama+"_p", plt.get_cmap(nama)(np.linspace(a, b, 256)))
DALAM = potong("YlGnBu", .04, 1.); GRAV = potong("magma", .12, .97); SELISIH = "RdBu_r"   # kedalaman, gravitasi, selisih
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.linewidth": .6, "axes.edgecolor": "#444444", "axes.labelcolor": INK, "text.color": INK, "xtick.color": "#444444", "ytick.color": "#444444", "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.titlesize": 8.5, "hatch.linewidth": .5, "savefig.dpi": 600, "legend.frameon": False, "legend.fontsize": 7, "mathtext.fontset": "custom", "mathtext.it": "Arial:italic", "mathtext.rm": "Arial", "mathtext.bf": "Arial:bold"})
def judul(a, huruf, t, **k): a.set_title(f"$\\bf{{({huruf})}}$ {t}", loc="left", **k)
