# Predicting basement depth from GGMplus gravity in the North East Java Basin: scripts and result logs

Scripts, the pre-specified rules for the Wyoming test, result logs and small derived grids for the article of the same subject. Code comments and logs are in Indonesian.

## Contents
- `uji_GGMplus/skrip/`: numbered scripts. 01 Bouguer disturbance; 04 comparison with the seismic map; 05 longitudinal blocks; 06 Kendeng test; 07 synthetic tests; 09 ITRESC; 10 Wyoming; 11 and 13 figures (shared style in `gaya.py`); 12 depth-limit check. 02, 03 and 08 are exploratory.
- `uji_GGMplus/hasil/`: logs from which the tables were taken, and derived grids (`.npz`). `log_J0_wyoming_salah_medan.txt` is the first Wyoming run, before the terrain-edge correction described in the article.
- `uji_GGMplus/ATURAN_UJI_WYOMING.md`: dated rules for the Wyoming test, with later changes listed.
- `uji_GGMplus/data/mubin2018_fig7c_basement.png`: Figure 7c of Mubin et al. (2018), https://doi.org/10.1088/1755-1315/132/1/012008, CC BY 3.0.

## Not included
- GGMplus tiles (`.dg`, `.ga`) S10E110, N40W105, N40W110 and N40W115: obtain from Curtin University and place in `uji_GGMplus/data/`.
- Wyoming basement surface: https://doi.org/10.15786/wyoscholar/10095; place in `uji_GGMplus/data/wyoming/`.
- `hasil/bouguer.npz` (53 MB): recreated by script 01.

## Use
Each script takes the path of `uji_GGMplus` as first argument, e.g. `python skrip/05_uji_3D.py <path>`. Run 01 first. Tested with Python 3.12, NumPy 2.4, SciPy 1.15 and Matplotlib 3.10; script 13 also needs PyVista.

## Licence
Scripts, logs and documentation: MIT (see `LICENSE`). Third-party material keeps the terms of its source and is not covered by that licence:
- `mubin2018_fig7c_basement.png`: CC BY 3.0, Mubin et al. (2018).
- `wyoming_kedalaman.npz`: derived from the Wyoming State Geological Survey surface, CC BY 4.0, https://doi.org/10.15786/wyoscholar/10095.
- `wyoming_bouguer.npz` and the gravity and topography grids in `bahan_3D.npz`: derived from GGMplus (Hirt et al. 2013, https://doi.org/10.1002/grl.50838), which is freely available from Curtin University.
- `pantai_jawa.npz`: clipped from Natural Earth, public domain.
