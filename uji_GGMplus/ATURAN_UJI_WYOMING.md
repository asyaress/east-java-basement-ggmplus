# Aturan uji pada data yang belum pernah dilihat: cekungan-cekungan Wyoming

Dikunci 1 Januari 2027, sebelum data kedalaman dan gravitasi Wyoming diunduh atau dilihat.
Perubahan sesudah ini dicatat di bagian bawah beserta tanggal dan alasannya; aturan di atasnya tidak diubah.

## Pertanyaan

Di Jawa Timur bagian utara, inversi dengan kontras densitas dari hubungan gravitasi-kedalaman setempat (cara ITRESC) lebih baik
daripada inversi yang sama dengan kontras dari kecocokan gravitasi atau kecocokan kedalaman. Temuan itu diperoleh sesudah hasil terlihat.
Apakah urutan yang sama muncul di cekungan lain?

## Data

| Data | Sumber | Catatan |
|---|---|---|
| Ketinggian basement dan muka tanah, sel 2,5 km | USGS, model tiga lapis, doi 10.5066/P9LGSI6Q | Hanya sel bersumber DAS19 = peta basement WSGS OFR 2022-5 |
| Gravitasi | GGMplus, ubin N40W115, N40W110, N40W105 (dg dan ga) | 6 berkas, 112,5 MB |

Masukan peta WSGS yang disebut penyusunnya: sumur, lintasan seismik, penampang, peta geologi, model ketinggian.
Gravitasi tidak disebut, tetapi daftar itu tidak dinyatakan lengkap. Laporan aslinya harus dibaca sebelum hasil dipakai di artikel.

## Cekungan yang disisihkan utuh, satu per satu

| Cekungan | Bujur | Lintang |
|---|---|---|
| Bighorn | -109,2 s.d. -107,3 | 43,7 s.d. 44,8 |
| Wind River | -109,2 s.d. -106,9 | 42,6 s.d. 43,5 |
| Powder River | -106,8 s.d. -104,1 | 42,8 s.d. 44,8 |
| Green River | -110,4 s.d. -107,0 | 41,1 s.d. 42,5 |

- Sel uji dan latih: tebal sedimen minimal 0,5 km, minimal 4 km dari tepi data.
- Kotak boleh dikoreksi hanya dari peta kedalaman, sebelum berkas gravitasi dibuka.
- Kedalaman di dalam kotak uji tidak dipakai saat kalibrasi; kebocoran diperiksa dengan kedalaman palsu, seperti di skrip 09.

## Metode, sama dengan skrip 06 dan 09

- Tapis Gauss 4 km, regional berupa satu konstanta, kontras seragam, inversi 25 iterasi dengan penghalusan 4 km.
- Pilihan kontras: (a) kecocokan gravitasi, (b) kecocokan kedalaman, (c) cara ITRESC orde 1.
- Pembanding: regresi orde 1, rata-rata wilayah latih, ITRESC penuh orde 1 dengan 10 iterasi.

Penyesuaian yang terpaksa: kisi 2,5 km (resolusi datanya), batas kedalaman 14 km (Jawa 11 km), kedalaman dihitung dari muka tanah,
dan undulasi geoid dari selisih tinggi GGMplus dengan muka tanah USGS (Jawa memakai laut).

## Syarat uji dianggap informatif

Korelasi gravitasi-kedalaman di wilayah latih harus -0,5 atau lebih kuat pada minimal 3 dari 4 pembagian (Jawa: -0,84).

1. Bila syarat terpenuhi, regional konstan menjadi uji utama.
2. Bila tidak, satu bidang miring yang dihitung dari wilayah latih dibuang dari gravitasi untuk semua metode, lalu syarat diperiksa sekali lagi.
3. Bila tetap gagal, uji dinyatakan tidak informatif dan dilaporkan begitu, bukan sebagai dukungan atau bantahan.

Sebelum gravitasi asli dipakai, uji dijalankan pada gravitasi buatan dari peta Wyoming untuk melihat apakah perbedaan ketiga pilihan dapat dikenali.

## Keputusan

- **Didukung:** (c) punya RMSE terkecil di antara ketiga pilihan kontras pada minimal 3 dari 4 cekungan dan pada gabungannya.
- **Tidak didukung:** selain itu.
- Inversi (c) lawan regresi dilaporkan sebagai hasil kedua, tanpa mengubah keputusan.
- Semua angka tiap cekungan dilaporkan, termasuk yang merugikan. Uji ketahanan (tapis 1,5 dan 8 km, dengan dan tanpa bidang miring) tidak mengubah keputusan.

Batas kekuatan: bila ketiga pilihan sebenarnya setara, peluang (c) menang di minimal 3 dari 4 cekungan secara kebetulan sekitar 11%.
Jadi hasil "didukung" adalah bukti tambahan, bukan bukti final.

## Catatan perubahan

1 Januari 2027, sebelum berkas gravitasi dibuka:

1. **Sumber kedalaman diganti ke sumber aslinya:** grid WSGS Data Release 2025-28 (doi 10.15786/wyoscholar/10095, CC BY 4.0, MD5 cocok), peta yang sama dengan DAS19 di USGS.
   Daftar 42 sumber datanya tidak memuat kajian gravitasi; titik kendalinya 501 sumur, 110 titik penampang, 42 titik lintasan seismik. Sumber peta 1993 yang mendasarinya belum diperiksa.
2. **Koreksi tangga:** tiap poligon 1.000 kaki diisi ketinggian terendahnya, jadi kedalaman di luar singkapan dikurangi setengah interval (152 m).
3. **Daerah yang disisihkan diperluas** agar cekungan benar-benar utuh. Sel uji tetap di kotak semula.
   Bighorn -109,6..-107,2 / 43,65..45; Wind River -109,6..-106,5 / 42,6..43,6; Powder River -106,9..-104 / 42,7..45;
   Green River poligon (-111,1 40,9) (-107 40,9) (-107 42,5) (-109,2 42,5) (-110,6 43,5) (-111,1 43,5).
4. **Bidang miring** (bila dipakai) = bidang kuadrat terkecil dari gravitasi di sel latih saja.
5. **Muka tanah** untuk undulasi geoid = jumlah grid ketinggian dan kedalaman WSGS, bukan USGS.
6. **Hasil gravitasi buatan** (`hasil/log_I_wyoming_sintetis.txt`, 6 ulangan): tidak ada yang berakhir "didukung".
   Kontras seragam: ketiga pilihan setara (gabungan berbeda paling banyak 0,02 km). Kontras beragam antardaerah: gabungan (c) lebih baik daripada (a) di 3 dari 3 ulangan,
   tetapi tidak lebih baik daripada (b) (kalah 2, seri 1). Jadi bila hasil asli "tidak didukung", itu belum tentu khas Wyoming; syarat "(c) terbaik dari ketiganya" memang berat.
   Keputusan tetap memakai aturan semula. (c) lawan (a) dan (c) lawan (b) dilaporkan terpisah.

Sesudah hasil pertama terlihat (1 Januari 2027):

7. **Perbaikan kesalahan pengolahan.** Koreksi medan dari skrip 01 menganggap daerah di luar peta setinggi 0 m. Di Wyoming itu merusak gravitasi sampai 60 km dari batas 45 LU.
   Diperbaiki dengan mencerminkan topografi di tepi. Ditemukan dari angka koreksi yang mustahil (1.956 mGal), bukan dari hasil ujinya. Keluaran pertama disimpan di `hasil/log_J0_wyoming_salah_medan.txt`.

## Hasil (1 Januari 2027)

**Keputusan menurut aturan: tidak didukung**, pada uji utama dan kelima varian ketahanan (`hasil/log_J_wyoming.txt`).
Syarat informatif terpenuhi tanpa bidang miring (3 dari 4 pembagian), jadi uji utama memakai regional konstan. Dengan bidang miring syaratnya gagal (1 dari 4).

| RMSE (km) | (a) gravitasi | (b) kedalaman | (c) ITRESC | Regresi | ITRESC penuh | Rata-rata |
|---|---|---|---|---|---|---|
| Bighorn | 1,54 | 1,39 | 1,40 | 1,43 | 1,38 | 2,04 |
| Wind River | 1,69 | 1,79 | 1,84 | 1,94 | 1,79 | 2,41 |
| Powder River | 3,17 | 2,48 | 2,21 | 2,34 | 2,11 | 1,81 |
| Green River | 2,74 | 1,92 | 2,26 | 2,22 | 2,21 | 3,23 |
| Gabungan | 2,69 | 2,09 | 2,09 | 2,14 | 2,02 | 2,48 |

(c) lebih baik daripada (a) di 3 dari 4 cekungan dan di 21 dari 24 kasus semua varian; (b) juga 21 dari 24. (c) lebih baik daripada (b) hanya di 7 dari 24.
Varian-varian itu memakai data yang sama, jadi 24 kasus bukan 24 bukti terpisah.
