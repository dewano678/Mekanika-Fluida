# Paper 1 — Mekanika Fluida: Viskositas Oli Dongkrak Hidrolik

**Judul Laporan:** Analisis Pengaruh Viskositas Oli Hidrolik terhadap Rugi Tekanan Saluran dan Efisiensi Gaya Pemompaan pada Sistem Dongkrak Hidrolik Berbasis Simulasi Python  
**Penulis:**
- Muhammad Rojabi Dewano (NRP 2042261008)
- Syawizanur Akbar (NRP 2042261018)  
**Institusi:** Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS)

---

## 1. Daftar Berkas dalam Direktori Ini
- `template.tex` — Kode sumber lengkap laporan LaTeX.
- `Mekanika Fluida.pdf` - Laporan dalam Bentuk PDF
- `fig_simulasi_vg32.jpg` — Grafik keluaran simulasi dongkrak hidrolik 2D untuk **Oli ISO VG 32** ($\mu = 0,0300\text{ Pa}\cdot\text{s}$).
- `fig_simulasi_vg46.jpg` — Grafik keluaran simulasi dongkrak hidrolik 2D untuk **Oli ISO VG 46** ($\mu = 0,0414\text{ Pa}\cdot\text{s}$).
- `fig_simulasi_vg68.jpg` — Grafik keluaran simulasi dongkrak hidrolik 2D untuk **Oli ISO VG 68** ($\mu = 0,0600\text{ Pa}\cdot\text{s}$).
- `simulasi_dongkrak_hidrolik.py` — Program Python modular untuk mereproduksi perhitungan model, verifikasi integrasi radial, tabel CSV, dan grafik komparasi.

---

## 2. Cara Menjalankan Ulang Simulasi Python (Kriteria C — Keterulangan Hasil)
Prasyarat: Python $\ge 3.10$ beserta pustaka `numpy` dan `matplotlib`.

```bash
pip install numpy matplotlib
python simulasi_dongkrak_hidrolik.py
```

### Keluaran yang Dihasilkan:
1. **Terminal:** Mencetak tabel uji konvergensi integrasi trapesium profil kecepatan radial ($N_r = 5, 10, 25, 50, 100$) dengan penurunan galat orde dua $O(N_r^{-2})$ dari $4,0000\%$ hingga $0,0100\%$.
2. **Berkas CSV:** `keluaran_simulasi/hasil_eksperimen_dongkrak.csv` berisi matriks lengkap debit, bilangan Reynolds, rugi tekanan, gaya tekan input, dan efisiensi untuk seluruh variasi oli.
3. **Berkas Grafik:** `keluaran_simulasi/komparasi_viskositas_dongkrak.png` ($300\text{ dpi}$).

### Cara Mengubah Parameter Uji:
Buka `simulasi_dongkrak_hidrolik.py` dan ubah nilai atribut pada `@dataclass ParameterDongkrak` (baris 21–31) atau `KATALOG_OLI` (baris 34–38), misalnya mengganti `massa_beban`, `jari_pipa_awal`, atau `panjang_pipa`, lalu jalankan ulang perintah di atas.
