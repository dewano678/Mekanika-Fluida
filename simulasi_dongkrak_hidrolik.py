"""
Simulasi Mekanika Fluida: Pengaruh Viskositas Oli Hidrolik pada Dongkrak Hidrolik 2D
Penulis:
  - Muhammad Rojabi Dewano (NRP 2042261008)
  - Syawizanur Akbar       (NRP 2042261018)
Departemen Teknik Instrumentasi, Fakultas Vokasi, ITS (2026)

Modul ini memodelkan sistem dongkrak hidrolik berdasarkan Hukum Pascal,
Persamaan Kontinuitas, dan Aliran Laminar Hagen-Poiseuille pada pipa penghubung,
dilengkapi verifikasi integrasi numerik profil kecepatan radial dan ekspor keluaran CSV/PNG.
"""

from dataclasses import dataclass
from pathlib import Path
import csv
import math
import numpy as np
import matplotlib.pyplot as plt


@dataclass
class ParameterDongkrak:
    """Konfigurasi parameter fisis dan geometri sistem dongkrak hidrolik."""
    massa_beban: float = 500.0        # Massa beban pada piston besar [kg]
    gravitasi: float = 9.81           # Percepatan gravitasi [m/s^2]
    massa_jenis_oli: float = 900.0    # Massa jenis rata-rata oli hidrolik [kg/m^3]
    jari_piston_kecil: float = 0.01   # Jari-jari piston pompa r1 = 1.0 cm [m]
    jari_piston_besar: float = 0.05   # Jari-jari piston angkat r2 = 5.0 cm [m]
    jari_pipa_awal: float = 0.002     # Jari-jari saluran pipa penghubung rp = 2.0 mm [m]
    panjang_pipa: float = 0.50        # Panjang efektif pipa penghubung L [m]
    kecepatan_pompa_acuan: float = 0.05  # Kecepatan tekan piston kecil v1 = 5.0 cm/s [m/s]


KATALOG_OLI = {
    "ISO VG 32": 0.0300,  # Viskositas dinamik mu [Pa.s]
    "ISO VG 46": 0.0414,  # Viskositas dinamik mu [Pa.s]
    "ISO VG 68": 0.0600,  # Viskositas dinamik mu [Pa.s]
}


def luas_penampang(jari_jari: float) -> float:
    """Menghitung luas penampang lingkaran [m^2]."""
    return math.pi * (jari_jari ** 2)


def gaya_ideal_pascal(param: ParameterDongkrak) -> float:
    """Menghitung gaya tekan ideal tanpa rugi viskos berdasarkan Hukum Pascal [N]."""
    a1 = luas_penampang(param.jari_piston_kecil)
    a2 = luas_penampang(param.jari_piston_besar)
    beban_berat = param.massa_beban * param.gravitasi
    return (a1 / a2) * beban_berat


def hitung_aliran_poiseuille(
    param: ParameterDongkrak,
    mu: float,
    v1: float,
    jari_pipa: float | None = None,
) -> dict[str, float]:
    """
    Menghitung debit, kecepatan saluran, bilangan Reynolds, rugi tekanan Hagen-Poiseuille,
    gaya tekan aktual, dan efisiensi mekanis-hidrolik.
    """
    rp = param.jari_pipa_awal if jari_pipa is None else jari_pipa
    a1 = luas_penampang(param.jari_piston_kecil)
    a2 = luas_penampang(param.jari_piston_besar)
    ap = luas_penampang(rp)

    debit = a1 * v1
    v2 = debit / a2
    vp = debit / ap
    reynolds = (param.massa_jenis_oli * vp * (2.0 * rp)) / mu if mu > 0 else 0.0

    # Persamaan Hagen-Poiseuille: delta_P = (8 * mu * L * Q) / (pi * rp^4)
    delta_p = (8.0 * mu * param.panjang_pipa * debit) / (math.pi * (rp ** 4))
    f_ideal = gaya_ideal_pascal(param)
    f_input = f_ideal + delta_p * a1
    efisiensi = (f_ideal / f_input) * 100.0 if f_input > 0 else 100.0

    return {
        "debit_m3s": debit,
        "v2_ms": v2,
        "vp_ms": vp,
        "reynolds": reynolds,
        "delta_p_pa": delta_p,
        "f_ideal_n": f_ideal,
        "f_input_n": f_input,
        "efisiensi_persen": efisiensi,
    }


def verifikasi_integrasi_radial(
    param: ParameterDongkrak,
    mu: float = 0.0300,
    delta_p: float = 37500.0,
    daftar_grid: tuple[int, ...] = (5, 10, 25, 50, 100),
) -> list[dict[str, float]]:
    """
    Memverifikasi rumus analitik Hagen-Poiseuille terhadap integrasi trapesium numerik
    dari profil kecepatan parabolik u(r) = (delta_P / (4 * mu * L)) * (rp^2 - r^2).
    """
    rp = param.jari_pipa_awal
    q_eksak = (math.pi * (rp ** 4) * delta_p) / (8.0 * mu * param.panjang_pipa)
    hasil_uji = []

    for nr in daftar_grid:
        r_grid = np.linspace(0.0, rp, nr + 1)
        u_r = (delta_p / (4.0 * mu * param.panjang_pipa)) * (rp ** 2 - r_grid ** 2)
        integran = 2.0 * math.pi * r_grid * u_r
        q_numerik = float(np.trapezoid(integran, r_grid))
        galat_persen = abs(q_numerik - q_eksak) / q_eksak * 100.0
        hasil_uji.append({
            "nr": nr,
            "q_numerik_m3s": q_numerik,
            "q_eksak_m3s": q_eksak,
            "galat_relatif_persen": galat_persen,
        })
    return hasil_uji


def ekspor_hasil_dan_grafik(direktori_keluaran: Path) -> None:
    """Menjalankan eksperimen numerik multi-parameter dan menyimpan CSV serta grafik."""
    direktori_keluaran.mkdir(parents=True, exist_ok=True)
    param = ParameterDongkrak()

    # 1. Simpan tabel eksperimen numerik ke CSV
    jalur_csv = direktori_keluaran / "hasil_eksperimen_dongkrak.csv"
    with jalur_csv.open("w", newline="", encoding="utf-8") as berkas:
        penulis = csv.writer(berkas)
        penulis.writerow([
            "Jenis_Oli", "Mu_Pa_s", "v1_cm_s", "rp_mm",
            "Debit_m3_s", "Re", "Rugi_Tekanan_kPa", "Gaya_Input_N", "Efisiensi_Persen"
        ])
        for nama_oli, mu in KATALOG_OLI.items():
            for v1_cm in (2.5, 5.0, 7.5, 10.0):
                res = hitung_aliran_poiseuille(param, mu, v1_cm / 100.0)
                penulis.writerow([
                    nama_oli, f"{mu:.4f}", f"{v1_cm:.1f}", f"{param.jari_pipa_awal * 1e3:.1f}",
                    f"{res['debit_m3s']:.6e}", f"{res['reynolds']:.2f}",
                    f"{res['delta_p_pa'] / 1e3:.3f}", f"{res['f_input_n']:.2f}",
                    f"{res['efisiensi_persen']:.2f}"
                ])

    # 2. Buat grafik komparasi 3 oli hidrolik sekaligus
    v1_rentang_cm = np.linspace(0.0, 10.0, 101)
    rp_rentang_mm = np.linspace(0.5, 4.0, 200)

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), constrained_layout=True)
    f_pascal = gaya_ideal_pascal(param)

    for nama_oli, mu in KATALOG_OLI.items():
        gaya_v = [hitung_aliran_poiseuille(param, mu, v / 100.0)["f_input_n"] for v in v1_rentang_cm]
        dp_v = [hitung_aliran_poiseuille(param, mu, v / 100.0)["delta_p_pa"] / 1e3 for v in v1_rentang_cm]
        gaya_r = [
            hitung_aliran_poiseuille(param, mu, param.kecepatan_pompa_acuan, r / 1e3)["f_input_n"]
            for r in rp_rentang_mm
        ]
        axes[0].plot(v1_rentang_cm, gaya_v, linewidth=2.0, label=f"{nama_oli} ({mu:.4f} Pa·s)")
        axes[1].plot(v1_rentang_cm, dp_v, linewidth=2.0, label=nama_oli)
        axes[2].plot(rp_rentang_mm, gaya_r, linewidth=2.0, label=nama_oli)

    axes[0].axhline(f_pascal, color="black", linestyle="--", label=f"Ideal Pascal ({f_pascal:.2f} N)")
    axes[0].set_title("(a) Gaya Tekan vs Kecepatan Pompa")
    axes[0].set_xlabel("Kecepatan pompa $v_1$ (cm/s)")
    axes[0].set_ylabel("Gaya tekan input $F_1$ (N)")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=8)

    axes[1].set_title("(b) Rugi Tekanan Viskos vs Kecepatan")
    axes[1].set_xlabel("Kecepatan pompa $v_1$ (cm/s)")
    axes[1].set_ylabel("Rugi tekanan $\\Delta P$ (kPa)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=8)

    axes[2].axvline(2.0, color="black", linestyle="--", label="Radius acuan (2.0 mm)")
    axes[2].set_title("(c) Sensitivitas Jari-jari Pipa ($r_p^{-4}$)")
    axes[2].set_xlabel("Jari-jari saluran pipa $r_p$ (mm)")
    axes[2].set_ylabel("Gaya tekan input $F_1$ (N)")
    axes[2].grid(True, alpha=0.3)
    axes[2].legend(fontsize=8)

    fig.savefig(direktori_keluaran / "komparasi_viskositas_dongkrak.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    p = ParameterDongkrak()
    print("=== VERIFIKASI INTEGRASI RADIAL HAGEN-POISEUILLE ===")
    for baris in verifikasi_integrasi_radial(p):
        print(
            f"Nr={baris['nr']:3d} | Q_num={baris['q_numerik_m3s']:.6e} m^3/s | "
            f"Galat={baris['galat_relatif_persen']:.4f}%"
        )
    ekspor_hasil_dan_grafik(Path("keluaran_simulasi"))
    print("Simulasi selesai. Berkas CSV dan PNG tersimpan di folder 'keluaran_simulasi/'.")
