"""
Recompute the headline numbers of every design from the exported COMSOL spectra.

Usage (from the repository root):
    python analysis/analyse_spectra.py

Each data file is a COMSOL table export: lam0 (nm), n_core, freq (THz), then port
reflectances/transmittances. Only numpy is needed.
"""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent


def load(path):
    rows = [[float(x) for x in line.split()]
            for line in open(path) if line.strip() and not line.startswith("%")]
    return np.array(rows)


def half_max_band(lam, y):
    """Peak, half-maximum edges (linear interpolation), FWHM and centre."""
    i = int(np.argmax(y)); h = y[i] / 2
    j = i
    while j > 0 and y[j] > h:
        j -= 1
    k = i
    while k < len(lam) - 1 and y[k] > h:
        k += 1
    lo = lam[j] + (h - y[j]) * (lam[j + 1] - lam[j]) / (y[j + 1] - y[j]) if y[j] <= h else np.nan
    hi = lam[k - 1] + (h - y[k - 1]) * (lam[k] - lam[k - 1]) / (y[k] - y[k - 1]) if y[k] <= h else np.nan
    return y[i], lam[i], lo, hi, hi - lo, (lo + hi) / 2


def neighbour_leak(lam, y, centre):
    """Worst value 13.5-26.5 nm from the centre (adjacent 20 nm CWDM channels, +/-6.5 nm wide)."""
    far = (np.abs(lam - centre) >= 13.5) & (np.abs(lam - centre) <= 26.5)
    return y[far].max() if far.any() else np.nan


db = lambda v: 10 * np.log10(v)

# ---- Bragg reflectors (2-port side-view models): lam0, lambda0, R, T, A ----
for name, f in [("CWDM uniform, period 285.6 nm", "01_cwdm_bragg_filter/RTA_CWDM.txt"),
                ("CWDM uniform, period 284.5 nm", "01_cwdm_bragg_filter/RTA_CWDM_Lam284p5.txt"),
                ("CWDM apodised", "02_apodized_filter/RTA_apod.txt")]:
    a = load(ROOT / f)
    lam = a[:, 0]
    R = a[:, 2]
    pk, at, lo, hi, fw, c = half_max_band(lam, R)
    leak = neighbour_leak(lam, R, c)
    print(f"{name:32s} R_max {pk:.3f} at {at:.0f} nm | FWHM {fw:.2f} nm | centre {c:.2f} nm | "
          f"worst neighbour-channel R {leak:.4f} (isolation {db(pk / leak):.1f} dB below the peak)")

# ---- Contra-DC drop port (4-port top-view models) ----
# columns: lam0, n_core, freq, R1, Rtotal, T2 (through), T3 (drop), T4 (add), Ttotal, RTtotal, A
for name, f in [("Contra-DC v1", "03_contra_dc_drop_port/data/RTA_contraDC.txt"),
                ("Contra-DC v2", "03_contra_dc_drop_port/data/RTA_contraDC_v2.txt"),
                ("Contra-DC v3 (apodised)", "03_contra_dc_drop_port/data/RTA_contraDC_v3.txt")]:
    a = load(ROOT / f)
    lam, T2, T3, T4, A = a[:, 0], a[:, 5], a[:, 6], a[:, 7], a[:, 10]
    pk, at, lo, hi, fw, c = half_max_band(lam, T3)
    leak = neighbour_leak(lam, T3, c)
    print(f"{name:32s} drop {pk:.3f} at {at:.0f} nm | FWHM {fw:.2f} nm | centre {c:.2f} nm | "
          f"through min {db(T2.min()):.1f} dB | neighbour leak {db(leak):.1f} dB | "
          f"add max {db(T4.max()):.1f} dB | A max {A.max()*100:.2f} % | max|R+T+A-1| {np.abs(a[:, 9] + A - 1).max():.0e}")
