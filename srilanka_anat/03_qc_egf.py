#!/usr/bin/env python3
"""Quality control of stacked cross-correlations and export of EGFs.

For each pair and band in C.BANDS:
  * symmetric component  S(t) = 0.5 [C(t) + C(-t)], t >= 0
  * signal window from distance / U_SIGNAL, noise window = 150 s after
    the slowest signal arrival (or the tail)
  * SNR = max|signal| / rms(noise)
  * far-field check: distance >= MIN_DIST_WAVELENGTHS * (3.5 km/s * Tmax)
Exports two EGF candidates per pair (filtering is done later, per band):
  egf_S   = S(t)
  egf_dS  = -dS/dt
Which one has the phase of the SPECFEM synthetic is decided empirically in
step 05 (see RUN_TONIGHT.md, stage S5) -- do not assume.

Run:  python3 03_qc_egf.py
Outputs:
  data/egf/<A>__<B>.npz          t, egf_S, egf_dS, dist_km, a, b
  reports/egf_qc.csv             one row per pair: dist, ndays, SNR per band, keep flags
  figures/record_section_<band>.png
"""
import csv
import glob
import os

import numpy as np
from scipy.signal import butter, sosfiltfilt

import config as C


def bp(x, fs, tmin, tmax):
    sos = butter(4, [1.0 / tmax, 1.0 / tmin], btype="band", fs=fs, output="sos")
    return sosfiltfilt(sos, x)


def main():
    os.makedirs(C.EGF, exist_ok=True)
    os.makedirs(C.FIG, exist_ok=True)
    os.makedirs(C.REPORT, exist_ok=True)
    rows = []
    sections = {b: [] for b in C.BANDS}
    for f in sorted(glob.glob(os.path.join(C.XCORR, "stack", "*.npz"))):
        z = np.load(f)
        lags, cc, fs = z["lags"], z["ccf"], float(z["fs"])
        n0 = len(lags) // 2
        S = 0.5 * (cc[n0:] + cc[n0::-1])
        t = lags[n0:]
        dS = -np.gradient(S, 1.0 / fs)
        d = float(z["dist_km"])
        key = os.path.basename(f)[:-4]
        np.savez(os.path.join(C.EGF, f"{key}.npz"), t=t, egf_S=S, egf_dS=dS,
                 dist_km=d, a=str(z["a"]), b=str(z["b"]),
                 a_xy=z["a_xy"], b_xy=z["b_xy"], ndays=int(z["ndays"]))
        row = dict(pair=key, dist_km=round(d, 1), ndays=int(z["ndays"]),
                   nwin=int(z["nwin"]))
        for bname, (tmin, tmax) in C.BANDS.items():
            x = bp(S, fs, tmin, tmax)
            t1 = d / C.U_SIGNAL[1] - tmax / 2
            t2 = d / C.U_SIGNAL[0] + tmax / 2
            sig = (t >= max(t1, 0)) & (t <= t2)
            noi = (t > t2 + 50) & (t <= t2 + 200)
            if noi.sum() < 20:
                noi = t > t[-1] - 100
            snr = np.abs(x[sig]).max() / (np.sqrt(np.mean(x[noi] ** 2)) + 1e-30)
            far = d >= C.MIN_DIST_WAVELENGTHS * 3.5 * tmax
            row[f"snr_{bname}"] = round(float(snr), 2)
            row[f"keep_{bname}"] = int(snr >= C.SNR_MIN and far)
            sections[bname].append((d, x / (np.abs(x).max() + 1e-30)))
        rows.append(row)

    out = os.path.join(C.REPORT, "egf_qc.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} pairs -> {out}")
    for b in C.BANDS:
        k = sum(r[f"keep_{b}"] for r in rows)
        print(f"  band {b}: {k} pairs kept (SNR>={C.SNR_MIN}, far-field)")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        t = np.load(glob.glob(os.path.join(C.EGF, "*.npz"))[0])["t"]
        for b, tr in sections.items():
            fig, ax = plt.subplots(figsize=(7, 8))
            for d, x in sorted(tr):
                ax.plot(t, d + 6 * x, "k", lw=0.4)
            for u in (2.5, 3.0, 3.5, 4.0):
                ax.plot([0, 400 / u], [0, 400], "r--", lw=0.6)
                ax.text(400 / u, 400, f"{u} km/s", color="r", fontsize=7)
            ax.set_xlim(0, 200)
            ax.set_xlabel("lag time (s)")
            ax.set_ylabel("inter-station distance (km)")
            ax.set_title(f"Symmetric ZZ cross-correlations, {b}")
            fig.tight_layout()
            fig.savefig(os.path.join(C.FIG, f"record_section_{b}.png"), dpi=150)
            plt.close(fig)
    except Exception as e:
        print("plot skipped:", e)


if __name__ == "__main__":
    main()
