#!/usr/bin/env python3
"""Figures for the Night 1 report.

  python3 07_figures.py kernel  --kdir specfem/kernels/<tag> [--name beta_kernel_smooth]
  python3 07_figures.py model   --model m03 [--ref m00]            # dln vs slices
  python3 07_figures.py checker --model c03                        # true vs recovered
  python3 07_figures.py dt      --meas <meas tag> --band 15-30s    # dt histogram + map
  python3 07_figures.py snr                                        # SNR vs distance per band
Depth-slice figures: 5, 15, 25, 40 km (kernel) / 10, 25 km (checkerboard), stations overlaid.
"""
import argparse
import csv
import glob
import importlib.util
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

import config as C
import sem

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("inp", os.path.join(HERE, "04_specfem_inputs.py"))
inp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(inp)


def points(model="m00"):
    d = os.path.join(sem.SP, "db", model, "DATABASES_MPI")
    xs, ys, zs = [], [], []
    for p in range(sem.NPROC):
        with open(os.path.join(d, f"proc{p:06d}_ibool.bin"), "rb") as fh:
            n = np.fromfile(fh, np.int32, 1)[0]
            ib = np.fromfile(fh, np.int32, n // 4) - 1
        for arr, nm in ((xs, "x"), (ys, "y"), (zs, "z")):
            arr.append(sem.read_bin(os.path.join(d, f"proc{p:06d}_{nm}.bin"))[ib])
    return np.concatenate(xs) / 1e3, np.concatenate(ys) / 1e3, np.concatenate(zs) / 1e3


def field(dirpath, name):
    return np.concatenate([sem.read_bin(os.path.join(dirpath, f"proc{p:06d}_{name}.bin"))
                           for p in range(sem.NPROC)])


def stations_xy():
    out = []
    for line in open(os.path.join(sem.SP, "inputs", "STATIONS")):
        p = line.split()
        x, y = inp.utm_km(float(p[2]), float(p[3]), C.UTM_ZONE)
        out.append((p[0], x, y))
    return out


def coast_xy():
    """Sri Lanka outline from cartopy/Natural Earth if available (optional)."""
    try:
        import cartopy.io.shapereader as shp
        geoms = shp.Reader(shp.natural_earth("10m", "physical", "land")).geometries()
        out = []
        for g in geoms:
            b = g.bounds
            if b[2] < 79 or b[0] > 83 or b[3] < 5 or b[1] > 10:
                continue
            for poly in getattr(g, "geoms", [g]):
                lon, lat = (np.asarray(v) for v in poly.exterior.xy)
                bb = C.DL_BOX
                keep = ((lon >= bb["minlongitude"] - 0.5) & (lon <= bb["maxlongitude"] + 0.5) &
                        (lat >= bb["minlatitude"] - 0.5) & (lat <= bb["maxlatitude"] + 0.5))
                if keep.sum() < 3:
                    continue
                xy = np.array([inp.utm_km(la, lo, C.UTM_ZONE) for lo, la in zip(lon, lat)])
                xy[~keep] = np.nan
                out.append(xy)
        return out
    except Exception:
        return []


def slices(vals, depths, title, out, cmap="RdBu_r", sym=True, label="", model="m00"):
    x, y, z = points(model)
    sta = stations_xy()
    coast = coast_xy()
    gx = np.linspace(x.min(), x.max(), 160)
    gy = np.linspace(y.min(), y.max(), 200)
    GX, GY = np.meshgrid(gx, gy)
    n = len(depths)
    fig, axs = plt.subplots(1, n, figsize=(3.6 * n, 4.6), constrained_layout=True)
    axs = np.atleast_1d(axs)
    for ax, dep in zip(axs, depths):
        zl = np.unique(np.round(z, 2))
        z0 = zl[np.argmin(np.abs(zl + dep))]
        m = np.abs(z - z0) < 0.05
        G = griddata((x[m], y[m]), vals[m], (GX, GY), method="linear")
        v = np.nanmax(np.abs(G)) if sym else None
        im = ax.pcolormesh(GX, GY, G, cmap=cmap, shading="auto",
                           vmin=-v if sym else None, vmax=v if sym else None)
        for c in coast:
            ax.plot(c[:, 0], c[:, 1], "k", lw=0.6)
        ax.plot([s[1] for s in sta], [s[2] for s in sta], "k^", ms=3)
        ax.set_xlim(x.min(), x.max())
        ax.set_ylim(y.min(), y.max())
        ax.set_title(f"{-z0:.1f} km")
        ax.set_aspect("equal")
        ax.set_xlabel("UTM44 x (km)")
        fig.colorbar(im, ax=ax, shrink=0.7, label=label)
    axs[0].set_ylabel("UTM44 y (km)")
    fig.suptitle(title)
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print("->", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["kernel", "model", "checker", "dt", "snr"])
    ap.add_argument("--kdir")
    ap.add_argument("--name", default="beta_kernel_smooth")
    ap.add_argument("--model")
    ap.add_argument("--ref", default="m00")
    ap.add_argument("--meas")
    ap.add_argument("--band", default="15-30s")
    ap.add_argument("--out")
    a = ap.parse_args()
    os.makedirs(C.FIG, exist_ok=True)
    if a.cmd == "kernel":
        k = field(a.kdir, a.name)
        slices(k, [5, 15, 25, 40], f"{a.name} ({os.path.basename(a.kdir)})",
               a.out or os.path.join(C.FIG, f"kernel_{os.path.basename(a.kdir)}.png"), label="K (s^2/m^3)")
    elif a.cmd == "model":
        md = os.path.join(sem.SP, "models")
        v = 100 * np.log(field(os.path.join(md, a.model), "vs") / field(os.path.join(md, a.ref), "vs"))
        slices(v, [5, 15, 25, 40], f"dln vs (%) {a.model} vs {a.ref}",
               a.out or os.path.join(C.FIG, f"model_{a.model}.png"), label="dln vs (%)")
    elif a.cmd == "checker":
        md = os.path.join(sem.SP, "models")
        ref = field(os.path.join(md, "m00"), "vs")
        t = 100 * np.log(field(os.path.join(md, "chk_true"), "vs") / ref)
        r = 100 * np.log(field(os.path.join(md, a.model), "vs") / ref)
        slices(t, [10, 25], "checkerboard: true dln vs (%)",
               os.path.join(C.FIG, "checker_true.png"), label="%")
        slices(r, [10, 25], f"checkerboard: recovered dln vs (%), {a.model}",
               a.out or os.path.join(C.FIG, f"checker_recovered_{a.model}.png"), label="%")
    elif a.cmd == "dt":
        rows = sum((list(csv.DictReader(open(f))) for f in
                    glob.glob(os.path.join(C.REPORT, "meas", a.meas, f"*_{a.band}.csv"))), [])
        used = [r for r in rows if r["status"] == "used"]
        dt = np.array([float(r["dt_s"]) for r in used])
        dk = np.array([float(r["dist_km"]) for r in used])
        st = {s[0]: (s[1], s[2]) for s in stations_xy()}
        fig, axs = plt.subplots(1, 3, figsize=(14, 4.4), constrained_layout=True)
        axs[0].hist(dt, bins=30, color="0.4")
        axs[0].set_xlabel("dt = T_obs - T_syn (s)")
        axs[0].set_title(f"{a.meas} {a.band}: n={len(dt)}, mean {dt.mean():.2f}, rms {np.sqrt(np.mean(dt**2)):.2f} s")
        axs[1].plot(dk, dt, "k.", ms=3)
        axs[1].axhline(0, color="r", lw=0.5)
        axs[1].set_xlabel("distance (km)")
        axs[1].set_ylabel("dt (s)")
        v = np.abs(dt).max() if len(dt) else 1
        for r, d in zip(used, dt):
            A, B = st[r["master"].split(".")[1]], st[r["rec"].split(".")[1]]
            axs[2].plot([A[0], B[0]], [A[1], B[1]], color=plt.cm.RdBu_r(0.5 + 0.5 * d / v), lw=0.8)
        axs[2].plot([s[0] for s in st.values()], [s[1] for s in st.values()], "k^", ms=3)
        for c in coast_xy():
            axs[2].plot(c[:, 0], c[:, 1], "k", lw=0.5)
        axs[2].set_aspect("equal")
        axs[2].set_title("paths coloured by dt (red = data late = model fast)")
        out = a.out or os.path.join(C.FIG, f"dt_{a.meas}_{a.band}.png")
        fig.savefig(out, dpi=110)
        print("->", out)
    elif a.cmd == "snr":
        rows = list(csv.DictReader(open(os.path.join(C.REPORT, "egf_qc.csv"))))
        fig, axs = plt.subplots(1, len(C.BANDS), figsize=(4.5 * len(C.BANDS), 4), constrained_layout=True)
        for ax, (b, (tmin, tmax)) in zip(axs, C.BANDS.items()):
            d = np.array([float(r["dist_km"]) for r in rows])
            s = np.array([float(r[f"snr_{b}"]) for r in rows])
            k = np.array([int(r[f"keep_{b}"]) for r in rows]).astype(bool)
            ax.semilogy(d[~k], s[~k], ".", color="0.6", ms=3, label="rejected")
            ax.semilogy(d[k], s[k], "k.", ms=4, label=f"kept ({k.sum()})")
            ax.axhline(C.SNR_MIN, color="r", lw=0.6)
            ax.axvline(C.MIN_DIST_WAVELENGTHS * 3.5 * tmax, color="b", lw=0.6)
            ax.set_title(b)
            ax.set_xlabel("distance (km)")
            ax.legend(fontsize=7)
        axs[0].set_ylabel("SNR")
        out = os.path.join(C.FIG, "snr_vs_distance.png")
        fig.savefig(out, dpi=110)
        print("->", out)


if __name__ == "__main__":
    main()
