#!/usr/bin/env python3
"""Markdown tables for NIGHT1_REPORT.md from $ANAT_ROOT/reports (no hand-typed numbers).

  python3 09_report_tables.py iters      iterations table (data and checkerboard)
  python3 09_report_tables.py eval       misfit of selected models in every band (from 'evaluate' runs)
  python3 09_report_tables.py checker [c03]  checkerboard recovery inside the station hull (corr, gain)
  python3 09_report_tables.py models     vs statistics of each accepted model (mean/min/max dln vs by depth)
"""
import csv
import glob
import os
import sys

import numpy as np

import config as C
import sem


def iters():
    rows = list(csv.DictReader(open(os.path.join(C.REPORT, "inversion_log.csv"))))
    for prefix, title in (("m", "Data inversion"), ("c", "Checkerboard (synthetic data)")):
        rr = [r for r in rows if r["prefix"] == prefix]
        if not rr:
            continue
        print(f"\n**{title}**\n")
        print("| it | band | from -> to | step (max dln vs) | chi before (n) | chi after (n) | "
              "chi common before -> after | dt RMS before -> after (s) | accepted | time |")
        print("|---|---|---|---|---|---|---|---|---|---|")
        for r in rr:
            ok = r["accepted"] == "True"
            f = lambda k, p=2: f"{float(r[k]):.{p}f}" if r[k] not in ("", "nan") else "-"
            print(f"| {r['iter']} | {r['band']} | {r['from_model']} -> {r['to_model'] or '-'} | "
                  f"{float(r['step']) * 100:.2f} % | {f('chi0')} ({r['n0']}) | "
                  f"{f('chi1') if ok else '-'} ({r['n1']}) | "
                  f"{f('chi_common0') if ok else '-'} -> {f('chi_common1') if ok else '-'} | "
                  f"{f('dt_rms0', 3)} -> {f('dt_rms1', 3) if ok else '-'} | {'yes' if ok else 'no'} | {r['time']} |")


def evaluate():
    print("| model | band | n used | chi (s^2) | chi/n | mean dt (s) | dt RMS (s) |")
    print("|---|---|---|---|---|---|---|")
    for f in sorted(glob.glob(os.path.join(C.REPORT, "meas", "eval_*"))):
        tag = os.path.basename(f)
        model, band = tag[len("eval_"):].rsplit("_", 1)
        rows = sum((list(csv.DictReader(open(x))) for x in glob.glob(os.path.join(f, "*.csv"))), [])
        used = [r for r in rows if r["status"] == "used"]
        dt = np.array([float(r["dt_s"]) for r in used])
        if not len(dt):
            continue
        print(f"| {model} | {band} | {len(dt)} | {0.5 * np.sum(dt ** 2):.2f} | {0.5 * np.mean(dt ** 2):.3f} | "
              f"{dt.mean():+.2f} | {np.sqrt(np.mean(dt ** 2)):.2f} |")


def models():
    md = os.path.join(sem.SP, "models")
    d = os.path.join(sem.SP, "db", "m00", "DATABASES_MPI")
    z = []
    for p in range(sem.NPROC):
        with open(os.path.join(d, f"proc{p:06d}_ibool.bin"), "rb") as fh:
            n = np.fromfile(fh, np.int32, 1)[0]
            ib = np.fromfile(fh, np.int32, n // 4) - 1
        z.append(sem.read_bin(os.path.join(d, f"proc{p:06d}_z.bin"))[ib])
    z = -np.concatenate(z) / 1e3
    ref = np.concatenate([sem.read_bin(os.path.join(md, "m00", f"proc{p:06d}_vs.bin")) for p in range(sem.NPROC)])
    names = sorted(os.path.basename(x) for x in glob.glob(os.path.join(md, "m[0-9][0-9]"))) + \
        sorted(os.path.basename(x) for x in glob.glob(os.path.join(md, "c[0-9][0-9]")))
    print("| model | 0-10 km | 10-20 km | 20-36 km | 36-80 km | overall min / max dln vs |")
    print("|---|---|---|---|---|---|")
    for nm in names:
        v = np.concatenate([sem.read_bin(os.path.join(md, nm, f"proc{p:06d}_vs.bin")) for p in range(sem.NPROC)])
        dl = 100 * np.log(v / ref)
        cells = []
        for a, b in ((0, 10), (10, 20), (20, 36), (36, 80)):
            m = (z >= a) & (z < b)
            cells.append(f"{dl[m].mean():+.2f} ({dl[m].max():+.1f})")
        print(f"| {nm} | " + " | ".join(cells) + f" | {dl.min():+.1f} / {dl.max():+.1f} % |")
    print("\nCells: mean dln vs over the whole domain in that depth range (max in brackets), % vs m00.")


def checker(model="c03"):
    """True vs recovered dln vs at GLL points inside the convex hull of the stations."""
    import importlib.util
    from matplotlib.path import Path
    from scipy.spatial import ConvexHull
    spec = importlib.util.spec_from_file_location("f7", os.path.join(os.path.dirname(os.path.abspath(__file__)), "07_figures.py"))
    f7 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(f7)
    x, y, z = f7.points("m00")
    vs = lambda m: f7.field(os.path.join(sem.SP, "models", m), "vs")
    v0 = vs("m00")
    t, r = vs("chk_true") / v0 - 1, vs(model) / v0 - 1
    st = np.array([(a, b) for _, a, b in f7.stations_xy()])
    inside = Path(st[ConvexHull(st).vertices]).contains_points(np.c_[x, y])
    print(f"| depth | correlation | gain (lsq amplitude ratio) | RMS recovered | RMS true |")
    print("|---|---|---|---|---|")
    for lo, hi in ((0, 10), (10, 20), (20, 36), (36, 80)):
        m = inside & (-z >= lo) & (-z < hi)
        tt, rr = t[m], r[m]
        print(f"| {lo}-{hi} km | {np.corrcoef(tt, rr)[0, 1]:.2f} | {(tt @ rr) / (tt @ tt):.2f} | "
              f"{rr.std() * 100:.2f} % | {tt.std() * 100:.2f} % |")
    print(f"\nPoints inside the station hull: {inside.mean() * 100:.0f} % of all GLL points.")


if __name__ == "__main__":
    {"iters": iters, "eval": evaluate, "models": models, "checker": checker}[sys.argv[1]](*sys.argv[2:])
