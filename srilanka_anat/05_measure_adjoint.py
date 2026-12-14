#!/usr/bin/env python3
"""Cross-correlation traveltime measurements between SPECFEM synthetics (one
master = virtual source) and EGFs, and the matching adjoint sources.

Convention:  dt = T_obs - T_syn  (dt > 0: data later than synthetic, i.e. the
model is too fast there).  Misfit  chi = 1/2 sum dt^2.
Derivation (perturb synthetic s -> s + ds at fixed data):
    d(dt) = int w(t) s'(t) ds(t) dt / N,   N = int w(t) s'(t)^2 dt
    => adjoint source  f(t) = d chi / d s(t) = dt * w(t) s'(t) / N
(written in forward time; SPECFEM reverses it internally).
THE SIGN MUST BE VERIFIED ONCE with the finite-difference test of stage S6
in RUN_TONIGHT.md before any model update.

Run (after the forward simulation of one master):
  python3 05_measure_adjoint.py --master 1A.SL05 --band 15-30s \
      --syn-dir specfem/run_1A.SL05/OUTPUT_FILES --egf egf_dS --syn semd \
      --adj-dir specfem/run_1A.SL05/SEM [--measure-only]
Writes: measurement CSV (reports/meas/<iter-tag>/<master>_<band>.csv),
        adjoint sources <NET>.<STA>.<CHA>.adj (all three components) unless
        --measure-only; prints total misfit for this master.
"""
import argparse
import csv
import glob
import os

import numpy as np
from scipy.signal import butter, sosfiltfilt

import config as C


def bp(x, dt, tmin, tmax):
    sos = butter(4, [1.0 / tmax, 1.0 / tmin], btype="band", fs=1.0 / dt, output="sos")
    return sosfiltfilt(sos, x)


def window(t, d_km, tmin, tmax):
    t1 = max(d_km / C.U_SIGNAL[1] - tmax / 2, 0.0)
    t2 = d_km / C.U_SIGNAL[0] + tmax / 2
    w = np.zeros_like(t)
    m = (t >= t1) & (t <= t2)
    n = m.sum()
    if n < 4:
        return w
    w[m] = np.hanning(n)
    return w


def cc_shift(obs, syn, dt, maxlag):
    """Lag (s) maximising sum obs(t+lag) syn(t); parabolic refinement."""
    n = len(obs)
    full = np.correlate(obs, syn, mode="full")       # index n-1 = zero lag
    lags = np.arange(-n + 1, n)
    m = np.abs(lags * dt) <= maxlag
    i = np.argmax(np.where(m, full, -np.inf))
    if 0 < i < len(full) - 1:
        y0, y1, y2 = full[i - 1], full[i], full[i + 1]
        den = y0 - 2 * y1 + y2
        frac = 0.5 * (y0 - y2) / den if den != 0 else 0.0
    else:
        frac = 0.0
    lag = (lags[i] + frac) * dt
    ccmax = full[i] / (np.sqrt(np.sum(obs ** 2) * np.sum(syn ** 2)) + 1e-30)
    return lag, ccmax


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", required=True)
    ap.add_argument("--band", required=True, choices=list(C.BANDS))
    ap.add_argument("--syn-dir", required=True)
    ap.add_argument("--egf", default="egf_dS", choices=["egf_S", "egf_dS"])
    ap.add_argument("--syn", default="semd", choices=["semd", "semv"])
    ap.add_argument("--adj-dir", default=None)
    ap.add_argument("--tag", default="it00")
    ap.add_argument("--cc-min", type=float, default=0.7)
    ap.add_argument("--measure-only", action="store_true")
    ap.add_argument("--obs-syn-dir", default=None,
                    help="use synthetics in this dir (same file names) as 'data' "
                         "instead of EGFs (synthetic tests, S8)")
    a = ap.parse_args()
    tmin, tmax = C.BANDS[a.band]

    keep = set()
    with open(os.path.join(C.REPORT, "egf_qc.csv")) as fh:
        for r in csv.DictReader(fh):
            if int(r[f"keep_{a.band}"]):
                keep.add(r["pair"])

    # each kept pair is measured once: from its first station (pair name A__B) when both
    # ends are masters, otherwise from whichever end is a master
    mfile = os.path.join(C.SPECFEM_RUN, "inputs", "masters.csv")
    mset = {r["key"] for r in csv.DictReader(open(mfile))} if os.path.exists(mfile) else set()

    rows, chi = [], 0.0
    syn_files = glob.glob(os.path.join(a.syn_dir, f"*.?XZ.{a.syn}"))
    if not syn_files:
        raise SystemExit(f"no *.?XZ.{a.syn} in {a.syn_dir}")
    for f in sorted(syn_files):
        net, sta, cha = os.path.basename(f).split(".")[:3]
        rec = f"{net}.{sta}"
        if rec == a.master:
            continue
        pair = f"{a.master}__{rec}" if f"{a.master}__{rec}" in keep else f"{rec}__{a.master}"
        if rec in mset and not pair.startswith(a.master + "__"):
            continue          # measured from the other master
        d_syn = np.loadtxt(f)
        t, s = d_syn[:, 0], d_syn[:, 1]
        dt = t[1] - t[0]
        adj = np.zeros_like(s)
        status = "no_pair"
        dts = ccv = np.nan
        if pair in keep:
            e = np.load(os.path.join(C.EGF, f"{pair}.npz"))
            d_km = float(e["dist_km"])
            if a.obs_syn_dir:
                obs = np.loadtxt(os.path.join(a.obs_syn_dir, os.path.basename(f)))[:, 1]
            else:
                obs = np.interp(t, e["t"], e[a.egf], left=0.0, right=0.0)
            sf, of = bp(s, dt, tmin, tmax), bp(obs, dt, tmin, tmax)
            w = window(t, d_km, tmin, tmax)
            if w.sum() > 0:
                sw, ow = sf * w, of * w
                ow *= np.abs(sw).max() / (np.abs(ow).max() + 1e-30)
                dts, ccv = cc_shift(ow, sw, dt, maxlag=tmin / 2)
                if ccv >= a.cc_min:
                    chi += 0.5 * dts ** 2
                    sdot = np.gradient(sf, dt)
                    N = np.sum(w * sdot ** 2) * dt
                    adj = dts * w * sdot / N
                    # band-limit the adjoint source the same way as the data
                    adj = bp(adj, dt, tmin, tmax)
                    status = "used"
                else:
                    status = "low_cc"
            rows.append(dict(master=a.master, rec=rec, dist_km=round(d_km, 1),
                             dt_s=round(float(dts), 3), cc=round(float(ccv), 3),
                             status=status))
        if a.adj_dir and not a.measure_only:
            os.makedirs(a.adj_dir, exist_ok=True)
            band = cha[:2]
            # SPECFEM3D 4.1.1 with the UTM projection names channels E, N, Z
            # (checked in OUTPUT_FILES: *.BXE/BXN/BXZ.semd)
            for comp, val in (("Z", adj), ("E", 0 * adj), ("N", 0 * adj)):
                np.savetxt(os.path.join(a.adj_dir, f"{net}.{sta}.{band}{comp}.adj"),
                           np.column_stack([t, val]), fmt="%14.6e")

    od = os.path.join(C.REPORT, "meas", a.tag)
    os.makedirs(od, exist_ok=True)
    out = os.path.join(od, f"{a.master}_{a.band}.csv")
    if rows:
        with open(out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    used = [r for r in rows if r["status"] == "used"]
    print(f"{a.master} {a.band}: {len(used)}/{len(rows)} used, chi={chi:.4f} s^2, "
          f"mean dt={np.mean([r['dt_s'] for r in used]) if used else float('nan'):.2f} s")
    print(f"CHI {chi:.6e}")


if __name__ == "__main__":
    main()
