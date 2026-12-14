#!/usr/bin/env python3
"""Preprocess day-long vertical records and compute ZZ noise cross-correlations
for every station pair; stack over days.

Per station-day:  merge -> per segment: demean, taper, low-pass, resample to
C.FS on a common day grid -> remove response (velocity) -> temporal
normalisation by running absolute mean of a 15-50 s band-passed copy ->
1-h windows (50 % overlap) -> spectral whitening in C.WHITEN_BAND.
Per day and pair: mean of window CCFs (only windows present at both stations).
Final: linear stack of daily CCFs (each day weighted equally).

Run:
    python3 02_xcorr.py --nproc 16
Outputs:
    data/xcorr/daily/<YYYY-MM-DD>.npz   per-day CCFs (all pairs)  [for bootstrap]
    data/xcorr/stack/<A>__<B>.npz       final stack per pair, with metadata
    data/xcorr/stations.csv             station coordinates used
Lag convention: positive lag = energy arriving at B after A (A is the
"virtual source" for the causal side).
"""
import argparse
import csv
import glob
import os
from collections import defaultdict
from itertools import combinations
from multiprocessing import Pool

import numpy as np
from obspy import UTCDateTime, read, read_inventory
from obspy.geodetics import gps2dist_azimuth
from scipy.signal import butter, sosfiltfilt

import config as C

NDAY = int(86400 * C.FS)
NWIN = int(C.WIN_LEN * C.FS)
NSTEP = int(C.WIN_STEP * C.FS)
NLAG = int(C.MAX_LAG * C.FS)
NFFT = int(2 ** np.ceil(np.log2(NWIN + NLAG + 1)))
FREQ = np.fft.rfftfreq(NFFT, 1.0 / C.FS)


def band_taper(freq, f1, f2, frac=0.15):
    """Cosine-tapered box between f1 and f2."""
    w = np.zeros_like(freq)
    df = frac * (f2 - f1)
    inside = (freq >= f1) & (freq <= f2)
    w[inside] = 1.0
    lo = (freq >= f1 - df) & (freq < f1)
    hi = (freq > f2) & (freq <= f2 + df)
    w[lo] = 0.5 * (1 - np.cos(np.pi * (freq[lo] - (f1 - df)) / df))
    w[hi] = 0.5 * (1 + np.cos(np.pi * (freq[hi] - f2) / df))
    return w


WHITEN_W = band_taper(FREQ, *C.WHITEN_BAND)
SOS_TN = butter(4, [C.TNORM_BAND[0], C.TNORM_BAND[1]], btype="band",
                fs=C.FS, output="sos")


def load_inventories():
    inv = {}
    for f in glob.glob(os.path.join(C.STAXML, "*.xml")):
        inv[os.path.basename(f)[:-4]] = read_inventory(f)
    return inv


def station_day(files, inv, day0):
    """Return a NaN-gapped velocity trace on the day grid, or None."""
    st = read(files[0]) if len(files) == 1 else sum((read(f) for f in files[1:]), read(files[0]))
    st.merge(method=1, fill_value=None)
    tr = st[0]
    out = np.full(NDAY, np.nan)
    segs = tr.split() if np.ma.isMaskedArray(tr.data) else st
    for seg in segs:
        if seg.stats.endtime - seg.stats.starttime < 3600:
            continue
        seg = seg.copy()
        seg.data = seg.data.astype(np.float64)
        seg.detrend("demean")
        seg.detrend("linear")
        seg.taper(0.05, max_length=300)
        seg.filter("lowpass", freq=C.ANTIALIAS_HZ, corners=6, zerophase=True)
        # resample onto exact day grid samples inside this segment
        t0 = max(seg.stats.starttime, day0)
        i0 = int(np.ceil((t0 - day0) * C.FS))
        t_last = min(seg.stats.endtime, day0 + 86400 - 1.0 / C.FS)
        i1 = int(np.floor((t_last - day0) * C.FS))
        if i1 - i0 < 3600 * C.FS:
            continue
        seg.interpolate(C.FS, method="lanczos", a=20,
                        starttime=day0 + i0 / C.FS, npts=i1 - i0 + 1)
        try:
            seg.remove_response(inventory=inv, output="VEL",
                                pre_filt=C.PRE_FILT, water_level=None)
        except Exception as e:  # missing response epoch etc.
            print(f"  response fail {seg.id} {day0.date}: {e}", flush=True)
            continue
        out[i0:i0 + seg.stats.npts] = seg.data[: NDAY - i0]
    return None if np.isfinite(out).sum() < 3 * 3600 * C.FS else out


def running_abs_mean(x, half):
    k = np.ones(2 * half + 1) / (2 * half + 1)
    return np.convolve(np.abs(x), k, mode="same")


def spectra(x):
    """Temporal normalisation, windowing, whitening -> {win_index: rfft}."""
    good = np.isfinite(x)
    x0 = np.where(good, x, 0.0)
    xf = sosfiltfilt(SOS_TN, x0)
    w = running_abs_mean(xf, int(C.TNORM_HALFWIN * C.FS))
    w[w <= 0] = np.inf
    xn = np.where(good, x0 / w, 0.0)
    # clip residual spikes
    s = np.std(xn[good]) if good.any() else 1.0
    xn = np.clip(xn, -10 * s, 10 * s)
    taper = np.hanning(int(0.1 * NWIN))
    tap = np.ones(NWIN)
    h = len(taper) // 2
    tap[:h] = taper[:h]
    tap[-h:] = taper[-h:]
    out = {}
    for k, i in enumerate(range(0, NDAY - NWIN + 1, NSTEP)):
        if good[i:i + NWIN].mean() < C.MIN_FILL:
            continue
        seg = xn[i:i + NWIN] - xn[i:i + NWIN].mean()
        X = np.fft.rfft(seg * tap, NFFT)
        amp = np.abs(X)
        amp[amp == 0] = 1.0
        out[k] = (X / amp * WHITEN_W).astype(np.complex64)
    return out


def do_day(args):
    day_str, groups, pairs = args
    day0 = UTCDateTime(day_str)
    inv = load_inventories()
    spec = {}
    for key, files in groups.items():
        if key not in inv:
            continue
        try:
            x = station_day(files, inv[key], day0)
        except Exception as e:
            print(f"  fail {key} {day_str}: {e}", flush=True)
            continue
        if x is not None:
            spec[key] = spectra(x)
    res = {}
    for a, b in pairs:
        if a not in spec or b not in spec:
            continue
        common = sorted(set(spec[a]) & set(spec[b]))
        if not common:
            continue
        acc = np.zeros(NFFT // 2 + 1, dtype=np.complex128)
        for k in common:
            acc += np.conj(spec[a][k]) * spec[b][k]
        cc = np.fft.irfft(acc / len(common), NFFT)
        cc = np.concatenate([cc[-NLAG:], cc[:NLAG + 1]])
        res[f"{a}__{b}"] = (cc.astype(np.float32), len(common))
    os.makedirs(os.path.join(C.XCORR, "daily"), exist_ok=True)
    np.savez_compressed(os.path.join(C.XCORR, "daily", f"{day_str}.npz"),
                        **{k: v[0] for k, v in res.items()},
                        **{f"nwin__{k}": v[1] for k, v in res.items()})
    print(f"{day_str}: {len(spec)} stations, {len(res)} pairs", flush=True)
    return day_str


def coords():
    out = {}
    for f in glob.glob(os.path.join(C.STAXML, "*.xml")):
        inv = read_inventory(f)
        s = inv[0][0]
        out[f"{inv[0].code}.{s.code}"] = (s.latitude, s.longitude, s.elevation)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nproc", type=int, default=8)
    ap.add_argument("--redo", action="store_true", help="recompute existing days")
    a = ap.parse_args()

    by_day = defaultdict(lambda: defaultdict(list))
    for f in glob.glob(os.path.join(C.RAW, "*.mseed")):
        b = os.path.basename(f)
        key = ".".join(b.split("__")[0].split(".")[:2])
        day = b.split("__")[1][:8]
        day = f"{day[:4]}-{day[4:6]}-{day[6:8]}"
        by_day[day][key].append(f)
    xy = coords()
    keys = sorted(xy)
    pairs = list(combinations(keys, 2))
    print(f"{len(keys)} stations, {len(pairs)} pairs, {len(by_day)} days, "
          f"NFFT={NFFT}", flush=True)
    os.makedirs(C.XCORR, exist_ok=True)
    with open(os.path.join(C.XCORR, "stations.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["key", "lat", "lon", "elev_m"])
        for k in keys:
            w.writerow([k, *xy[k]])

    todo = []
    for d in sorted(by_day):
        done = os.path.join(C.XCORR, "daily", f"{d}.npz")
        if a.redo or not os.path.exists(done):
            todo.append((d, dict(by_day[d]), pairs))
    with Pool(a.nproc) as pool:
        for _ in pool.imap_unordered(do_day, todo):
            pass

    # stack
    sdir = os.path.join(C.XCORR, "stack")
    os.makedirs(sdir, exist_ok=True)
    acc = {}
    nd = defaultdict(int)
    nw = defaultdict(int)
    for f in sorted(glob.glob(os.path.join(C.XCORR, "daily", "*.npz"))):
        z = np.load(f)
        for k in z.files:
            if k.startswith("nwin__"):
                nw[k[6:]] += int(z[k])
                continue
            acc[k] = acc.get(k, 0) + z[k].astype(np.float64)
            nd[k] += 1
    lags = np.arange(-NLAG, NLAG + 1) / C.FS
    for k, cc in acc.items():
        A, B = k.split("__")
        dist, az, baz = gps2dist_azimuth(xy[A][0], xy[A][1], xy[B][0], xy[B][1])
        np.savez(os.path.join(sdir, f"{k}.npz"), lags=lags, ccf=cc / nd[k],
                 ndays=nd[k], nwin=nw[k], dist_km=dist / 1e3, az=az, baz=baz,
                 a=A, b=B, a_xy=xy[A], b_xy=xy[B], fs=C.FS)
    print(f"stacked {len(acc)} pairs -> {sdir}")


if __name__ == "__main__":
    main()
