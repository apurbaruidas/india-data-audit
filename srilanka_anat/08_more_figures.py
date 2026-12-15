#!/usr/bin/env python3
"""Additional report figures (Night 1).

  python3 08_more_figures.py avail                       data availability (station x day)
  python3 08_more_figures.py ccf                         full-lag record sections per band
  python3 08_more_figures.py asym --band 10-25s          causal/acausal asymmetry map + azimuth rose
  python3 08_more_figures.py paths                       kept paths per band
  python3 08_more_figures.py conv                        misfit convergence from inversion_log.csv
  python3 08_more_figures.py wave --master K --band B --tags fwd_m00,fwd_m03 [--egf egf_dS --syn semd]
                                                         EGF vs synthetics for one master
All figures go to $ANAT_ROOT/figures/.
"""
import argparse
import csv
import glob
import os
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import butter, sosfiltfilt

import config as C
import sem

HERE = os.path.dirname(os.path.abspath(__file__))
import importlib.util
_s = importlib.util.spec_from_file_location("f7", os.path.join(HERE, "07_figures.py"))
f7 = importlib.util.module_from_spec(_s)
_s.loader.exec_module(f7)


def bp(x, fs, tmin, tmax):
    sos = butter(4, [1.0 / tmax, 1.0 / tmin], btype="band", fs=fs, output="sos")
    return sosfiltfilt(sos, x)


def stations():
    out = {}
    with open(os.path.join(C.XCORR, "stations.csv")) as fh:
        for r in csv.DictReader(fh):
            x, y = f7.inp.utm_km(float(r["lat"]), float(r["lon"]), C.UTM_ZONE)
            out[r["key"]] = (x, y, float(r["lat"]), float(r["lon"]))
    return out


def mapframe(ax, st):
    for c in f7.coast_xy():
        ax.plot(c[:, 0], c[:, 1], "k", lw=0.5)
    ax.plot([v[0] for v in st.values()], [v[1] for v in st.values()], "k^", ms=4, zorder=5)
    ax.set_aspect("equal")
    ax.set_xlabel("UTM44 x (km)")
    ax.set_ylabel("UTM44 y (km)")


def fig_avail():
    from obspy import UTCDateTime
    t0 = UTCDateTime(C.T_START)
    nd = int((UTCDateTime(C.T_END) - t0) / 86400)
    have = defaultdict(set)
    for f in glob.glob(os.path.join(C.RAW, "*.mseed")):
        b = os.path.basename(f)
        k = ".".join(b.split("__")[0].split(".")[:2])
        d = UTCDateTime(b.split("__")[1])
        have[k].add(int(round((d - t0) / 86400)))
    keys = sorted(have)
    M = np.zeros((len(keys), nd))
    for i, k in enumerate(keys):
        for d in have[k]:
            if 0 <= d < nd:
                M[i, d] = 1
    # days actually used in correlation (station had >= 3 h of data that day)
    fig, ax = plt.subplots(figsize=(12, 0.22 * len(keys) + 1.5), constrained_layout=True)
    ax.imshow(M, aspect="auto", cmap="Greens", vmin=0, vmax=1.3, interpolation="nearest")
    ax.set_yticks(range(len(keys)))
    ax.set_yticklabels([f"{k} ({int(M[i].sum())})" for i, k in enumerate(keys)], fontsize=7)
    ticks = [i for i in range(nd) if (t0 + 86400 * i).day == 1]
    ax.set_xticks(ticks)
    ax.set_xticklabels([(t0 + 86400 * i).strftime("%Y-%m-%d") for i in ticks])
    ax.set_title(f"Day files available ({int(M.sum())} station-days, {len(keys)} stations)")
    out = os.path.join(C.FIG, "data_availability.png")
    fig.savefig(out, dpi=110)
    print("->", out)
    return M, keys


def load_stacks():
    out = []
    for f in sorted(glob.glob(os.path.join(C.XCORR, "stack", "*.npz"))):
        z = np.load(f)
        out.append(dict(key=os.path.basename(f)[:-4], lags=z["lags"], cc=z["ccf"], d=float(z["dist_km"]),
                        fs=float(z["fs"]), a=str(z["a"]), b=str(z["b"]), ndays=int(z["ndays"])))
    return out


def fig_ccf():
    S = load_stacks()
    for b, (tmin, tmax) in C.BANDS.items():
        fig, ax = plt.subplots(figsize=(9, 9), constrained_layout=True)
        for s in sorted(S, key=lambda s: s["d"]):
            x = bp(s["cc"], s["fs"], tmin, tmax)
            ax.plot(s["lags"], s["d"] + 5 * x / (np.abs(x).max() + 1e-30), "k", lw=0.3)
        for u in (2.5, 3.0, 3.5, 4.0):
            ax.plot([0, 350 / u], [0, 350], "r--", lw=0.6)
            ax.plot([0, -350 / u], [0, 350], "r--", lw=0.6)
            ax.text(350 / u, 352, f"{u}", color="r", fontsize=7)
        ax.set_xlim(-200, 200)
        ax.set_ylim(0, 360)
        ax.set_xlabel("lag (s)   [positive: A -> B, A = first station of pair name]")
        ax.set_ylabel("inter-station distance (km)")
        ax.set_title(f"ZZ noise cross-correlations, causal and acausal, {b} ({len(S)} pairs)")
        out = os.path.join(C.FIG, f"ccf_fulllag_{b}.png")
        fig.savefig(out, dpi=110)
        plt.close(fig)
        print("->", out)


def fig_asym(band):
    tmin, tmax = C.BANDS[band]
    S = load_stacks()
    st = stations()
    rows = []
    for s in S:
        if s["d"] < 2 * 3.5 * tmin:
            continue
        x = bp(s["cc"], s["fs"], tmin, tmax)
        t = s["lags"]
        t1 = max(s["d"] / C.U_SIGNAL[1] - tmax / 2, 0)
        t2 = s["d"] / C.U_SIGNAL[0] + tmax / 2
        pos = np.abs(x[(t >= t1) & (t <= t2)]).max()
        neg = np.abs(x[(t <= -t1) & (t >= -t2)]).max()
        A, B = st[s["a"]], st[s["b"]]
        az = np.degrees(np.arctan2(B[0] - A[0], B[1] - A[1])) % 360   # A -> B azimuth (from north)
        rows.append((s["a"], s["b"], np.log10(pos / neg), az, s["d"]))
    if not rows:
        return
    fig = plt.figure(figsize=(13, 6), constrained_layout=True)
    ax = fig.add_subplot(1, 2, 1)
    v = max(abs(r[2]) for r in rows)
    for a, b, lr, az, d in rows:
        A, B = st[a], st[b]
        # draw the path; arrow head toward where the stronger energy travelled to
        src, dst = (A, B) if lr > 0 else (B, A)
        ax.annotate("", xy=(dst[0], dst[1]), xytext=(src[0], src[1]),
                    arrowprops=dict(arrowstyle="-|>", color=plt.cm.magma_r(min(abs(lr) / v, 1)), lw=0.6,
                                    alpha=0.8))
    mapframe(ax, st)
    ax.set_title(f"{band}: direction of stronger arrival (arrow = energy propagation),\n"
                 f"colour = |log10(causal/acausal)| (max {v:.2f})")
    ax2 = fig.add_subplot(1, 2, 2, projection="polar")
    ax2.set_theta_zero_location("N")
    ax2.set_theta_direction(-1)
    # propagation azimuth of the dominant side, weighted by |log ratio|
    prop = np.array([(az if lr > 0 else (az + 180) % 360) for a, b, lr, az, d in rows])
    w = np.array([abs(lr) for a, b, lr, az, d in rows])
    bins = np.radians(np.arange(0, 361, 20))
    h, _ = np.histogram(np.radians(prop), bins=bins, weights=w)
    ax2.bar(bins[:-1] + np.radians(10), h, width=np.radians(20), color="C1", edgecolor="k")
    ax2.set_title("propagation azimuth of the stronger side\n(weighted by |log ratio|);"
                  " sources lie on the opposite side", fontsize=9)
    out = os.path.join(C.FIG, f"asymmetry_{band}.png")
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print("->", out)
    with open(os.path.join(C.REPORT, f"asymmetry_{band}.csv"), "w", newline="") as fh:
        w_ = csv.writer(fh)
        w_.writerow(["a", "b", "log10_causal_over_acausal", "az_a_to_b", "dist_km"])
        w_.writerows([(a, b, round(lr, 3), round(az, 1), round(d, 1)) for a, b, lr, az, d in rows])


def fig_paths():
    st = stations()
    rows = list(csv.DictReader(open(os.path.join(C.REPORT, "egf_qc.csv"))))
    fig, axs = plt.subplots(1, len(C.BANDS), figsize=(5 * len(C.BANDS), 6), constrained_layout=True)
    for ax, b in zip(axs, C.BANDS):
        k = [r for r in rows if int(r[f"keep_{b}"])]
        for r in k:
            A, B = r["pair"].split("__")
            ax.plot([st[A][0], st[B][0]], [st[A][1], st[B][1]], color="C0", lw=0.5, alpha=0.6)
        mapframe(ax, st)
        ax.set_title(f"{b}: {len(k)} kept paths")
    out = os.path.join(C.FIG, "paths_per_band.png")
    fig.savefig(out, dpi=110)
    print("->", out)


def fig_conv():
    """Per-band segments: chi/n and dt RMS before/after each iteration (bands use different pairs)."""
    f = os.path.join(C.REPORT, "inversion_log.csv")
    rows = list(csv.DictReader(open(f)))
    bcol = {"15-30s": "C0", "10-25s": "C2", "08-20s": "C3"}
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.2), constrained_layout=True)
    for k, (prefix, title) in enumerate((("m", "data"), ("c", "checkerboard"))):
        rr = [r for r in rows if r["prefix"] == prefix]
        x = 0
        for r in rr:
            col = bcol.get(r["band"], "k")
            ls = "-" if prefix == "m" else "--"
            ok = r["accepted"] == "True"
            y0, y1 = float(r["chi0"]) / max(int(r["n0"]), 1), (float(r["chi1"]) / max(int(r["n1"]), 1) if ok else np.nan)
            q0, q1 = float(r["dt_rms0"]), (float(r["dt_rms1"]) if ok else np.nan)
            lab = f"{title} {r['band']}"
            axs[0].plot([x, x + 1], [y0, y1], "o" + ls, color=col, alpha=1 if prefix == "m" else 0.6,
                        label=lab if lab not in [l.get_label() for l in axs[0].lines] else None)
            axs[1].plot([x, x + 1], [q0, q1], "o" + ls, color=col, alpha=1 if prefix == "m" else 0.6,
                        label=lab if lab not in [l.get_label() for l in axs[1].lines] else None)
            if prefix == "m":
                axs[0].text(x + 1, y1 if ok else y0, r["to_model"] or "rejected", fontsize=7)
            x += 1
    axs[0].set_ylabel("chi / n = mean(dt^2)/2  (s^2)")
    axs[1].set_ylabel("dt RMS (s)")
    for a in axs:
        a.set_xlabel("iteration")
        a.set_yscale("log")
        a.grid(lw=0.3, which="both")
        a.legend(fontsize=8)
    axs[0].set_title("misfit per measurement, before -> after each iteration")
    axs[1].set_title("traveltime residual RMS")
    out = os.path.join(C.FIG, "convergence.png")
    fig.savefig(out, dpi=110)
    print("->", out)


def fig_wave(master, band, tags, egf, syn, nmax=10, labels=None):
    labels = labels or tags
    tmin, tmax = C.BANDS[band]
    keep = {r["pair"] for r in csv.DictReader(open(os.path.join(C.REPORT, "egf_qc.csv")))
            if int(r[f"keep_{band}"])}
    pairs = []
    for p in keep:
        A, B = p.split("__")
        if master in (A, B):
            e = np.load(os.path.join(C.EGF, f"{p}.npz"))
            pairs.append((float(e["dist_km"]), p, B if A == master else A))
    pairs = sorted(pairs)
    if len(pairs) > nmax:
        pairs = [pairs[i] for i in np.linspace(0, len(pairs) - 1, nmax).astype(int)]
    fig, ax = plt.subplots(figsize=(10, 1.0 * len(pairs) + 2), constrained_layout=True)
    cols = ["C0", "C3", "C2", "C1"]
    for i, (d, p, rec) in enumerate(pairs):
        e = np.load(os.path.join(C.EGF, f"{p}.npz"))
        net, sta = rec.split(".")
        for j, tag in enumerate(tags):
            fs = glob.glob(os.path.join(sem.SP, "runs", tag, master, "OUTPUT_FILES*", f"{net}.{sta}.*Z.{syn}"))
            if not fs:
                continue
            s = np.loadtxt(fs[0])
            t, x = s[:, 0], s[:, 1]
            dt = t[1] - t[0]
            xs = bp(x, 1 / dt, tmin, tmax)
            if j == 0:
                o = np.interp(t, e["t"], e[egf], left=0, right=0)
                xo = bp(o, 1 / dt, tmin, tmax)
                w = f7.np.zeros_like(t)
                t1 = max(d / C.U_SIGNAL[1] - tmax / 2, 0)
                t2 = d / C.U_SIGNAL[0] + tmax / 2
                m = (t >= t1) & (t <= t2)
                ax.plot(t, i + 0.4 * xo / (np.abs(xo[m]).max() + 1e-30), "k", lw=1.2,
                        label="EGF" if i == 0 else None)
                ax.plot([t1, t1], [i - 0.4, i + 0.4], "g", lw=0.6)
                ax.plot([t2, t2], [i - 0.4, i + 0.4], "g", lw=0.6)
                mm = m
            ax.plot(t, i + 0.4 * xs / (np.abs(xs[mm]).max() + 1e-30), color=cols[j % 4], lw=0.9,
                    label=labels[j] if i == 0 else None)
        ax.text(2, i + 0.25, f"{rec} {d:.0f} km", fontsize=7)
    ax.set_xlim(0, 200)
    ax.set_yticks([])
    ax.set_xlabel("time (s)")
    ax.legend(loc="upper right", fontsize=8)
    ax.set_title(f"master {master}, {band}: EGF ({egf}) vs synthetics ({syn}); green = measurement window")
    out = os.path.join(C.FIG, f"wave_{master}_{band}_{'_'.join(tags)}.png")
    fig.savefig(out, dpi=110)
    print("->", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["avail", "ccf", "asym", "paths", "conv", "wave"])
    ap.add_argument("--band", default="10-25s")
    ap.add_argument("--master")
    ap.add_argument("--tags", default="fwd_m00")
    ap.add_argument("--labels", default=None, help="legend names, comma-separated")
    ap.add_argument("--egf", default="egf_dS")
    ap.add_argument("--syn", default="semd")
    a = ap.parse_args()
    os.makedirs(C.FIG, exist_ok=True)
    if a.cmd == "avail":
        fig_avail()
    elif a.cmd == "ccf":
        fig_ccf()
    elif a.cmd == "asym":
        fig_asym(a.band)
    elif a.cmd == "paths":
        fig_paths()
    elif a.cmd == "conv":
        fig_conv()
    elif a.cmd == "wave":
        fig_wave(a.master, a.band, a.tags.split(","), a.egf, a.syn,
                 labels=a.labels.split(",") if a.labels else None)


if __name__ == "__main__":
    main()
