#!/usr/bin/env python3
"""Driver for stages S5-S8 of RUN_TONIGHT.md (noise adjoint tomography, Night 1).

Runs SPECFEM through sem.py, measurements through 05_measure_adjoint.py.
Up to MAX_CONC simulations at once, each on sem.NPROC MPI ranks (CPU).

Subcommands
  pairing   --master K                 S5: 4 EGF/synthetic pairings for one master
  misfit    --model m00 --band B       S5: forward all masters + measure
  kernel    --model m00 --band B       S6: forward(save) + adjoint all masters, sum, smooth
  signcheck --model m00 --band B --n 4 S6: finite-difference check of the kernel
  iterate   --start m00 --band B --niter 3
  checker                              S8: synthetic checkerboard test
Common: --egf egf_dS|egf_S --syn semd|semv, --obs-root (synthetic data root, S8).
All results are appended to $ANAT_ROOT/reports/inversion_log.csv and JSON files.
"""
import argparse
import csv
import glob
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import config as C
import sem

HERE = os.path.dirname(os.path.abspath(__file__))
MAX_CONC = 8                      # 8 x 4 ranks = 32 of 48 cores (>= 25 % left free)
GLLW = np.array([0.1, 49 / 90, 32 / 45, 49 / 90, 0.1])   # GLL weights, NGLL = 5
RUNS = os.path.join(sem.SP, "runs")
MODELS = os.path.join(sem.SP, "models")
KERN = os.path.join(sem.SP, "kernels")
LOG = os.path.join(C.REPORT, "inversion_log.csv")
TAGP = ""                         # run/measurement tag prefix ("chk_" for the checkerboard)


def now():
    return time.strftime("%H:%M:%S")


def say(*a):
    print(f"[{now()}]", *a, flush=True)


def masters():
    with open(os.path.join(sem.SP, "inputs", "masters.csv")) as fh:
        return [r["key"] for r in csv.DictReader(fh)]


def pmap(fn, items):
    with ThreadPoolExecutor(MAX_CONC) as ex:
        return list(ex.map(fn, items))


# ---------------------------------------------------------------- simulations
def _forward_one(model, tag, m, save_forward):
    d = os.path.join(RUNS, tag, m)
    if os.path.exists(os.path.join(d, "done_fwd")):
        return d
    if os.path.exists(d):
        shutil.rmtree(d)
    sem.forward(model, tag, m, save_forward)
    open(os.path.join(d, "done_fwd"), "w").close()
    return d


def forward_all(model, tag, ms, save_forward=False):
    t0 = time.time()
    pmap(lambda m: _forward_one(model, tag, m, save_forward), ms)
    say(f"forward {tag}: {len(ms)} masters in {time.time() - t0:.0f} s")


def syn_dir(tag, m):
    d = os.path.join(RUNS, tag, m)
    f = os.path.join(d, "OUTPUT_FILES_fwd")
    return f if os.path.isdir(f) else os.path.join(d, "OUTPUT_FILES")


def measure_all(tag, band, mtag, ms, adj=False, egf="egf_dS", syn="semd", obs_root=None):
    """Run 05 for every master; return list of row dicts (with 'chi' per master)."""
    def one(m):
        cmd = [sys.executable, os.path.join(HERE, "05_measure_adjoint.py"), "--master", m,
               "--band", band, "--syn-dir", syn_dir(tag, m), "--egf", egf, "--syn", syn,
               "--tag", mtag]
        if adj:
            cmd += ["--adj-dir", os.path.join(RUNS, tag, m, "SEM")]
        else:
            cmd += ["--measure-only"]
        if obs_root:
            cmd += ["--obs-syn-dir", syn_dir(obs_root, m)]
        r = subprocess.run(cmd, capture_output=True, text=True, cwd=HERE)
        if r.returncode:
            raise RuntimeError(r.stderr[-2000:])
        return r.stdout
    pmap(one, ms)
    rows = []
    for m in ms:
        f = os.path.join(C.REPORT, "meas", mtag, f"{m}_{band}.csv")
        if os.path.exists(f):
            rows += list(csv.DictReader(open(f)))
    return rows


def chi_of(rows, pairs=None):
    used = [r for r in rows if r["status"] == "used"]
    if pairs is not None:
        used = [r for r in used if (r["master"], r["rec"]) in pairs]
    dt = np.array([float(r["dt_s"]) for r in used])
    return dict(chi=float(0.5 * np.sum(dt ** 2)), n=len(dt),
                dt_rms=float(np.sqrt(np.mean(dt ** 2))) if len(dt) else float("nan"),
                dt_mean=float(np.mean(dt)) if len(dt) else float("nan"))


def used_pairs(rows):
    return {(r["master"], r["rec"]) for r in rows if r["status"] == "used"}


def _adjoint_one(tag, m):
    d = os.path.join(RUNS, tag, m)
    if os.path.exists(os.path.join(d, "done_adj")):
        return
    if not glob.glob(os.path.join(d, "SEM", "*.adj")):
        return
    sem.adjoint(tag, m)
    open(os.path.join(d, "done_adj"), "w").close()
    for f in glob.glob(os.path.join(d, "DATABASES_MPI", "proc*_absorb_field.bin")) + \
            glob.glob(os.path.join(d, "DATABASES_MPI", "proc*_save_forward_arrays.bin")):
        os.remove(f)


def measure_all_one(tag, band, mtag, m, egf, syn, obs_root):
    """05 for one master, writing adjoint sources (skipped if the adjoint is already done)."""
    d = os.path.join(RUNS, tag, m)
    if os.path.exists(os.path.join(d, "done_adj")) and \
            os.path.exists(os.path.join(C.REPORT, "meas", mtag, f"{m}_{band}.csv")):
        return
    cmd = [sys.executable, os.path.join(HERE, "05_measure_adjoint.py"), "--master", m,
           "--band", band, "--syn-dir", syn_dir(tag, m), "--egf", egf, "--syn", syn,
           "--tag", mtag, "--adj-dir", os.path.join(d, "SEM")]
    if obs_root:
        cmd += ["--obs-syn-dir", syn_dir(obs_root, m)]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=HERE)
    if r.returncode:
        raise RuntimeError(r.stderr[-2000:])


def collect_rows(tag, band, ms):
    rows = []
    for m in ms:
        f = os.path.join(C.REPORT, "meas", tag, f"{m}_{band}.csv")
        if os.path.exists(f):
            rows += list(csv.DictReader(open(f)))
    return rows


def adjoint_all(tag, ms):
    t0 = time.time()

    def one(m):
        d = os.path.join(RUNS, tag, m)
        if os.path.exists(os.path.join(d, "done_adj")):
            return
        if not glob.glob(os.path.join(d, "SEM", "*.adj")):
            return
        sem.adjoint(tag, m)
        open(os.path.join(d, "done_adj"), "w").close()
        # absorbing-boundary and forward-state files are large; not needed after
        for f in glob.glob(os.path.join(d, "DATABASES_MPI", "proc*_absorb_field.bin")) + \
                glob.glob(os.path.join(d, "DATABASES_MPI", "proc*_save_forward_arrays.bin")):
            os.remove(f)
    pmap(one, ms)
    say(f"adjoint {tag}: {len(ms)} masters in {time.time() - t0:.0f} s")


# ---------------------------------------------------------------- kernels / models
def nprocs():
    return sem.NPROC


def volume_weights(model):
    """GLL quadrature weight x Jacobian at every GLL point (regular box elements)."""
    d = os.path.join(sem.SP, "db", model, "DATABASES_MPI")
    out = []
    for p in range(nprocs()):
        ib = sem_read_int(os.path.join(d, f"proc{p:06d}_ibool.bin")) - 1
        x = sem.read_bin(os.path.join(d, f"proc{p:06d}_x.bin"))
        y = sem.read_bin(os.path.join(d, f"proc{p:06d}_y.bin"))
        z = sem.read_bin(os.path.join(d, f"proc{p:06d}_z.bin"))
        ib = ib.reshape(-1, 5, 5, 5)            # (nspec, k, j, i)
        lx = np.abs(x[ib[:, 0, 0, 4]] - x[ib[:, 0, 0, 0]])
        ly = np.abs(y[ib[:, 0, 4, 0]] - y[ib[:, 0, 0, 0]])
        lz = np.abs(z[ib[:, 4, 0, 0]] - z[ib[:, 0, 0, 0]])
        jac = lx * ly * lz / 8.0
        w3 = GLLW[:, None, None] * GLLW[None, :, None] * GLLW[None, None, :]
        out.append((jac[:, None, None, None] * w3[None]).ravel())
    return out


def sem_read_int(path):
    with open(path, "rb") as fh:
        n = np.fromfile(fh, dtype=np.int32, count=1)[0]
        return np.fromfile(fh, dtype=np.int32, count=n // 4)


def sum_kernels(tag, ms, out, names=("beta_kernel", "alpha_kernel", "rho_kernel")):
    os.makedirs(out, exist_ok=True)
    nused = 0
    for name in names:
        for p in range(nprocs()):
            acc = None
            for m in ms:
                f = os.path.join(RUNS, tag, m, "DATABASES_MPI", f"proc{p:06d}_{name}.bin")
                if not os.path.exists(f):
                    continue
                k = sem.read_bin(f).astype(np.float64)
                acc = k if acc is None else acc + k
                if name == names[0] and p == 0:
                    nused += 1
            sem.write_bin(os.path.join(out, f"proc{p:06d}_{name}.bin"), acc)
    return nused


def smooth(model, kdir, name="beta_kernel"):
    d = os.path.join(sem.SP, "db", model)
    sem.sh(f"mpirun -np {sem.NPROC} {sem.BIN}/xsmooth_sem {C.SMOOTH_H_KM * 1000:.0f} "
           f"{C.SMOOTH_V_KM * 1000:.0f} {name} {kdir}/ {kdir}/ .false.",
           d, os.path.join(kdir, "smooth.log"))


def read_field(dirpath, name):
    return [sem.read_bin(os.path.join(dirpath, f"proc{p:06d}_{name}.bin")).astype(np.float64)
            for p in range(nprocs())]


def write_model(name, vs, vp, rho):
    d = os.path.join(MODELS, name)
    if os.path.exists(d):
        raise FileExistsError(d)     # never overwrite a model
    os.makedirs(d)
    for p in range(nprocs()):
        sem.write_bin(os.path.join(d, f"proc{p:06d}_vs.bin"), vs[p])
        sem.write_bin(os.path.join(d, f"proc{p:06d}_vp.bin"), vp[p])
        sem.write_bin(os.path.join(d, f"proc{p:06d}_rho.bin"), rho[p])


def perturbed_model(base, name, direction, step, vs_only=False):
    """vs <- vs*exp(step*direction); vp scaled to keep vp/vs unless vs_only; rho fixed."""
    vs = read_field(os.path.join(MODELS, base), "vs")
    vp = read_field(os.path.join(MODELS, base), "vp")
    rho = read_field(os.path.join(MODELS, base), "rho")
    f = [np.exp(step * dd) for dd in direction]
    vs2 = [a * b for a, b in zip(vs, f)]
    vp2 = vp if vs_only else [a * b for a, b in zip(vp, f)]
    write_model(name, vs2, vp2, rho)
    sem.gen_db(name)


def log_row(**kw):
    new = not os.path.exists(LOG)
    with open(LOG, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(kw.keys()))
        if new:
            w.writeheader()
        w.writerow(kw)


def save_json(name, obj):
    with open(os.path.join(C.REPORT, name), "w") as fh:
        json.dump(obj, fh, indent=1, default=float)


# ---------------------------------------------------------------- stages
def stage_pairing(master, band):
    tag = "fwd_m00"
    forward_all("m00", tag, [master])
    table = []
    for egf in ("egf_S", "egf_dS"):
        for syn in ("semd", "semv"):
            rows = measure_all(tag, band, f"pairing_{egf}_{syn}", [master], egf=egf, syn=syn)
            ok = [r for r in rows if r["status"] in ("used", "low_cc")]
            cc = np.array([float(r["cc"]) for r in ok])
            dt = np.array([float(r["dt_s"]) for r in ok])
            dk = np.array([float(r["dist_km"]) for r in ok])
            slope = float(np.polyfit(dk, dt, 1)[0] * 100) if len(ok) > 2 else float("nan")
            table.append(dict(egf=egf, syn=syn, n=len(ok), median_cc=float(np.median(cc)) if len(cc) else np.nan,
                              n_used=sum(r["status"] == "used" for r in rows),
                              mean_dt=float(np.mean(dt)) if len(dt) else np.nan,
                              std_dt=float(np.std(dt)) if len(dt) else np.nan,
                              slope_s_per_100km=slope))
    for t in table:
        say(t)
    save_json(f"pairing_{master}_{band}.json", table)
    return table


def stage_misfit(model, band, egf, syn, tag=None, ms=None, obs_root=None, mtag=None):
    ms = ms or masters()
    tag = tag or f"{TAGP}fwd_{model}"
    forward_all(model, tag, ms)
    rows = measure_all(tag, band, mtag or f"{tag}_{band}", ms, egf=egf, syn=syn, obs_root=obs_root)
    s = chi_of(rows)
    say(f"misfit {model} {band}: {s}")
    return rows, s


def stage_kernel(model, band, egf, syn, tag=None, obs_root=None):
    ms = masters()
    tag = tag or f"{TAGP}kern_{model}_{band}"
    t0 = time.time()

    # pipelined per master (forward -> measure -> adjoint) so each master's Stacey
    # boundary files (~1.9 GB) are still in the page cache when the adjoint reads them
    # back in reverse order; with all forwards first, the adjoints were I/O-bound.
    def one(m):
        _forward_one(model, tag, m, True)
        measure_all_one(tag, band, tag, m, egf, syn, obs_root)
        _adjoint_one(tag, m)
    pmap(one, ms)
    rows = collect_rows(tag, band, ms)
    s = chi_of(rows)
    say(f"kernel run {tag}: forward+adjoint {len(ms)} masters in {time.time() - t0:.0f} s; misfit {s}")
    kdir = os.path.join(KERN, tag)
    n = sum_kernels(tag, ms, kdir)
    smooth(model, kdir)
    say(f"kernel {tag}: summed {n} masters, smoothed -> {kdir}")
    return rows, s, kdir


def stage_signcheck(model, band, egf, syn, kdir, rows0, n=4, obs_root=None):
    """Compare predicted and actual dchi for +-1 % vs (vp, rho fixed), n masters."""
    ms_all = sorted({r["master"] for r in rows0 if r["status"] == "used"})
    cnt = {m: sum(1 for r in rows0 if r["master"] == m and r["status"] == "used") for m in ms_all}
    ms = sorted(ms_all, key=lambda m: -cnt[m])[:n]
    tag0 = os.path.basename(kdir)
    w = volume_weights(model)
    pred = 0.0
    for m in ms:
        K = [sem.read_bin(os.path.join(RUNS, tag0, m, "DATABASES_MPI", f"proc{p:06d}_beta_kernel.bin"))
             for p in range(nprocs())]
        pred += sum(float(np.sum(k.astype(np.float64) * 0.01 * ww)) for k, ww in zip(K, w))
    ref = [r for r in rows0 if r["master"] in ms]
    p0 = used_pairs(ref)
    res = dict(masters=ms, predicted_dchi=pred, chi0=chi_of(ref)["chi"], n0=len(p0))
    for sgn, lab in ((1, "p1"), (-1, "m1")):
        name = f"{TAGP}{model}_vs{lab}pct"
        if not os.path.exists(os.path.join(MODELS, name)):
            one = [np.ones_like(x) for x in read_field(os.path.join(MODELS, model), "vs")]
            perturbed_model(model, name, one, np.log(1 + 0.01 * sgn), vs_only=True)
        rows = measure_all_after_forward(name, band, egf, syn, ms, obs_root)
        common = p0 & used_pairs(rows)
        c1 = chi_of(rows, common)["chi"]
        c0 = chi_of(ref, common)["chi"]
        res[f"dchi_{lab}"] = c1 - c0
        res[f"n_common_{lab}"] = len(common)
    res["central_dchi"] = 0.5 * (res["dchi_p1"] - res["dchi_m1"])
    res["ratio_actual_central_over_pred"] = res["central_dchi"] / pred if pred else float("nan")
    res["ratio_actual_plus_over_pred"] = res["dchi_p1"] / pred if pred else float("nan")
    say("signcheck", res)
    save_json(f"signcheck_{os.path.basename(kdir)}.json", res)
    return res


def measure_all_after_forward(model, band, egf, syn, ms, obs_root=None):
    tag = f"{TAGP}fwd_{model}"
    forward_all(model, tag, ms)
    return measure_all(tag, band, f"{tag}_{band}", ms, egf=egf, syn=syn, obs_root=obs_root)


def model_name(prefix, i):
    return f"{prefix}{i:02d}"


def stage_iterate(start, band, egf, syn, niter, prefix="m", first_index=1, obs_root=None,
                  deadline=None):
    model = start
    hist = []
    for it in range(niter):
        if deadline and time.time() > deadline:
            say("deadline reached; stopping iterations")
            break
        rows0, s0, kdir = stage_kernel(model, band, egf, syn, obs_root=obs_root)
        p0 = used_pairs(rows0)
        Ks = read_field(kdir, "beta_kernel_smooth")
        kmax = max(np.abs(k).max() for k in Ks)
        direction = [-k / kmax for k in Ks]
        trials = {}
        for step in C.STEP_TRIALS:
            name = f"{prefix}_{model}_{band}_t{int(step * 100)}"
            if not os.path.exists(os.path.join(MODELS, name)):
                perturbed_model(model, name, direction, step)
            rows = measure_all_after_forward(name, band, egf, syn, masters(), obs_root)
            common = p0 & used_pairs(rows)
            trials[step] = dict(name=name, rows=rows, common=common,
                                chi_common=chi_of(rows, common)["chi"],
                                chi0_common=chi_of(rows0, common)["chi"],
                                raw=chi_of(rows))
            say(f"  trial step {step}: chi_common {trials[step]['chi_common']:.2f} "
                f"(ref {trials[step]['chi0_common']:.2f}) raw {trials[step]['raw']}")
        # parabola through (0, chi0), (s1, chi1), (s2, chi2) on the common pairs; evaluate its
        # minimum as a third trial when it lies strictly inside (0, s2) and away from s1, s2
        s1, s2 = C.STEP_TRIALS
        c0 = s0["chi"]
        c1, c2 = trials[s1]["chi_common"], trials[s2]["chi_common"]
        A = np.array([[0, 0, 1], [s1 ** 2, s1, 1], [s2 ** 2, s2, 1]], float)
        a2, a1, _ = np.linalg.solve(A, np.array([c0, c1, c2]))
        if a2 > 0:
            xs = -a1 / (2 * a2)
            if 0.002 < xs < s2 and min(abs(xs - s1), abs(xs - s2)) > 0.0025:
                xs = round(xs, 4)
                name = f"{prefix}_{model}_{band}_tp{xs * 100:.2f}".replace(".", "p")
                if not os.path.exists(os.path.join(MODELS, name)):
                    perturbed_model(model, name, direction, xs)
                rows = measure_all_after_forward(name, band, egf, syn, masters(), obs_root)
                common = p0 & used_pairs(rows)
                trials[xs] = dict(name=name, rows=rows, common=common,
                                  chi_common=chi_of(rows, common)["chi"],
                                  chi0_common=chi_of(rows0, common)["chi"], raw=chi_of(rows))
                say(f"  parabola step {xs}: chi_common {trials[xs]['chi_common']:.2f} "
                    f"(ref {trials[xs]['chi0_common']:.2f}) raw {trials[xs]['raw']}")
        # accept best trial if it reduces misfit on the common set and keeps >=90 % of data
        best = None
        for step, tr in trials.items():
            ok = tr["chi_common"] < tr["chi0_common"] and tr["raw"]["n"] >= 0.9 * s0["n"]
            if ok and (best is None or tr["chi_common"] / tr["chi0_common"] <
                       trials[best]["chi_common"] / trials[best]["chi0_common"]):
                best = step
        if best is None:
            step = C.STEP_TRIALS[0] / 2
            name = f"{prefix}_{model}_{band}_t{step * 100:g}".replace(".", "p")
            if not os.path.exists(os.path.join(MODELS, name)):
                perturbed_model(model, name, direction, step)
            rows = measure_all_after_forward(name, band, egf, syn, masters(), obs_root)
            common = p0 & used_pairs(rows)
            tr = dict(name=name, rows=rows, common=common, chi_common=chi_of(rows, common)["chi"],
                      chi0_common=chi_of(rows0, common)["chi"], raw=chi_of(rows))
            say(f"  halved step {step}: chi_common {tr['chi_common']:.2f} (ref {tr['chi0_common']:.2f})")
            if tr["chi_common"] < tr["chi0_common"] and tr["raw"]["n"] >= 0.9 * s0["n"]:
                trials[step] = tr
                best = step
        newname = model_name(prefix, first_index + it)
        rec = dict(time=now(), band=band, iter=first_index + it, from_model=model,
                   chi0=s0["chi"], n0=s0["n"], dt_rms0=s0["dt_rms"],
                   step=best if best else 0.0, accepted=bool(best))
        if best:
            src = os.path.join(MODELS, trials[best]["name"])
            shutil.copytree(src, os.path.join(MODELS, newname))
            sem.gen_db(newname)
            tr = trials[best]
            rec.update(to_model=newname, chi1=tr["raw"]["chi"], n1=tr["raw"]["n"],
                       dt_rms1=tr["raw"]["dt_rms"], chi_common0=tr["chi0_common"],
                       chi_common1=tr["chi_common"], n_common=len(tr["common"]),
                       max_dlnvs=best)
        else:
            rec.update(to_model="", chi1=np.nan, n1=0, dt_rms1=np.nan, chi_common0=np.nan,
                       chi_common1=np.nan, n_common=0, max_dlnvs=0.0)
        log_row(prefix=prefix, **rec)
        save_json(f"iter_{prefix}{first_index + it:02d}_{band}.json", rec)
        hist.append(rec)
        say("iteration", rec)
        if not best:
            say("no misfit reduction after halving; stopping this stage")
            break
        model = newname
    return model, hist


def make_checker_model(name="chk_true", amp=0.05, cell_km=60.0):
    """+-amp checkerboard in vs (vp scaled, rho fixed) on m00, cells in UTM x/y, all depths."""
    d = os.path.join(sem.SP, "db", "m00", "DATABASES_MPI")
    vs = read_field(os.path.join(MODELS, "m00"), "vs")
    vp = read_field(os.path.join(MODELS, "m00"), "vp")
    rho = read_field(os.path.join(MODELS, "m00"), "rho")
    vs2, vp2 = [], []
    for p in range(nprocs()):
        ib = sem_read_int(os.path.join(d, f"proc{p:06d}_ibool.bin")) - 1
        x = sem.read_bin(os.path.join(d, f"proc{p:06d}_x.bin"))[ib]
        y = sem.read_bin(os.path.join(d, f"proc{p:06d}_y.bin"))[ib]
        pert = amp * np.sign(np.sin(np.pi * x / (cell_km * 1e3)) * np.sin(np.pi * y / (cell_km * 1e3)))
        vs2.append(vs[p] * (1 + pert))
        vp2.append(vp[p] * (1 + pert))
    write_model(name, vs2, vp2, rho)
    sem.gen_db(name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["pairing", "misfit", "kernel", "signcheck", "iterate", "checker",
                                    "evaluate"])
    ap.add_argument("--master")
    ap.add_argument("--model", default="m00")
    ap.add_argument("--band", default="15-30s")
    ap.add_argument("--egf", default="egf_dS")
    ap.add_argument("--syn", default="semd")
    ap.add_argument("--niter", type=int, default=3)
    ap.add_argument("--first-index", type=int, default=1)
    ap.add_argument("--prefix", default="m")
    ap.add_argument("--n", type=int, default=4)
    ap.add_argument("--obs-root", default=None, help="run tag whose synthetics are the data (S8)")
    ap.add_argument("--tagp", default="", help="prefix for run/measurement tags (e.g. chk_)")
    ap.add_argument("--deadline-ist", default=None, help="HH:MM IST; no new iteration after it")
    a = ap.parse_args()
    global TAGP
    TAGP = a.tagp
    deadline = None
    if a.deadline_ist:
        import datetime as dtm
        ist = dtm.timezone(dtm.timedelta(hours=5, minutes=30))
        nowi = dtm.datetime.now(ist)
        hh, mm = map(int, a.deadline_ist.split(":"))
        dl = nowi.replace(hour=hh, minute=mm, second=0, microsecond=0)
        if dl < nowi:
            dl += dtm.timedelta(days=1)
        deadline = dl.timestamp()
    if a.cmd == "pairing":
        stage_pairing(a.master, a.band)
    elif a.cmd == "misfit":
        rows, s = stage_misfit(a.model, a.band, a.egf, a.syn)
        save_json(f"misfit_{a.model}_{a.band}.json", s)
    elif a.cmd == "kernel":
        stage_kernel(a.model, a.band, a.egf, a.syn, obs_root=a.obs_root)
    elif a.cmd == "signcheck":
        tag = f"{TAGP}kern_{a.model}_{a.band}"
        rows0 = measure_all(tag, a.band, tag, masters(), adj=False, egf=a.egf, syn=a.syn,
                            obs_root=a.obs_root) \
            if not glob.glob(os.path.join(C.REPORT, "meas", tag, "*.csv")) else \
            sum((list(csv.DictReader(open(f))) for f in
                 glob.glob(os.path.join(C.REPORT, "meas", tag, f"*_{a.band}.csv"))), [])
        stage_signcheck(a.model, a.band, a.egf, a.syn, os.path.join(KERN, tag), rows0, a.n,
                        obs_root=a.obs_root)
    elif a.cmd == "iterate":
        stage_iterate(a.model, a.band, a.egf, a.syn, a.niter, a.prefix, a.first_index,
                      deadline=deadline)
    elif a.cmd == "evaluate":
        stage_evaluate(a.model, a.egf, a.syn)
    elif a.cmd == "checker":
        if not os.path.exists(os.path.join(MODELS, "chk_true")):
            make_checker_model()
        forward_all("chk_true", "fwd_chk_true", masters())
        stage_checker(a.band, a.egf, a.syn, a.niter, deadline)


def stage_evaluate(model, egf, syn):
    """Forward the model for all stations that are a master in any band, then measure every band
    with that band's masters (tags eval_<model>_<band>). Run only when nothing else uses masters.csv."""
    inp = os.path.join(sem.SP, "inputs")
    allm = sorted({r["key"] for b in C.BANDS
                   for r in csv.DictReader(open(os.path.join(inp, f"masters_{b}.csv")))})
    tag = f"eval_{model}"
    forward_all(model, tag, allm)
    out = {}
    for b in C.BANDS:
        shutil.copy(os.path.join(inp, f"masters_{b}.csv"), os.path.join(inp, "masters.csv"))
        ms = masters()
        rows = measure_all(tag, b, f"eval_{model}_{b}", ms, egf=egf, syn=syn)
        out[b] = chi_of(rows)
        say(f"evaluate {model} {b}: {out[b]}")
    save_json(f"evaluate_{model}.json", out)
    return out


def stage_checker(band, egf, syn, niter, deadline):
    """S8: invert synthetic data from fwd_chk_true starting at m00, same code path.
    Runs, measurements and models get the 'chk_' / 'c' prefixes, so nothing of the
    data inversion is reused or overwritten."""
    global TAGP
    TAGP = "chk_"
    model, hist = stage_iterate("m00", band, egf, syn, niter, prefix="c", first_index=1,
                                obs_root="fwd_chk_true", deadline=deadline)
    save_json("checkerboard_history.json", hist)
    return model, hist


if __name__ == "__main__":
    main()
