#!/usr/bin/env python3
"""SPECFEM3D_Cartesian helpers for the Sri Lanka noise adjoint tomography (Night 1).

Layout under $ANAT_ROOT/specfem/:
  mesh/                 xmeshfem3D run (DATA/, OUTPUT_FILES/, DATABASES_MPI/)
  db/<model>/           xgenerate_databases run for one model (MODEL=default for m00,
                        MODEL=gll otherwise) -> DATABASES_MPI/ with proc*_external_mesh.bin
  models/<model>/       proc*_{vp,vs,rho}.bin   (never overwritten)
  runs/<tag>/<master>/  one simulation: DATA/, OUTPUT_FILES/, DATABASES_MPI/ (copy), SEM/

Uses the installed build /Data/apurba/software/specfem3d (4.1.1, built with CUDA,
run here with GPU_MODE = .false.). Templates: socal1D example of that build.
Nothing in the SPECFEM tree is modified.

CLI:
  python3 sem.py mesh                       # build mesh + m00 databases/model
  python3 sem.py run --model m00 --tag fwd_m00 --master 1A.SL01 [--save-forward]
  python3 sem.py adjoint --tag fwd_m00 --master 1A.SL01
"""
import argparse
import glob
import os
import re
import shutil
import subprocess

import numpy as np

import config as C

SPECFEM = "/Data/apurba/software/specfem3d"
BIN = os.path.join(SPECFEM, "bin")
TEMPLATE = os.path.join(SPECFEM, "EXAMPLES/applications/meshfem3D_examples/socal1D/DATA")
SP = C.SPECFEM_RUN
NPROC_XI, NPROC_ETA = 2, 2
NPROC = NPROC_XI * NPROC_ETA
NEX_XI, NEX_ETA = 24, 30            # ~14.7 x 14.7 km elements over DL_BOX (UTM 44)
# vertical layers (bottom -> top): (top-of-layer depth km, n elements, material id)
LAYERS = [(36.0, 3, 1), (20.0, 2, 2), (0.0, 3, 3)]
DT = 0.075
RECORD_S = 300.0
NSTEP = int(round(RECORD_S / DT))
HDUR = 2.0

FORCE = """FORCE  001
time shift:     0.0000
hdurorf0:       {hdur:.2f}
latorUTM:       {lat:.6f}
longorUTM:      {lon:.6f}
depth:          0.0000
source time function:            0
factor force source:             1.d15
component dir vect source E:     0.d0
component dir vect source N:     0.d0
component dir vect source Z_UP:  1.d0
"""


def set_par(text, key, val):
    pat = re.compile(rf"^({re.escape(key)}\s*=\s*)(.*)$", re.M)
    if not pat.search(text):
        raise KeyError(key)
    return pat.sub(lambda m: m.group(1) + str(val), text, count=1)


def par_file(sim_type=1, save_forward=False, model="default", local_path="./DATABASES_MPI",
             save_mesh_files=False):
    t = open(os.path.join(TEMPLATE, "Par_file")).read()
    for k, v in dict(
            SIMULATION_TYPE=sim_type, SAVE_FORWARD=f".{str(save_forward).lower()}.",
            UTM_PROJECTION_ZONE=C.UTM_ZONE, SUPPRESS_UTM_PROJECTION=".false.",
            NPROC=NPROC, NSTEP=NSTEP, DT=DT, MODEL=model,
            APPROXIMATE_OCEAN_LOAD=".false.", TOPOGRAPHY=".false.",
            ATTENUATION=".false.", ANISOTROPY=".false.",
            STACEY_ABSORBING_CONDITIONS=".true.", STACEY_INSTEAD_OF_FREE_SURFACE=".false.",
            PML_CONDITIONS=".false.", SAVE_MESH_FILES=f".{str(save_mesh_files).lower()}.",
            LOCAL_PATH=local_path, USE_FORCE_POINT_SOURCE=".true.",
            SAVE_SEISMOGRAMS_DISPLACEMENT=".true.", SAVE_SEISMOGRAMS_VELOCITY=".true.",
            NTSTEP_BETWEEN_OUTPUT_INFO=500, GPU_MODE=".false.",
            NTSTEP_BETWEEN_OUTPUT_SEISMOS=100000).items():
        t = set_par(t, k, v)
    return t


def mesh_par_file():
    t = open(os.path.join(TEMPLATE, "meshfem3D_files/Mesh_Par_file")).read()
    b = C.DL_BOX
    for k, v in dict(LATITUDE_MIN=f"{b['minlatitude']}d0", LATITUDE_MAX=f"{b['maxlatitude']}d0",
                     LONGITUDE_MIN=f"{b['minlongitude']}d0", LONGITUDE_MAX=f"{b['maxlongitude']}d0",
                     DEPTH_BLOCK_KM=f"{C.DEPTH_KM}d0", UTM_PROJECTION_ZONE=C.UTM_ZONE,
                     SUPPRESS_UTM_PROJECTION=".false.", NEX_XI=NEX_XI, NEX_ETA=NEX_ETA,
                     NPROC_XI=NPROC_XI, NPROC_ETA=NPROC_ETA, USE_REGULAR_MESH=".true.",
                     NDOUBLINGS=0, CREATE_ABAQUS_FILES=".false.", CREATE_DX_FILES=".false.",
                     CREATE_VTK_FILES=".true.", LOCAL_PATH="./DATABASES_MPI").items():
        t = set_par(t, k, v)
    # materials: id rho vp vs Qkappa Qmu aniso domain (bottom layer = material 1)
    mats = []
    for i, (top, vp, vs, rho) in enumerate(reversed(C.MODEL_1D), start=1):
        mats.append(f"{i}  {rho * 1000:.0f}  {vp * 1000:.0f}  {vs * 1000:.0f}  9999. 9999.  0  2")
    t = re.sub(r"(NMATERIALS\s*=\s*)\d+", rf"\g<1>{len(mats)}", t)
    t = re.sub(r"(#     domain_id.*\n)((?:\d.*\n)+)", lambda m: m.group(1) + "\n".join(mats) + "\n", t)
    regs, nz = [], 0
    for top, n, mid in LAYERS:
        regs.append(f"1 {NEX_XI} 1 {NEX_ETA} {nz + 1} {nz + n} {mid}")
        nz += n
    t = re.sub(r"(NREGIONS\s*=\s*)\d+", rf"\g<1>{len(regs)}", t)
    t = re.sub(r"(#NEX_XI_BEGIN.*\n)((?:\d.*\n)+)", lambda m: m.group(1) + "\n".join(regs) + "\n", t)
    return t


def interfaces(d):
    lines = [f" {len(LAYERS)}"]
    for i, (top, n, mid) in enumerate(LAYERS, start=1):
        fn = f"interface{i}.dat"
        with open(os.path.join(d, fn), "w") as fh:
            fh.write(("%d\n" % int(-top * 1000)) * 4)
        lines += [" .false. 2 2 70.d0 0.d0 20.0d0 20.0d0", f" {fn}"]
    lines += [f" {n}" for top, n, mid in LAYERS]
    with open(os.path.join(d, "interfaces.dat"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


def dummy_source(d):
    """mesher/generate_databases open DATA/FORCESOLUTION and STATIONS; give them a placeholder."""
    b = C.DL_BOX
    lat = 0.5 * (b["minlatitude"] + b["maxlatitude"])
    lon = 0.5 * (b["minlongitude"] + b["maxlongitude"])
    open(os.path.join(d, "DATA/FORCESOLUTION"), "w").write(FORCE.format(hdur=HDUR, lat=lat, lon=lon))
    shutil.copy(stations_file(), os.path.join(d, "DATA/STATIONS"))


def sh(cmd, cwd, log):
    with open(log, "a") as fh:
        fh.write(f"\n$ {cmd}\n")
        fh.flush()
        r = subprocess.run(cmd, shell=True, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise RuntimeError(f"failed ({r.returncode}): {cmd} in {cwd}; see {log}")


def mpirun(exe, cwd, log):
    sh(f"mpirun -np {NPROC} {os.path.join(BIN, exe)}", cwd, log)


def stations_file():
    return os.path.join(SP, "inputs", "STATIONS")


def build_mesh():
    d = os.path.join(SP, "mesh")
    os.makedirs(os.path.join(d, "DATA/meshfem3D_files"), exist_ok=True)
    os.makedirs(os.path.join(d, "OUTPUT_FILES"), exist_ok=True)
    os.makedirs(os.path.join(d, "DATABASES_MPI"), exist_ok=True)
    open(os.path.join(d, "DATA/meshfem3D_files/Mesh_Par_file"), "w").write(mesh_par_file())
    interfaces(os.path.join(d, "DATA/meshfem3D_files"))
    open(os.path.join(d, "DATA/Par_file"), "w").write(par_file(save_mesh_files=True))
    dummy_source(d)
    log = os.path.join(d, "mesh.log")
    mpirun("xmeshfem3D", d, log)
    # m00 = default (1-D materials) through generate_databases
    gen_db("m00")


def gen_db(model):
    """generate_databases for <model>; m00 uses MODEL=default, others MODEL=gll."""
    d = os.path.join(SP, "db", model)
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(os.path.join(d, "DATA"))
    os.makedirs(os.path.join(d, "OUTPUT_FILES"))
    shutil.copytree(os.path.join(SP, "mesh", "DATABASES_MPI"), os.path.join(d, "DATABASES_MPI"))
    mdir = os.path.join(SP, "models", model)
    if model == "m00":
        mod = "default"
    else:
        mod = "gll"
        for f in glob.glob(os.path.join(mdir, "proc*_*.bin")):
            shutil.copy(f, os.path.join(d, "DATABASES_MPI"))
    open(os.path.join(d, "DATA/Par_file"), "w").write(par_file(model=mod, save_mesh_files=True))
    shutil.copy(os.path.join(SP, "mesh/DATA/meshfem3D_files/Mesh_Par_file"), os.path.join(d, "DATA"))
    dummy_source(d)
    mpirun("xgenerate_databases", d, os.path.join(d, "gen.log"))
    if model == "m00":
        os.makedirs(mdir, exist_ok=True)
        for p in ("vp", "vs", "rho"):
            for f in glob.glob(os.path.join(d, "DATABASES_MPI", f"proc*_{p}.bin")):
                shutil.copy(f, mdir)


def setup_run(model, tag, master, sim_type=1, save_forward=False, stations=None):
    d = os.path.join(SP, "runs", tag, master)
    os.makedirs(os.path.join(d, "DATA"), exist_ok=True)
    os.makedirs(os.path.join(d, "OUTPUT_FILES"), exist_ok=True)
    db = os.path.join(d, "DATABASES_MPI")
    if not os.path.exists(db):
        shutil.copytree(os.path.join(SP, "db", model, "DATABASES_MPI"), db,
                        ignore=shutil.ignore_patterns("*.vtk", "*.vtu", "*Database"))
    for f in glob.glob(os.path.join(SP, "db", model, "OUTPUT_FILES", "values_from_mesher.h")):
        shutil.copy(f, os.path.join(d, "OUTPUT_FILES"))
    lat, lon = master_coords(master)
    open(os.path.join(d, "DATA/FORCESOLUTION"), "w").write(FORCE.format(hdur=HDUR, lat=lat, lon=lon))
    shutil.copy(stations or stations_file(), os.path.join(d, "DATA/STATIONS"))
    open(os.path.join(d, "DATA/Par_file"), "w").write(
        par_file(sim_type=sim_type, save_forward=save_forward))
    open(os.path.join(d, "model.txt"), "w").write(model + "\n")
    return d


def master_coords(key):
    net, sta = key.split(".")
    for line in open(stations_file()):
        p = line.split()
        if p[0] == sta and p[1] == net:
            return float(p[2]), float(p[3])
    raise KeyError(key)


def forward(model, tag, master, save_forward=False, stations=None):
    d = setup_run(model, tag, master, 1, save_forward, stations)
    mpirun("xspecfem3D", d, os.path.join(d, "fwd.log"))
    return d


def adjoint(tag, master):
    """Run SIMULATION_TYPE=3 in an existing forward dir (SAVE_FORWARD was on, SEM/ written)."""
    d = os.path.join(SP, "runs", tag, master)
    t = open(os.path.join(d, "DATA/Par_file")).read()
    t = set_par(set_par(t, "SIMULATION_TYPE", 3), "SAVE_FORWARD", ".false.")
    open(os.path.join(d, "DATA/Par_file"), "w").write(t)
    # STATIONS_ADJOINT: stations that have an adjoint source file
    have = {tuple(os.path.basename(f).split(".")[:2]) for f in glob.glob(os.path.join(d, "SEM/*.adj"))}
    with open(os.path.join(d, "DATA/STATIONS_ADJOINT"), "w") as fh:
        for line in open(os.path.join(d, "DATA/STATIONS")):
            p = line.split()
            if (p[1], p[0]) in have:
                fh.write(line)
    os.makedirs(os.path.join(d, "OUTPUT_FILES_fwd"), exist_ok=True)
    for f in glob.glob(os.path.join(d, "OUTPUT_FILES/*.sem?")):
        shutil.move(f, os.path.join(d, "OUTPUT_FILES_fwd"))
    mpirun("xspecfem3D", d, os.path.join(d, "adj.log"))
    return d


def read_bin(path):
    """Fortran unformatted sequential record of float32."""
    with open(path, "rb") as fh:
        n = np.fromfile(fh, dtype=np.int32, count=1)[0]
        a = np.fromfile(fh, dtype=np.float32, count=n // 4)
    return a


def write_bin(path, a):
    a = np.asarray(a, dtype=np.float32)
    with open(path, "wb") as fh:
        n = np.array([a.nbytes], dtype=np.int32)
        n.tofile(fh)
        a.tofile(fh)
        n.tofile(fh)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["mesh", "gendb", "run", "adjoint"])
    ap.add_argument("--model", default="m00")
    ap.add_argument("--tag")
    ap.add_argument("--master")
    ap.add_argument("--save-forward", action="store_true")
    ap.add_argument("--stations")
    a = ap.parse_args()
    if a.cmd == "mesh":
        build_mesh()
    elif a.cmd == "gendb":
        gen_db(a.model)
    elif a.cmd == "run":
        print(forward(a.model, a.tag, a.master, a.save_forward, a.stations))
    elif a.cmd == "adjoint":
        print(adjoint(a.tag, a.master))
