#!/usr/bin/env python3
"""Prepare SPECFEM3D_Cartesian inputs for the noise adjoint tomography.

Writes into specfem/inputs/:
  STATIONS                    all stations (lat/lon; SPECFEM does the UTM projection
                              with UTM_PROJECTION_ZONE = C.UTM_ZONE)
  masters.csv                 list of "virtual sources" (stations that appear as an
                              end of >= 3 kept pairs in the inversion band)
  FORCESOLUTION_<NET.STA>     vertical point force at each master station
  mesh_summary.txt            domain in degrees and UTM km, NEX_XI/NEX_ETA,
                              vertical layering, suggested DT/NSTEP

FORCESOLUTION template checked against the installed SPECFEM3D 4.1.1
(EXAMPLES/.../socal1D/DATA/FORCESOLUTION and src/specfem3D/get_force.f90):
'hdurorf0:' replaces 'half duration:', and a 'source time function:' line
(0 = Gaussian) is required. sem.py writes the same format for its runs.

Run:  python3 04_specfem_inputs.py --band 15-30s --nproc 4
"""
import argparse
import csv
import math
import os
from collections import Counter

import config as C

FORCE_TEMPLATE = """FORCE  001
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


def utm_km(lat, lon, zone):
    """Transverse Mercator (Snyder 1987, WGS84) -> easting/northing in km."""
    a, f = 6378.137, 1 / 298.257223563
    e2 = f * (2 - f)
    ep2 = e2 / (1 - e2)
    k0 = 0.9996
    lon0 = math.radians((zone - 1) * 6 - 180 + 3)
    phi, lam = math.radians(lat), math.radians(lon)
    N = a / math.sqrt(1 - e2 * math.sin(phi) ** 2)
    T = math.tan(phi) ** 2
    Cc = ep2 * math.cos(phi) ** 2
    A = math.cos(phi) * (lam - lon0)
    M = a * ((1 - e2 / 4 - 3 * e2 ** 2 / 64 - 5 * e2 ** 3 / 256) * phi
             - (3 * e2 / 8 + 3 * e2 ** 2 / 32 + 45 * e2 ** 3 / 1024) * math.sin(2 * phi)
             + (15 * e2 ** 2 / 256 + 45 * e2 ** 3 / 1024) * math.sin(4 * phi)
             - (35 * e2 ** 3 / 3072) * math.sin(6 * phi))
    x = k0 * N * (A + (1 - T + Cc) * A ** 3 / 6
                  + (5 - 18 * T + T ** 2 + 72 * Cc - 58 * ep2) * A ** 5 / 120) + 500.0
    y = k0 * (M + N * math.tan(phi) * (A ** 2 / 2 + (5 - T + 9 * Cc + 4 * Cc ** 2) * A ** 4 / 24
                                        + (61 - 58 * T + T ** 2 + 600 * Cc - 330 * ep2) * A ** 6 / 720))
    return x, y


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--band", default="15-30s", choices=list(C.BANDS))
    ap.add_argument("--nproc", type=int, default=4, help="MPI ranks (NPROC_XI*NPROC_ETA)")
    ap.add_argument("--hdur", type=float, default=2.0, help="force half duration, s")
    a = ap.parse_args()

    out = os.path.join(C.SPECFEM_RUN, "inputs")
    os.makedirs(out, exist_ok=True)
    sta = {}
    with open(os.path.join(C.XCORR, "stations.csv")) as fh:
        for r in csv.DictReader(fh):
            sta[r["key"]] = (float(r["lat"]), float(r["lon"]), float(r["elev_m"]))
    with open(os.path.join(out, "STATIONS"), "w") as fh:
        for k, (lat, lon, el) in sorted(sta.items()):
            net, s = k.split(".")
            fh.write(f"{s:>6s} {net:>3s} {lat:10.5f} {lon:10.5f} 0.0 0.0\n")

    deg = Counter()
    with open(os.path.join(C.REPORT, "egf_qc.csv")) as fh:
        for r in csv.DictReader(fh):
            if int(r[f"keep_{a.band}"]):
                A, B = r["pair"].split("__")
                deg[A] += 1
                deg[B] += 1
    masters = sorted(k for k, n in deg.items() if n >= 3)
    with open(os.path.join(out, "masters.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["key", "lat", "lon", "n_kept_pairs"])
        for k in masters:
            w.writerow([k, sta[k][0], sta[k][1], deg[k]])
            with open(os.path.join(out, f"FORCESOLUTION_{k}"), "w") as g:
                g.write(FORCE_TEMPLATE.format(hdur=a.hdur, lat=sta[k][0], lon=sta[k][1]))

    b = C.DL_BOX
    x0, y0 = utm_km(b["minlatitude"], b["minlongitude"], C.UTM_ZONE)
    x1, y1 = utm_km(b["maxlatitude"], b["maxlongitude"], C.UTM_ZONE)
    wx, wy = x1 - x0, y1 - y0
    npx = int(round(math.sqrt(a.nproc)))
    npy = a.nproc // npx
    nex = max(npx, int(math.ceil(wx / C.ELEMENT_KM / npx)) * npx)
    ney = max(npy, int(math.ceil(wy / C.ELEMENT_KM / npy)) * npy)
    vp_max = max(m[1] for m in C.MODEL_1D)
    dxmin = min(wx / nex, wy / ney, C.DEPTH_KM / 6) * 0.1727   # GLL N=4
    dt = 0.4 * dxmin / vp_max
    tmax_rec = 300.0
    with open(os.path.join(out, "mesh_summary.txt"), "w") as fh:
        fh.write(f"Domain (deg): lat {b['minlatitude']}..{b['maxlatitude']}, "
                 f"lon {b['minlongitude']}..{b['maxlongitude']}\n")
        fh.write(f"UTM zone {C.UTM_ZONE}: x {x0:.1f}..{x1:.1f} km, y {y0:.1f}..{y1:.1f} km "
                 f"({wx:.0f} x {wy:.0f} km), depth {C.DEPTH_KM} km\n")
        fh.write(f"NPROC_XI={npx} NPROC_ETA={npy}  NEX_XI={nex} NEX_ETA={ney} "
                 f"(~{wx / nex:.1f} x {wy / ney:.1f} km elements)\n")
        fh.write("Vertical: ~6 element layers over the depth; put element boundaries "
                 "near the 1-D model interfaces:\n")
        for top, vp, vs, rho in C.MODEL_1D:
            fh.write(f"   from {top:5.1f} km: vp={vp} vs={vs} rho={rho}\n")
        fh.write(f"Suggested DT <= {dt:.3f} s (check SPECFEM's stability report); "
                 f"NSTEP for {tmax_rec:.0f} s record = {int(tmax_rec / dt) + 1}\n")
        fh.write(f"Masters (virtual sources) for band {a.band}: {len(masters)}\n")
    print(open(os.path.join(out, "mesh_summary.txt")).read())


if __name__ == "__main__":
    main()
