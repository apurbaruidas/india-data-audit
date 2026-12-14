# Night 1 report: Sri Lanka ambient-noise adjoint tomography (draft run)

Run by Claude Code on wave1, night of 2026-12-14/15 (IST). Started 22:48 IST.
Project root `ANAT_ROOT=/Data/apurba/projects/srilanka_anat`; code in this folder.
This file is updated during the night; the last update time is at the bottom.

## Summary
(in progress)

## Environment
- Machine wave1: 48 cores, 125 GB RAM, `/Data` 900 GB free at start (75 % used).
- GPUs: RTX 6000 Ada (48 GB) and RTX 4090 (24 GB). **Both have Pawan's interactive Julia
  sessions attached** (PIDs 35108-35113, ~12-13 GB each, 0 % utilisation at 22:48, open for 7 days).
  By the rules (don't touch Pawan's things; use only idle GPUs), neither was used:
  **all SPECFEM runs tonight are on CPU** (`GPU_MODE = .false.`).
- CPU budget: up to 8 simulations at once x 4 MPI ranks = 32 of 48 cores (>= 25 % free).
- Python: conda env `seisflows` (Python 3.12, ObsPy 1.5.0, NumPy 1.26.4, SciPy 1.15.3, matplotlib). Nothing installed.
- SPECFEM3D_Cartesian: existing build `/Data/apurba/software/specfem3d`, v4.1.1-1-g7a1c7645,
  Open MPI 4.0.3, built with CUDA (sm_89) and run here in CPU mode. Not rebuilt, not modified.
  Templates from its `EXAMPLES/applications/meshfem3D_examples/socal1D`.

## Data
- 1A (30 stations, HHZ, 100 Hz) is open: EIDA routing -> GEOFON. GE.HALK, GE.MALK (GEOFON) and
  II.PALK (IRIS, 2 location codes) also open. Window 2016-07-01 to 2016-11-01 (123 days).
- **Download incident.** `01_download.py` (ObsPy MassDownloader, 22:49-01:13 IST) fetched the 1A
  day files from EIDA (~15 GB by 23:48), with a few EIDA errors (HTTP 500 at 23:03, timeouts at
  00:19 and 00:53; 700 day-chunks DOWNLOAD_FAILED). At the end EIDA did not deliver StationXML for
  any 1A station except SL24/SL30, and with `sanitize=True` the downloader **deleted every waveform
  without StationXML** (data/raw went from 15 GB to 2.6 GB). HALK/MALK/PALK were complete.
- Recovery (01:13-): 1A StationXML (with responses) fetched directly from GEOFON (30 files);
  missing station-days fetched directly from GEOFON/IRIS with `01b_fetch_missing.py`
  (6 parallel requests, ~65 files/min, files kept as written). `01_download.py` now uses
  `sanitize=False`. Cost: ~1 h of the night.

## Cross-correlations and QC
(pending)

## SPECFEM setup
- Internal mesher (`xmeshfem3D`), regular mesh, UTM zone 44, domain = `config.DL_BOX`
  (lat 5.5-9.5 N, lon 79.2-82.4 E), depth 80 km, NEX_XI x NEX_ETA = 24 x 30
  (~14.7 x 14.7 km elements), 4 MPI slices (2 x 2), 5760 elements.
- Vertical: 8 element layers with boundaries on the 1-D model interfaces:
  0-20 km 3 elements (6.7 km), 20-36 km 2 elements (8 km), 36-80 km 3 elements (14.7 km).
- Starting model m00 = `config.MODEL_1D` through mesher materials (`MODEL = default`); the
  resulting GLL files `proc*_{vp,vs,rho}.bin` are saved as `specfem/models/m00` and later
  models are read with `MODEL = gll`. Q = 9999, `ATTENUATION = .false.`.
- Flat free surface, no topography, **no ocean layer (solid everywhere)**; Stacey on sides and bottom.
- Mesher report: minimum resolved period 5.3 s, maximum suggested DT 0.0955 s.
  Used DT = 0.075 s, NSTEP = 4000 (300 s). Source: vertical point force at the master
  station, Gaussian (`source time function: 0`), hdur 2 s. Seismograms semd and semv.
- Test forward run (master 1A.SL05, 4 ranks): **34 s wall time**, stable (max |u| 2.8e-3 m).
  Envelope peaks at 15-30 s move out at ~3.2 km/s with distance (Rayleigh group velocity
  of the 1-D model), so the synthetic wavefield looks sensible.

### Dry run of the whole S6-S8 machinery (synthetic, before real data arrived)
In a scratch root (`/Data/apurba/projects/srilanka_anat_test`), with 4 masters (SL03, SL10,
SL20, SL28), all pairs >= 60 km treated as kept, and "data" = synthetics in a +-5 %, 60 km
checkerboard (`06_invert.py checker --niter 1`):
- forward run 4 masters in parallel: ~40 s; adjoint (SIMULATION_TYPE 3) 4 masters: 132 s;
  kernel sum + `xsmooth_sem`: ~60 s.
- Line search: misfit 11.59 -> 10.09 at 2 % (accepted), 15.10 at 4 %.
- Sign/scale check (`06_invert.py signcheck`): predicted dchi (sum K_beta x 0.01 x dV) = -0.94;
  actual central difference [chi(+1 %) - chi(-1 %)]/2 = -1.14; **ratio 1.22, same sign**.
  The one-sided +1 % difference (+4.93) is dominated by the quadratic term (a 1 % vs change
  shifts traveltimes by ~0.3-1 s, larger than the residuals), so the central difference is
  the meaningful comparison; both are reported for the real data.
- Conclusion: the adjoint-source sign in `05_measure_adjoint.py` and SPECFEM's ln(vs)
  kernel convention are consistent; no sign flip needed (re-checked on real data in S6).

## EGF/synthetic pairing table
(pending)

## Initial misfit
(pending)

## Kernel and sign check
(pending)

## Iterations
(pending)

## Checkerboard
(pending)

## Decisions taken
1. GPUs not used (both host Pawan's processes); CPU runs, 4 ranks each, up to 8 at once.
2. Starting model through mesher materials then GLL files (`MODEL = default` -> m00 -> `MODEL = gll`).
3. FORCESOLUTION format fixed for 4.1.1 in `04_specfem_inputs.py` (`hdurorf0:` and a
   `source time function:` line; checked against the installed example and `get_force.f90`).
4. Adjoint-source channel names in `05_measure_adjoint.py` changed from X/Y/Z to E/N/Z,
   matching the synthetics SPECFEM 4.1.1 writes (`*.BXE/BXN/BXZ`); only Z is non-zero, so
   this changes nothing numerically.
5. Kernels are summed over masters in NumPy (same operation as `xcombine_sem`), smoothed with
   `xsmooth_sem` (sigma_h 25 km, sigma_v 8 km).
7. Sign check uses the central difference of +-1 % vs (vp, rho fixed), not only +1 %
   (reason above). Line-search misfits are compared on the set of pairs used in both models,
   and a step is accepted only if that misfit drops and >= 90 % of the measurements survive.
6. Far-field QC rule kept as configured (distance >= 2 x 3.5 km/s x Tmax). From the station
   geometry alone (max inter-station distance ~310 km) this allows at most ~43 pairs at
   15-30 s, ~101 at 10-25 s and ~200 at 8-20 s, before the SNR test. Not loosened.

## Problems and what failed
- S1 download: waveforms deleted by MassDownloader's sanitize step after EIDA StationXML
  failures (see Data); recovered by direct fetches from GEOFON.
- `xmeshfem3D` and `xgenerate_databases` stop if `DATA/FORCESOLUTION`/`STATIONS` are missing,
  and the solver needs `OUTPUT_FILES/values_from_mesher.h`: handled in `sem.py`.

## Limitations
No ocean layer; 1-D starting model; 4 months of data; traveltime-only misfit; uneven noise
sources around an island; flat free surface.

## Next steps
(pending)

## Files
- Code: `srilanka_anat/sem.py` (SPECFEM helpers), `srilanka_anat/06_invert.py` (S5-S8 driver).
- Logs: `$ANAT_ROOT/logs/`; tables: `$ANAT_ROOT/reports/`; figures: `$ANAT_ROOT/figures/`.

_Last update: 2026-12-14 23:08 IST_
