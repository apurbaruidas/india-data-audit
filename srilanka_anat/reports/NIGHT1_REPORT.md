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
  `sanitize=False`. Cost: ~1 h of the night. Gap fill: 3195 day files fetched, 226 have no data
  at the data centre (real gaps), 0 failures (01:14-01:49 IST).
- **Final data set: 33 stations, 3716 station-days** (`figures/data_availability.png`).
  29 stations have the full 123 days; short ones: 1A.SL04 49 days (ends 2016-08-18),
  1A.SL15 82 days (starts 2016-08-10), 1A.SL14 13 days, 1A.SL30 6 days; SL12 misses one day.
  There is no SL07 in 1A; there is an SL31. II.PALK has two location codes; one is used per day.

## Cross-correlations and QC
- `02_xcorr.py --nproc 32` (one-day timing test: ~2 s per station-day): 123 days, 30-31 stations
  per day, **526 of 528 pairs stacked** (2 pairs never overlap in time), 01:49-02:05 IST (16 min),
  no response or read failures.
- Record sections (`figures/ccf_fulllag_{08-20s,10-25s,15-30s}.png`): a clear Rayleigh arrival
  on both the causal and acausal side, moving out at ~3.0-3.2 km/s, out to the largest distance
  (~305 km). Symmetric-component record sections from `03`: `figures/record_section_*.png`.
- QC (`03_qc_egf.py`, SNR >= 5, far-field distance >= 2 x 3.5 km/s x Tmax):

  | band | pairs kept | masters (>= 3 kept pairs) | far-field distance |
  |---|---|---|---|
  | 8-20 s | **199** | 33 | >= 140 km |
  | 10-25 s | **103** | 24 | >= 175 km |
  | 15-30 s | **42** | 14 | >= 210 km |

  Almost every far-field pair passes the SNR test (SNR typically 10-80; `figures/snr_vs_distance.png`):
  **the number of usable pairs is set by the array aperture and the far-field rule, not by
  noise quality.** The hard stop (< 60 pairs in every band) is not triggered; 15-30 s is below
  60 on its own. Kept paths: `figures/paths_per_band.png`.
- **Asymmetry** (`figures/asymmetry_{band}.png`, `reports/asymmetry_{band}.csv`): strong and
  systematic; |log10(causal/acausal)| up to ~0.8 (a factor 6). The stronger side corresponds to
  energy travelling towards N-NE and W-NW, i.e. noise sources to the S-SE and E (the open Indian
  Ocean), consistent with southern-hemisphere swell during the July-October southwest monsoon.
  Only the symmetric component is used for the inversion tonight; the asymmetry means the
  EGF is not an unbiased Green's function for every path, which is part of the research question.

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
Master 1A.SL24 (most kept pairs), 15-30 s, model m00, 7 pairs measured from this master
(`reports/pairing_1A.SL24_15-30s.json`):

| EGF | synthetic | median cc | mean dt (s) | std dt (s) | dt slope (s/100 km) |
|---|---|---|---|---|---|
| S | semd | 0.963 | -6.66 | 0.81 | -0.74 |
| S | semv | 0.971 | -2.12 | 0.76 | -0.89 |
| **-dS/dt** | **semd** | **0.973** | **-2.30** | 0.76 | -0.94 |
| -dS/dt | semv | 0.938 | +2.10 | 0.72 | -1.08 |

The two theoretically equivalent pairings (-dS/dt with displacement, S with velocity) agree
(-2.2 s); the other two are offset by about +-4.4 s, about a quarter of the ~20 s dominant period:
the signature of a wrong pairing. **Chosen: `egf_dS` + `semd`** (highest median cc). Its dt grows
with distance, so it reflects a velocity difference rather than a fixed phase offset (see below).

## Initial misfit
Model m00, all masters forward (33 masters in 283 s), each kept pair measured once,
cc >= 0.7 (`reports/meas/fwd_m00_<band>/`, figures `figures/dt_fwd_m00_<band>_<band>.png`):

| band | used / kept | chi (s^2) | mean dt (s) | dt RMS (s) | linear fit dt(d): intercept, slope | resid. RMS | median dt/T |
|---|---|---|---|---|---|---|---|
| 8-20 s | 195/199 | 375.8 | -1.85 | 1.96 | +0.64 s, -1.35 s/100 km | 0.50 s | -3.0 % |
| 10-25 s | 101/103 | 220.0 | -1.92 | 2.09 | +1.73 s, -1.76 s/100 km | 0.65 s | -2.7 % |
| 15-30 s | 42/42 | 82.8 | -1.82 | 1.99 | +2.71 s, -1.93 s/100 km | 0.66 s | -2.4 % |

(dt/T uses T = distance / 3.1 km/s.) Every measurement has dt < 0: the data arrive ~2.5-3 %
earlier than in the 1-D model at all periods, i.e. the Sri Lankan crust is on average faster
than `config.MODEL_1D` (vs 3.5/3.8 km/s). The intercepts are poorly constrained because each
band only has pairs at 140-310 km. The residual scatter about the linear trend (0.5-0.65 s) is
what a 3-D model has to explain.

## Kernel and sign check
- Iteration-0 kernel, 15-30 s, model m00, 14 masters (42 pairs), 02:12-02:29 IST: forward with
  `SAVE_FORWARD` 168 s (14 masters, 8 at a time), adjoint 763 s, sum + `xsmooth_sem`
  (sigma_h 25 km, sigma_v 8 km) 66 s. Per master: forward ~85 s and adjoint ~8.5 min when 8 run
  at once (the adjoint was I/O-bound, see Problems).
- Kernel (`figures/kernel_kern_m00_15-30s.png` smoothed, `figures/kernel_raw_kern_m00_15-30s.png`
  raw): **negative everywhere under the array**, largest at ~15-25 km depth, still strong at
  38 km. With dt < 0 for every pair, a negative K_beta means raising vs lowers the misfit, as it
  should for a model that is ~3 % too slow. The first update is therefore mainly a bulk speed-up.
- **Sign/scale check (real data, 4 masters with most measurements: SL24, SL15, SL25, SL21, 22 pairs,
  chi0 = 53.18 s^2)** (`reports/signcheck_kern_m00_15-30s.json`):

  | quantity | value |
  |---|---|
  | predicted dchi = sum K_beta x 0.01 x dV (vs +1 %, vp, rho fixed) | **-29.70** |
  | actual dchi, +1 % vs | -24.40 (ratio 0.82) |
  | actual dchi, -1 % vs | +34.48 |
  | actual central difference [chi(+1 %) - chi(-1 %)]/2 | **-29.44 (ratio 0.99)** |

  Same sign, magnitude within 1 % (central) and 18 % (one-sided). SPECFEM's `beta_kernel` is the
  kernel w.r.t. ln vs, and the adjoint source in `05_measure_adjoint.py` has the right sign.
  No flip needed.

## Iterations
Steepest descent on ln vs (vp scaled to keep vp/vs, rho fixed); direction = -smoothed K_beta
normalised so that max |dln vs| = step. Trial steps 2 % and 4 %; from the 10-25 s stage on also the
minimum of the parabola through 0, 2, 4 % (when it lies inside (0, 4 %)). The best trial is
accepted if the misfit on the pairs used in both models drops and >= 90 % of the measurements
survive. Every model is kept (`specfem/models/m01 ...`, trials `m_<model>_<band>_t*`).
(Status at 04:35 IST: 15-30 s and 10-25 s stages done; 8-20 s running.)

**Data inversion**

| it | band | from -> to | step (max dln vs) | chi before (n) | chi after (n) | chi common before -> after | dt RMS before -> after (s) | accepted | time |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 15-30s | m00 -> m01 | 4.00 % | 82.80 (42) | 13.56 (42) | 82.80 -> 13.56 | 1.986 -> 0.804 | yes | 02:35:59 |
| 2 | 15-30s | m01 -> m02 | 2.00 % | 13.56 (42) | 12.79 (42) | 13.56 -> 12.79 | 0.804 -> 0.780 | yes | 02:50:11 |
| 3 | 15-30s | m02 -> m03 | 2.00 % | 12.79 (42) | 10.39 (42) | 12.79 -> 10.39 | 0.780 -> 0.704 | yes | 03:04:13 |
| 4 | 10-25s | m03 -> m04 | 1.48 % | 33.99 (101) | 20.14 (101) | 33.99 -> 20.14 | 0.820 -> 0.632 | yes | 03:31:41 |
| 5 | 10-25s | m04 -> m05 | 1.53 % | 20.14 (101) | 17.58 (101) | 20.14 -> 17.58 | 0.632 -> 0.590 | yes | 03:59:10 |
| 6 | 10-25s | m05 -> m06 | 0.41 % | 17.58 (101) | 16.62 (101) | 17.58 -> 16.62 | 0.590 -> 0.574 | yes | 04:26:49 |

Velocity change of each model w.r.t. m00:

| model | 0-10 km | 10-20 km | 20-36 km | 36-80 km | overall min / max dln vs |
|---|---|---|---|---|---|
| m00 | +0.00 (+0.0) | +0.00 (+0.0) | +0.00 (+0.0) | +0.00 (+0.0) | +0.0 / +0.0 % |
| m01 | +0.49 (+3.0) | +0.67 (+4.0) | +0.69 (+4.0) | +0.18 (+2.5) | -0.0 / +4.0 % |
| m02 | +0.73 (+4.4) | +1.01 (+5.9) | +1.05 (+5.9) | +0.28 (+3.9) | -0.1 / +5.9 % |
| m03 | +0.55 (+3.3) | +0.75 (+4.4) | +0.77 (+4.4) | +0.21 (+2.9) | -0.1 / +4.4 % |
| m04 | +0.78 (+4.6) | +1.02 (+5.7) | +0.95 (+5.7) | +0.23 (+3.3) | -0.1 / +5.7 % |
| m05 | +0.79 (+4.9) | +1.03 (+6.0) | +0.95 (+6.0) | +0.23 (+3.5) | -0.2 / +6.0 % |
| m06 | +0.86 (+5.1) | +1.10 (+6.2) | +1.00 (+6.2) | +0.24 (+3.5) | -0.2 / +6.2 % |

Cells: mean dln vs over the whole domain in that depth range (max in brackets), % vs m00.

Figures: `figures/model_m01.png`, `model_m03.png`, `model_m06.png` (dln vs at 5, 15, 25, 40 km),
`figures/convergence.png`, kernels `figures/kernel_kern_m00_15-30s.png`, `kernel_kern_m03_10-25s.png`,
waveforms `figures/wave_1A.SL24_15-30s_fwd_m00_fwd_m_m02_15-30s_t2.png` (m00 vs m03) and
`figures/wave_GE.HALK_10-25s_fwd_m00_fwd_m_m05_10-25s_tp0p41.png` (m00 vs m06).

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
8. **Run extended to 10:00 IST at Apurba's request** (message at ~01:40); the brief's 07:00 stop
   and 08:00 job limit are replaced by: no new iteration after 09:15, all done before 10:00.
   With the extra time S7 runs three bands (15-30 s, 10-25 s, then 8-20 s, up to 3 iterations
   each) and S8 runs at 10-25 s (the middle band, 24 masters) for 3 iterations.
9. Masters per band = stations with >= 3 kept pairs in that band (`04_specfem_inputs.py`);
   a pair with two masters is measured once, from its first station (changed in `05`), so no
   pair is counted twice.
10. EGF/synthetic pairing `egf_dS` + `semd` (table above).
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

_Last update: 2026-12-15 04:35 IST_
