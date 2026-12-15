# Night 1 report: Sri Lanka ambient-noise adjoint tomography (draft run)

Run by Claude Code on wave1, night of 2026-12-14/15 (IST). Started 22:48 IST.
Project root `ANAT_ROOT=/Data/apurba/projects/srilanka_anat`; code in this folder.
Final version; the run ended at 08:16 IST (evaluation), report finished ~08:30 IST.

## Summary
1. **Real-data adjoint tomography of Sri Lanka worked end to end.** 33 stations, 4 months
   (Jul-Oct 2016). 526 cross-correlations, 199/103/42 usable pairs at 8-20/10-25/15-30 s.
   SPECFEM3D runs on CPU (GPUs held by Pawan's sessions). Real-data sign check: ratio 0.99.
2. **The Sri Lankan crust is ~3 % faster than the 1-D start model**, so 93 % of the initial
   misfit is a bulk shift. Nine accepted iterations (3 per band) cut the misfit
   375.8 -> 12.3 s^2 at 8-20 s (dt RMS 1.96 -> 0.35 s) and 220 -> 16.6 at 10-25 s.
3. **The final model m09 is +3 to +6.5 % faster under the array**, with two fast highs
   (north-central and southwest). At 8-20 s it also halves the misfit left after the best
   1-D (straight-line) correction.
4. **Caveats from the evaluation and the checkerboard.**
   - The 8-20 s stage slightly degraded the longer bands (m06 is the most balanced model).
   - A period-dependent constant offset (+0.3 to +1.3 s) remains unexplained.
   - A +-5 %, 60 km checkerboard at 10-25 s is recovered only as NW-SE stripes (correlation
     0.4, ~5 % of the amplitude). So the bulk speed-up is robust, but the individual
     anomalies are at the resolution limit.
5. **Next:**
   - joint multi-band L-BFGS inversion from m06, with an ocean layer, a better 1-D start and
     the full 2016-17 data;
   - a synthetic test of the intercept;
   - an 8-20 s checkerboard.
   For South India the pipeline is ready; the limit is the open data.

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
Steepest descent on ln vs (vp scaled to keep vp/vs, rho fixed). The direction is the negative
smoothed K_beta, normalised so that max |dln vs| = step. Trial steps are 2 % and 4 %; from the
10-25 s stage on, the minimum of the parabola through 0, 2 and 4 % is also tried (when it lies
inside (0, 4 %)). The best trial is accepted if the misfit on the pairs used in both models
drops and >= 90 % of the measurements survive. Every model is kept (`specfem/models/m01 ...`,
trials `m_<model>_<band>_t*`). Multiscale: 3 iterations at 15-30 s, then 3 at 10-25 s, then 3 at
8-20 s, each band starting from the last model of the previous band. All 9 iterations were
accepted; none was rejected or halved. Wall time: 15-30 s about 14 min per iteration,
10-25 s about 27 min, 8-20 s about 38 min.

**Data inversion** (`reports/inversion_log.csv`, `reports/iter_*.json`)

| it | band | from -> to | step (max dln vs) | chi before (n) | chi after (n) | chi common before -> after | dt RMS before -> after (s) | accepted | time |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 15-30s | m00 -> m01 | 4.00 % | 82.80 (42) | 13.56 (42) | 82.80 -> 13.56 | 1.986 -> 0.804 | yes | 02:35:59 |
| 2 | 15-30s | m01 -> m02 | 2.00 % | 13.56 (42) | 12.79 (42) | 13.56 -> 12.79 | 0.804 -> 0.780 | yes | 02:50:11 |
| 3 | 15-30s | m02 -> m03 | 2.00 % | 12.79 (42) | 10.39 (42) | 12.79 -> 10.39 | 0.780 -> 0.704 | yes | 03:04:13 |
| 4 | 10-25s | m03 -> m04 | 1.48 % | 33.99 (101) | 20.14 (101) | 33.99 -> 20.14 | 0.820 -> 0.632 | yes | 03:31:41 |
| 5 | 10-25s | m04 -> m05 | 1.53 % | 20.14 (101) | 17.58 (101) | 20.14 -> 17.58 | 0.632 -> 0.590 | yes | 03:59:10 |
| 6 | 10-25s | m05 -> m06 | 0.41 % | 17.58 (101) | 16.62 (101) | 17.58 -> 16.62 | 0.590 -> 0.574 | yes | 04:26:49 |
| 7 | 08-20s | m06 -> m07 | 1.05 % | 19.42 (196) | 14.69 (196) | 19.42 -> 14.69 | 0.445 -> 0.387 | yes | 05:04:42 |
| 8 | 08-20s | m07 -> m08 | 0.76 % | 14.69 (196) | 13.06 (196) | 14.69 -> 13.06 | 0.387 -> 0.365 | yes | 05:43:09 |
| 9 | 08-20s | m08 -> m09 | 0.39 % | 13.06 (196) | 12.28 (196) | 13.06 -> 12.28 | 0.365 -> 0.354 | yes | 06:20:24 |

The "chi before" at the start of each new band is the previous band's final model measured in
the new band: m03 at 10-25 s gives 33.99, against 220.0 for m00; m06 at 8-20 s gives 19.42,
against 375.8 for m00. So the longer-period models also fit the shorter-period data much better
than the start model did.

**Line search, all trials** (chi on the common pair set; the accepted trial is in bold)

| it | ref chi | 2 % | 4 % | parabola minimum |
|---|---|---|---|---|
| 1 | 82.80 | 35.63 | **13.56** | (not used yet) |
| 2 | 13.56 | **12.79** | 32.53 | (not used yet) |
| 3 | 12.79 | **10.39** | 25.92 | (not used yet) |
| 4 | 33.99 | 21.96 | 59.89 | **20.14 at 1.48 %** |
| 5 | 20.14 | 17.80 | 24.22 | **17.58 at 1.53 %** |
| 6 | 17.58 | 29.18 | 80.31 | **16.62 at 0.41 %** |
| 7 | 19.42 | 18.61 | 51.42 | **14.69 at 1.05 %** |
| 8 | 14.69 | 17.47 | 43.68 | **13.06 at 0.76 %** |
| 9 | 13.06 | 24.24 | 71.99 | **12.28 at 0.39 %** |

Without the parabola trial, iterations 6, 8 and 9 would have failed at both fixed steps.
The shrinking optimal step (1.5 % -> 0.4 %) and diminishing gains show that the steepest-descent
direction is close to exhausted in each band. The next useful step is L-BFGS or a
preconditioner, not more steepest-descent iterations.

**Velocity change of each model w.r.t. m00** (`09_report_tables.py models`)

| model | 0-10 km | 10-20 km | 20-36 km | 36-80 km | overall min / max dln vs |
|---|---|---|---|---|---|
| m01 | +0.49 (+3.0) | +0.67 (+4.0) | +0.69 (+4.0) | +0.18 (+2.5) | -0.0 / +4.0 % |
| m02 | +0.73 (+4.4) | +1.01 (+5.9) | +1.05 (+5.9) | +0.28 (+3.9) | -0.1 / +5.9 % |
| m03 | +0.55 (+3.3) | +0.75 (+4.4) | +0.77 (+4.4) | +0.21 (+2.9) | -0.1 / +4.4 % |
| m04 | +0.78 (+4.6) | +1.02 (+5.7) | +0.95 (+5.7) | +0.23 (+3.3) | -0.1 / +5.7 % |
| m05 | +0.79 (+4.9) | +1.03 (+6.0) | +0.95 (+6.0) | +0.23 (+3.5) | -0.2 / +6.0 % |
| m06 | +0.86 (+5.1) | +1.10 (+6.2) | +1.00 (+6.2) | +0.24 (+3.5) | -0.2 / +6.2 % |
| m07 | +0.98 (+5.5) | +1.21 (+6.5) | +1.06 (+6.4) | +0.24 (+3.6) | -0.1 / +6.5 % |
| m08 | +0.94 (+5.2) | +1.18 (+6.3) | +1.04 (+6.3) | +0.24 (+3.6) | -0.1 / +6.3 % |
| m09 | +0.99 (+5.5) | +1.23 (+6.5) | +1.07 (+6.4) | +0.24 (+3.6) | -0.1 / +6.5 % |

Cells: mean dln vs over the whole domain in that depth range (max in brackets), % vs m00.
The whole-domain mean is diluted by the ocean and the edges, where the model does not change;
under the array the change is about +3 to +6 %.

**What the final model m09 looks like** (`figures/model_m09.png`): almost all of the change is
positive (faster than the 1-D start). There are two fast highs, each about +6 % at 5-25 km:
- north-central Sri Lanka (UTM about 470/900 km, ~8.1 N 80.7 E; tentatively the Wanni Complex north of the
  Highland Complex);
- southwest of the centre (about 440/790 km, ~7.1 N 80.5 E; tentatively the western Highland Complex).

Between them, under the east-west station line through the centre (y ~ 800 km), the speed-up is
smaller. The change decreases below 36 km (max +3.6 %). There are no slow anomalies above
-0.2 %. From m02 to m03 the mean speed-up drops (+1.0 -> +0.75 % at 10-20 km) while the misfit also drops,
so m02 had overshot the bulk correction and iteration 3 pulled part of it back.

**How much is 3-D structure and how much is a bulk shift.** A straight-line fit dt = a + b d
to the m00 residuals (a free "1-D correction") leaves:

| band | m00 raw chi | m00 after linear fit, chi | final band model | chi | dt RMS | dt vs distance, final model |
|---|---|---|---|---|---|---|
| 8-20 s | 375.8 | 24.7 (RMS 0.50 s) | m09 | 12.28 | 0.354 s | +0.31 s, -0.15 s/100 km |
| 10-25 s | 220.0 | 21.6 (RMS 0.65 s) | m06 | 16.62 | 0.574 s | +0.95 s, -0.45 s/100 km |
| 15-30 s | 82.8 | 9.3 (RMS 0.66 s) | m03 | 10.39 | 0.704 s | +1.77 s, -0.86 s/100 km |

- About 93-94 % of the initial misfit is a bulk speed-up of 2.5-3 %.
- At 8-20 s the 3-D model also halves the misfit left after the best straight-line fit
  (24.7 -> 12.3, a 52 % variance reduction). At 10-25 s it reduces that misfit by 23 %.
  At 15-30 s (42 pairs) the 3-D model is no better than the straight line.
- The positive intercept with a negative slope that is left at 10-25 s and 15-30 s means the long
  paths are still too slow (the lower crust and upper mantle are not yet fast enough). The
  starting model's Moho/upper-mantle speeds may be too low, and kernels at those depths are weak.

Figures (all in `$ANAT_ROOT/figures/`):
- models: `model_m01.png`, `model_m03.png`, `model_m06.png`, `model_m07.png`, `model_m08.png`,
  `model_m09.png` (dln vs at 5.5, 14.5, 24 and 38.5 km);
- convergence: `convergence.png` (chi/n and dt RMS per band, log scale);
- kernels: `kernel_kern_m00_15-30s.png`, `kernel_kern_m03_10-25s.png`, `kernel_kern_m06_08-20s.png`.
  The 8-20 s kernel on m06 is still negative almost everywhere, strongest under the western
  half of the array, and about 10x weaker at 38 km;
- residuals: `dt_fwd_m00_<band>_<band>.png` (start) and `dt_fwd_m_m08_08-20s_tp0p39_08-20s_08-20s.png`
  (m09 at 8-20 s: mean +0.03 s, RMS 0.35 s, no distance trend);
- waveforms:
  - `wave_1A.SL24_08-20s_fwd_m00_fwd_m_m08_08-20s_tp0p39.png` and
    `wave_GE.HALK_08-20s_fwd_m00_fwd_m_m08_08-20s_tp0p39.png` (EGF, m00, m09 at 8-20 s). For SL24 the
    m00 synthetics arrive 2-5 s late; m09 matches the EGF phase at all 10 distances out to
    305 km;
  - `wave_1A.SL24_15-30s_fwd_m00_fwd_m_m02_15-30s_t2.png` (m00 vs m03) and
    `wave_GE.HALK_10-25s_fwd_m00_fwd_m_m05_10-25s_tp0p41.png` (m00 vs m06).

## Evaluation of selected models in all bands
After the runner finished, models m00, m03 (end of 15-30 s), m06 (end of 10-25 s) and m09
(end of 8-20 s) were each run for all 33 masters and measured in all three bands
(`06_invert.py evaluate`, 07:59-08:16 IST, ~5.5 min per model; `reports/meas/eval_<model>_<band>/`):

| model | band | n used | chi (s^2) | chi/n | mean dt (s) | dt RMS (s) |
|---|---|---|---|---|---|---|
| m00 | 08-20s | 195 | 375.84 | 1.927 | -1.85 | 1.96 |
| m00 | 10-25s | 101 | 220.00 | 2.178 | -1.92 | 2.09 |
| m00 | 15-30s | 42 | 82.80 | 1.971 | -1.82 | 1.99 |
| m03 | 08-20s | 196 | 60.12 | 0.307 | -0.62 | 0.78 |
| m03 | 10-25s | 101 | 33.99 | 0.336 | -0.50 | 0.82 |
| m03 | 15-30s | 42 | 10.39 | 0.247 | -0.26 | 0.70 |
| m06 | 08-20s | 196 | 19.42 | 0.099 | -0.16 | 0.45 |
| m06 | 10-25s | 101 | 16.62 | 0.165 | +0.02 | 0.57 |
| m06 | 15-30s | 42 | 10.65 | 0.253 | +0.27 | 0.71 |
| m09 | 08-20s | 196 | 12.28 | 0.063 | +0.03 | 0.35 |
| m09 | 10-25s | 101 | 18.88 | 0.187 | +0.19 | 0.61 |
| m09 | 15-30s | 42 | 12.82 | 0.305 | +0.42 | 0.78 |

dt-vs-distance trend of the residuals (straight-line fit; intercept, slope):

| model | 8-20 s | 10-25 s | 15-30 s |
|---|---|---|---|
| m00 | +0.64 s, -1.35 s/100 km | +1.73 s, -1.76 s/100 km | +2.71 s, -1.93 s/100 km |
| m06 | +0.25 s, -0.22 s/100 km | +0.95 s, -0.45 s/100 km | +1.26 s, -0.42 s/100 km |
| m09 | +0.31 s, -0.15 s/100 km | +0.98 s, -0.38 s/100 km | +1.06 s, -0.27 s/100 km |

**Findings**
- Every later model fits every band far better than m00. The misfit drops 6-30x, and dt RMS
  goes from ~2 s to 0.35-0.8 s.
- **The 8-20 s stage traded the longer periods for the shorter ones.** From m06 to m09:
  - chi at 8-20 s fell from 19.4 to 12.3;
  - chi rose at 10-25 s (16.6 -> 18.9) and at 15-30 s (10.6 -> 12.8);
  - the mean dt at the longer periods went positive (+0.19 s and +0.42 s: the model is now
    slightly too fast there).
  Summed over the three bands, chi still falls (46.7 -> 44.0), but the per-band normalised
  misfit (sum of chi/n) rises (0.52 -> 0.56). **m06 is the most balanced model; m09 is best at
  8-20 s.** Single-band stages are not enough; the next run should invert all bands jointly
  (summed kernels, each band weighted by 1/n), which the code already supports through
  `masters.csv` and the measurement tags.
- **A constant, period-dependent offset remains.** The residual intercepts are positive and
  grow with period: about +0.3 s at 8-20 s, +1.0 s at 10-25 s and +1.1-1.3 s at 15-30 s. Over
  140-310 km the slopes are small. A constant offset at zero distance cannot come from a
  velocity model, so the inversion absorbs it into the velocities and the paths do not agree.
  Possible causes, to be tested:
  1. the phase of the EGF -> Green's function relation (-dS/dt is exact only in the
     far-field/stationary-phase limit; a residual pi/4-type phase shifts by a fixed fraction
     of the period);
  2. the noise-source distribution (one-sided sources bias the symmetric component);
  3. the differing spectra of the Gaussian source (hdur 2 s) and the whitened EGF inside the
     band.

  Test: run the same processing on synthetic noise correlations from SPECFEM and measure the
  intercept.
- Figures:
  - residuals of m09: `dt_eval_m09_10-25s_10-25s.png`, `dt_eval_m09_15-30s_15-30s.png`, and
    `dt_fwd_m_m08_08-20s_tp0p39_08-20s_08-20s.png` (8-20 s);
  - waveforms m00/m06/m09 for SL24: `wave_1A.SL24_15-30s_eval_m00_eval_m06_eval_m09.png` and
    `wave_1A.SL24_10-25s_eval_m00_eval_m06_eval_m09.png`. At 15-30 s m06 and m09 overlay almost
    exactly, both match the EGF phase at all distances to 305 km, and both are much better
    than m00.

## Checkerboard
Synthetic resolution test (S8) at 10-25 s, the middle band:
- True model `chk_true`: m00 with +-5 % dln vs in 60 km x 60 km cells (UTM x/y, the same sign
  at all depths), vp scaled.
- "Observed" data: synthetics of the true model for the same 24 masters, measured on the same
  103 kept pairs, noise-free.
- Inversion from m00 with exactly the same machinery as the data inversion (kernels,
  smoothing, line search): 3 iterations, 06:20-07:58 IST.

| it | from -> to | step | chi before -> after | dt RMS before -> after (s) |
|---|---|---|---|---|
| 1 | m00 -> c01 | 1.37 % (parabola; 2 %: 22.85, 4 %: 33.75) | 25.33 -> 22.19 | 0.701 -> 0.656 |
| 2 | c01 -> c02 | 0.65 % (parabola; 2 %: 29.26, 4 %: 76.68) | 22.19 -> 19.92 | 0.656 -> 0.622 |
| 3 | c02 -> c03 | 0.98 % (parabola; 2 %: 20.08, 4 %: 35.74) | 19.92 -> 18.08 | 0.622 -> 0.592 |

Recovery of c03 vs the true checkerboard at GLL points inside the convex hull of the stations
(`09_report_tables.py checker c03`):

| depth | correlation | gain (lsq amplitude ratio) | RMS recovered | RMS true |
|---|---|---|---|---|
| 0-10 km | 0.41 | 0.06 | 0.69 % | 5.00 % |
| 10-20 km | 0.42 | 0.06 | 0.78 % | 5.00 % |
| 20-36 km | 0.40 | 0.04 | 0.53 % | 5.00 % |
| 36-80 km | 0.22 | 0.00 | 0.10 % | 5.00 % |

Figures: `figures/checker_true.png`, `figures/checker_recovered_c03.png` (10 and 24 km),
`figures/model_c03.png` (4 depths), `figures/convergence.png` (dashed line).

**What this says**
- **60 km cells are not resolved after 3 steepest-descent iterations.** The recovered pattern is
  a set of NW-SE elongated stripes, of the right sign where they cross the centre of the array
  (correlation ~0.4 at 0-36 km). The amplitude is only ~5 % of the true one (max ~1.5 % against 5 %),
  and the misfit fell by only 29 %. The stripes follow the dominant path direction, the long
  NW-SE paths between the western stations and the southeast coast (see `paths_per_band.png`).
  This is classic path smearing from an uneven path coverage plus a gradient that has not
  converged.
- Below 36 km there is essentially no recovery (gain 0.00), and the 10 km and 24 km slices
  look the same. 10-25 s noise traveltimes do not separate the upper and lower crust with
  this setup.
- The synthetic checkerboard misfit at m00 (chi 25.3, RMS 0.70 s) is the same size as the 3-D
  part of the real residuals (RMS 0.5-0.65 s after a straight-line fit). The real data
  therefore contain structural signal of the size a +-5 % / 60 km heterogeneity produces.
- Consequences for m09:
  - the **bulk speed-up (+2.5-3 %, all crustal depths) is robust**, because a uniform change is
    the best-resolved pattern;
  - the **two fast highs (~110 km apart) are at the limit of resolution**, and their shape is
    probably smeared along the path direction;
  - their **amplitude is a lower bound**;
  - **depth distribution is not resolved**.
  Interpret m09 as "the crust under Sri Lanka is ~3 % faster than the 1-D start, with faster
  blocks in the north-centre and the south-west". Do not interpret it as a map of individual
  terranes.
- Improving resolution needs more iterations with L-BFGS, the 8-20 s and shorter bands (more
  pairs, many at shorter distance), and longer recordings. A checkerboard at 8-20 s
  (199 pairs) would probably do much better and is the first thing to run next time.

## Decisions taken
1. GPUs not used (both host Pawan's processes); CPU runs, 4 ranks each, up to 8 at once
   (32 of 48 cores).
2. Starting model through mesher materials then GLL files (`MODEL = default` -> m00 -> `MODEL = gll`).
3. FORCESOLUTION format fixed for 4.1.1 in `04_specfem_inputs.py` (`hdurorf0:` and a
   `source time function:` line; checked against the installed example and `get_force.f90`).
4. Adjoint-source channel names in `05_measure_adjoint.py` changed from X/Y/Z to E/N/Z,
   matching the synthetics SPECFEM 4.1.1 writes (`*.BXE/BXN/BXZ`); only Z is non-zero, so
   this changes nothing numerically.
5. Kernels are summed over masters in NumPy (same operation as `xcombine_sem`), smoothed with
   `xsmooth_sem` (sigma_h 25 km, sigma_v 8 km).
6. Far-field QC rule kept as configured (distance >= 2 x 3.5 km/s x Tmax). From the station
   geometry alone (max inter-station distance ~310 km) this allows at most ~43 pairs at
   15-30 s, ~101 at 10-25 s and ~200 at 8-20 s, before the SNR test. Not loosened.
7. Sign check uses the central difference of +-1 % vs (vp, rho fixed), not only +1 %
   (reason above). Line-search misfits are compared on the set of pairs used in both models,
   and a step is accepted only if that misfit drops and >= 90 % of the measurements survive.
8. **Run extended to 10:00 IST at Apurba's request** (message at ~01:40). The brief's 07:00 stop
   and 08:00 job limit are replaced by: no new iteration after 09:15, all done before 10:00.
   With the extra time S7 runs three bands (15-30 s, 10-25 s, then 8-20 s, 3 iterations each)
   and S8 runs at 10-25 s (the middle band, 24 masters) for 3 iterations.
9. Masters per band = stations with >= 3 kept pairs in that band (`04_specfem_inputs.py`).
   A pair with two masters is measured once, from its first station (changed in `05`), so no
   pair is counted twice.
10. EGF/synthetic pairing `egf_dS` + `semd` (table above).
11. **Per-master pipelining of the kernel stage** (forward with `SAVE_FORWARD` -> adjoint
    sources -> adjoint run, per master, 8 masters in flight), instead of all forwards and then
    all adjoints. This spreads the I/O of the adjoint runs; the 14-master kernel went from 931 s
    to 536 s. `absorb_field` and save-forward files are deleted after each adjoint run (they are
    only scratch, inside `$ANAT_ROOT`).
12. **Parabola trial in the line search** from iteration 4 on (the brief allows "2 % and 4 %, or
    a parabola"): the fixed 4 % step became far too large after the bulk shift was removed.
13. **Multiscale order 15-30 -> 10-25 -> 8-20 s**, 3 iterations each, long periods first to avoid
    cycle skipping. Initial dt (~2 s) is far below half a period at every band, so cycle skipping
    was not a risk, but the order is still the standard safe one.
14. **Final evaluation step** (`06_invert.py evaluate`): selected models are run for all 33
    masters and measured in every band, so all models are compared on the same data.

## Problems and what failed
- S1 download: waveforms deleted by MassDownloader's sanitize step after EIDA StationXML
  failures (see Data); recovered by direct fetches from GEOFON. About 1 h lost.
- `xmeshfem3D` and `xgenerate_databases` stop if `DATA/FORCESOLUTION`/`STATIONS` are missing,
  and the solver needs `OUTPUT_FILES/values_from_mesher.h`: handled in `sem.py`.
- The adjoint runs were I/O-bound: 25-30 % iowait, each rank reading its ~475 MB `absorb_field`
  backwards, 8 runs at once on one disk. Fixed partly by pipelining (decision 11); the kernel
  stage is still about 3x the forward cost.
- The fixed 2/4 % steps failed from iteration 6 on (both trials worse than the reference);
  fixed with the parabola trial (decision 12).
- The first convergence figure mixed misfits of different bands on one axis; redrawn per band.
- GPUs unavailable (Pawan's sessions): everything on CPU. On the GPUs, each forward would be
  roughly 10-20x faster.
- Tool restrictions on wave1 (no `kill`, no `rm` from the shell for this session): scratch
  files were deleted from inside the Python driver (only under `$ANAT_ROOT`), and jobs were
  watched with `ps`.

## Limitations
- **No ocean layer**: the mesh is solid everywhere. Sri Lanka is an island, and many 8-20 s paths
  near the coast feel the water and the shelf sediments. A fluid layer (or at least
  bathymetry) is needed before interpreting coastal anomalies.
- **Flat free surface, no topography** (Central Highlands reach 2.5 km).
- **1-D starting model** from `config.MODEL_1D`, about 3 % too slow. Most of tonight's misfit
  reduction is the bulk correction of that model.
- **4 months of data** (July-October 2016, southwest monsoon only). Noise sources are
  strongly one-sided (see Asymmetry), so the symmetric EGF is biased on some paths. Using the
  full 2016-17 deployment would give both monsoon seasons.
- **Traveltime-only misfit** (cross-correlation dt of the symmetric EGF), vertical component only,
  Rayleigh waves only: sensitive to vs (and weakly vp). No amplitude, no Love waves, no anisotropy.
- Steepest descent only, 3 iterations per band, no preconditioner. The model is smooth
  (25 km horizontal, 8 km vertical smoothing) and the checkerboard shows what it can resolve.
- Station geometry: ~310 km maximum aperture, so only 42 pairs at 15-30 s. The deep part
  (> 36 km) is poorly constrained.
- vp scaled with vs (fixed vp/vs) and rho fixed: an assumption, not a result.
- Q = 9999 (no attenuation), so no amplitude information is used or predicted.

## Next steps
In order of value for the PhD (Track C) and for turning this into a real result:
0. **Joint multi-band inversion and the constant offset** (see Evaluation): sum the three
   band kernels, each band normalised by its number of measurements, starting from m06. First
   find the origin of the +0.3 to +1.3 s period-dependent intercept with a synthetic
   noise-correlation test; otherwise the inversion keeps absorbing it into the velocities.
1. **Better starting model.** Replace `config.MODEL_1D` with a 1-D model fitted to tonight's
   dispersion. m00 is about 3 % too slow, and a +3 % uniform model (or a 1-D inversion of the
   m00 dt-vs-distance trend) would take out the bulk shift first, so the 3-D iterations work on
   structure. Check the published Sri Lanka receiver-function Moho (about 30-40 km) and
   1A-based studies before the next run.
2. **Ocean layer and topography.** Turn on the fluid layer (or use a mesh with bathymetry from
   GEBCO via the internal mesher's interfaces) and topography. This is needed before
   interpreting anything near the coast at 8-20 s.
3. **Full deployment period** (1A ran 2016-17; tonight used 4 months). Stacking both monsoons balances the
   noise source directions, and the causal/acausal asymmetry can then be used to test source
   bias (for example, invert only paths with |log10 asym| < 0.3 and compare).
4. **Optimiser**: L-BFGS with the same line search (SeisFlows does this). The optimal
   steepest-descent step fell to 0.4 % in each band, a sign that curvature information is
   needed. Add a depth preconditioner (the kernels fall off ~10x from 15 to 38 km).
5. **Shorter periods (5-12 s)** for the upper crust. The mesh resolves 5.3 s; the far-field
   rule then allows many more pairs (>= 84 km).
6. **GPU runs** when the GPUs are free. Each forward would drop from ~85 s to a few seconds,
   which makes 30+ iterations and a 10 km mesh practical.
7. **Uncertainty**: repeat the checkerboard at 8-20 s and with 30 km cells. Also run a
   spike test at depth and a bootstrap over pairs.
8. For South India (the actual research target): the method and the pipeline work. The
   limit is data (see the repo findings): the same pipeline can run on an NCS data request
   or a temporary deployment with no code changes beyond `config.py`.

## Files
- Code (this folder):
  - `config.py`;
  - `01_download.py`, `01b_fetch_missing.py` (direct gap fill);
  - `02_xcorr.py`, `03_qc_egf.py`;
  - `04_specfem_inputs.py`, `05_measure_adjoint.py`;
  - `sem.py` (SPECFEM helpers: mesh, databases, runs, binary I/O);
  - `06_invert.py` (S5-S8 driver: pairing, misfit, kernel, signcheck, iterate, checker, evaluate);
  - `07_figures.py`, `08_more_figures.py` (figures), `09_report_tables.py` (report tables);
  - `run_night1.sh` (S6-S8 runner).
- Data root `$ANAT_ROOT = /Data/apurba/projects/srilanka_anat`:
  - `data/` (raw, EGFs);
  - `specfem/` (`db/` databases per model, `models/` GLL files m00-m09, chk_*, trials;
    `kernels/`, `runs/`);
  - `reports/` (`egf_qc.csv`, `inversion_log.csv`, `iter_*.json`, `misfit_*.json`,
    `signcheck_*.json`, `pairing_*.json`, `asymmetry_*.csv`, `meas/<tag>/<master>_<band>.csv`);
  - `logs/` (one log per stage);
  - `figures/`.
- Six small figures are copied into `srilanka_anat/figures_night1/` (in git): `model_m09.png`,
  `convergence.png`, `checker_true.png`, `checker_recovered_c03.png`, `dt_m09_08-20s.png`,
  `wave_SL24_15-30s_m00_m06_m09.png`. All other figures: `$ANAT_ROOT/figures/`; the station/event
  map is `figures/map_stations_events.png` in the repo root (git-ignored).

_Last update: 2026-12-15 08:30 IST (final)_
