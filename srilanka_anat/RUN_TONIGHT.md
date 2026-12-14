# Night 1: Sri Lanka ambient-noise adjoint tomography, draft run

**For Claude Code on wave1.** Apurba is away overnight. Run this end to end, unattended.
Do not ask questions. Where something is ambiguous, take the most reasonable reading,
write it in the report under "Decisions", and continue. Stop only at the hard stops below.

## Goal
A first, honest draft of ambient-noise adjoint tomography of the Sri Lanka crust
(the continuation of South India's Southern Granulite Terrain), using open data:
the 1A temporary broadband array (30 stations, 2016-17) plus GE.HALK, GE.MALK, II.PALK.
By morning we want: noise cross-correlations, EGF quality numbers, a working SPECFEM3D
forward/adjoint loop, iteration-0 kernels, and as many model iterations as time allows,
all written up in one report. A partial result with clear numbers beats a broken full one.

## Hard rules (from ../CLAUDE.md, repeated)
- Work only under `/Data/apurba`. Project root: `/Data/apurba/projects/srilanka_anat`
  (set `export ANAT_ROOT=/Data/apurba/projects/srilanka_anat`). Code stays in this repo.
- No `sudo`. Never edit SPECFEM or SeisFlows source. Don't touch `/home/archisman` projects
  or anything belonging to Pawan. Never delete files outside `$ANAT_ROOT`.
- Shared machine: check `nvidia-smi`, `top` and `df -h /Data` first. Use only GPUs that are
  idle, at most 2. Leave at least 25 % of CPU cores free. Keep `$ANAT_ROOT` under 300 GB.
- Long jobs run under `nohup` with logs in `$ANAT_ROOT/logs/`; poll them, don't block on them.
- Commit code changes and the report to this repo (`main`) as you go, with clear messages.
  Never commit data, waveforms, CSVs or large figures (they are git-ignored).
- If a stage fails twice for the same reason, write down why, skip what depends on it,
  and continue with what doesn't.

## Hard stops (stop the run and write the report)
- Fewer than 12 stations with usable data after S1, or fewer than 60 kept pairs in every
  band after S3: write the report with what was learned and stop before SPECFEM inversion
  (still do S4 and the S8 synthetic checkerboard if possible: it doesn't need the data).
- Any action would need sudo, writing outside `/Data/apurba`, or using a GPU that is busy.

## Stages

**S0. Survey (≤20 min).** Python env (ObsPy, NumPy, SciPy, matplotlib; the `seisflows`
conda env exists), SPECFEM3D_Cartesian location/version/build (CPU or CUDA, MPI),
GPUs, cores, disk. Write `reports/NIGHT1_REPORT.md` with an "Environment" section.
If SPECFEM3D_Cartesian is not built, build a private copy under
`/Data/apurba/software/` (configure with CUDA if available) without touching other copies.
Install missing Python packages into a user/conda env only.

**S1. Download (background).** `nohup python3 01_download.py > $ANAT_ROOT/logs/01.log 2>&1 &`.
Default window is 2016-07-01 to 2016-11-01 (4 months). While it runs, do S4 setup.
When done, check `reports/download_summary.csv`. If 1A turns out restricted or missing,
record it, and fall back to the longest window available for HALK/MALK/PALK + any 1A
stations that did download (then the hard stop above may apply).

**S2. Cross-correlation.** `python3 02_xcorr.py --nproc <~half the cores>`.
Sanity-check one day first (time it; extrapolate). Look at a few raw CCFs: is there a
causal/acausal arrival moving out with distance?

**S3. QC.** `python3 03_qc_egf.py`. Record kept-pair counts per band, the record-section
figures, and the distribution of SNR vs distance. Note any asymmetry (expected: ocean
microseism sources are uneven around an island; this is part of the research question).

**S4. SPECFEM setup.** `python3 04_specfem_inputs.py --band 15-30s --nproc <N>`, then
build the mesh with meshfem3D (internal mesher) from `specfem/inputs/mesh_summary.txt`:
- `SUPPRESS_UTM_PROJECTION = .false.`, `UTM_PROJECTION_ZONE = 44`, domain from config DL_BOX,
  depth 80 km, ~15 km elements, flat free surface (no topography tonight), Stacey
  absorbing boundaries on sides and bottom (`STACEY_ABSORBING_CONDITIONS = .true.`,
  `STACEY_INSTEAD_OF_FREE_SURFACE = .false.`).
- Starting model: the 1-D model in `config.MODEL_1D` (layers via the mesher's materials/
  interfaces, or `MODEL = default` then overwrite with a 1-D GLL model; your choice: say which).
- No ocean layer tonight (solid everywhere). Record this as a known limitation.
- Record length 300 s; DT from the stability report; seismograms `semd` (displacement).
- Use templates from the installed SPECFEM `EXAMPLES/` for exact file syntax; FORCESOLUTION
  syntax in `04_specfem_inputs.py` is the 4.x form: check it against the installed version.
Run ONE forward simulation (one master) and check: stable, wavefield sensible, run time.
Report run time per forward simulation and per adjoint (expected: minutes on one GPU).

**S5. EGF/synthetic pairing and initial misfit.** Noise CCFs have a phase that depends on
processing; decide empirically which pairing matches the synthetics. For the first master,
run `05_measure_adjoint.py --measure-only` four times: `--egf egf_S|egf_dS` x `--syn semd|semv`.
Choose the pairing with the highest median cc AND no systematic dt trend with distance
(a wrong pairing gives a near-constant offset of about a quarter period). Record the table.
Then forward-run all masters in the 1-D model and measure all of them (band 15-30 s):
total misfit, number of used measurements, histogram and map of dt.

**S6. Iteration-0 kernel, with checks.**
- For each master: forward run with `SAVE_FORWARD = .true.`, write adjoint sources
  (`05_measure_adjoint.py --adj-dir .../SEM`), adjoint run `SIMULATION_TYPE = 3`.
  Collect `beta_kernel` (and alpha/rho for the record).
- Sum over masters (`xcombine_sem`), smooth (`xsmooth_sem`, sigma_h = 25 km, sigma_v = 8 km).
- **Sign/scale check before any update (mandatory):** take the summed kernel K_beta and a
  uniform +1 % vs perturbation. Predicted dchi = sum(K_beta * 0.01 * volume) (SPECFEM kernels
  are w.r.t. ln vs: check its convention). Compute actual dchi by forward runs at +1 % vs
  for 3-4 masters (scale to all). Signs must agree and magnitude within ~30 %. If the sign
  is wrong, flip the adjoint-source sign in `05_measure_adjoint.py` (document it), redo S6.
- Figures: depth slices of the smoothed kernel at 5, 15, 25, 40 km with stations overlaid.

**S7. Model updates (as many as time allows, stop by 07:00 IST).**
Steepest descent or L-BFGS on ln vs, vp scaled to keep vp/vs, rho fixed.
Search direction = -smoothed K_beta, scaled so max |dln vs| = 2 % and 4 % (two trial
steps); evaluate misfit (forward + measure-only for all masters) for both; take the better
(or a parabola through 0, 2, 4 %). Accept only if total misfit decreases; otherwise halve
the step once, then stop the stage. Up to 3 iterations at 15-30 s, then (if time) switch to
10-25 s (re-run 03 keep flags apply automatically) for up to 3 more.
Per iteration log: misfit, number of measurements, step, dt RMS, max |dln vs|.
Keep every model under `specfem/models/m00, m01, ...`; never overwrite.

**S8. Synthetic checkerboard (if time, or if the data stop hits).**
Same geometry/masters/band: checkerboard vs (±5 %, ~60 km cells) on the 1-D model ->
synthetic "data" = forward runs -> invert from the 1-D model with the same S6/S7 code,
3 iterations. Figure: recovered vs true at 10 and 25 km depth. This says what the array
can resolve; it's needed for any interpretation of S7.

## Report: `reports/NIGHT1_REPORT.md` (commit it; keep updating it during the night)
Sections: Summary (5 lines: what worked, key numbers) | Environment | Data (stations,
days, gaps, access issues) | Cross-correlations and QC (kept pairs per band, figures) |
SPECFEM setup (mesh, DT, run times) | EGF/synthetic pairing table | Initial misfit |
Kernel and sign check (numbers) | Iterations table | Checkerboard | Decisions taken |
Problems and what failed | Limitations (no ocean layer, 1-D start, 4 months of data,
traveltime-only misfit, uneven noise sources) | Next steps.
Put figures in `$ANAT_ROOT/figures/` and list their paths in the report. Small summary
PNGs (<500 kB, at most 6) may be copied to `srilanka_anat/figures_night1/` and committed so
the chat side can see them.

## What not to do
- Don't tune endlessly to make a nice picture. Don't widen windows or drop measurements
  to force misfit down. Report the honest numbers.
- Don't start any job that would still be running after 08:00 IST.
