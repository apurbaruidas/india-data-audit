# Context for Claude Code on wave1

This repo is shared between two Claude sessions run by Apurba Ruidas (PhD, CEaS IISc;
supervisor Dr Pawan Bharadwaj; research: regional full waveform inversion with SPECFEM):

- a claude.ai chat (project "Research Strategy") that does literature review and writing,
  and pushes code here;
- Claude Code on wave1, which runs the code on real data.

They do not share conversation history. This file and the commit log are the hand-off.

## Goal of this repo
Audit openly archived broadband seismic data for the Indian plate, to decide whether a
regional FWI of South India (Dharwar craton, Southern Granulite Terrain) is possible with
open data (Track C of the PhD plan; stage 1 "data audit" of the review).

## Findings so far (2026-12-14)
- `scripts/india_open_stations.py` (IRIS fedcatalog + StationXML) found 959 archived
  broadband stations in 5-36N, 66-98E, but only 7 in South India (8-18N, 73-84E):
  4 Sri Lanka (1A 2016), G.HYB Hyderabad (1989-2007), 1 GEOFON (GE), 1 IN (likely Minicoy).
  Zero archived stations between 18N and 24N. The IISER Kolkata network (IK) is not in
  any FDSN archive. NCS (IN) waveforms are only on request, event windows for M>=5.5.
- Implication: open data alone cannot support a South India crustal FWI; options are an
  NCS data request, collaboration (NGRI, CSIR-4PI), stations outside India for
  teleseismic work, or a temporary deployment.

## Night 1 task (2026-12-14): Sri Lanka noise adjoint tomography
Open data cannot image South India's crust, so the first SPECFEM draft run uses the open
Sri Lanka 1A array (30 broadband stations, 2016-17) with ambient-noise cross-correlations.
Everything is in `srilanka_anat/`; the full brief is `srilanka_anat/RUN_TONIGHT.md`.
If asked to "run tonight's task", follow that file end to end.

### Night 1 result (2026-12-15, details in `srilanka_anat/reports/NIGHT1_REPORT.md`)
- Data and run:
  - pipeline works end to end on real data: 33 stations, 4 months; 199/103/42 pairs at
    8-20/10-25/15-30 s;
  - SPECFEM3D on CPU; sign check ratio 0.99;
  - 9 accepted iterations, m00 -> m09.
- Model:
  - the crust is ~3 % faster than `config.MODEL_1D` (93 % of the initial misfit is a bulk shift);
  - m09 has two fast highs (north-central and southwest).
- Caveats:
  - the 8-20 s stage degraded 10-30 s slightly (m06 is the most balanced model);
  - an unexplained +0.3 to +1.3 s period-dependent dt intercept remains;
  - a 60 km checkerboard is only weakly recovered (correlation 0.4).
- Next: joint multi-band L-BFGS from m06, ocean layer, full 2016-17 data, synthetic intercept test.

## Earlier next tasks (lower priority than Night 1)
1. Map `data/india_stations.csv` (stations by access and time coverage) -> `figures/`.
2. Check which open stations outside India are usable for teleseismic/surface-wave
   paths crossing South India.

## Rules on wave1
- Login `archisman` is a shared legacy account; work only under `/Data/apurba`.
- No `sudo`. Do not touch projects under `/home/archisman` (dotfiles only).
- Never edit SPECFEM or SeisFlows source. Ask before deleting files or changing past runs.
- `data/`, `figures/`, CSV and waveform files are git-ignored; commit code and notes only.
- Git uses Apurba's key via `core.sshCommand`; branch is `main`.
