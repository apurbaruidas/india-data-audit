# india-data-audit

Audit of openly archived broadband seismic data for the Indian plate region,
for regional full waveform inversion (Track C of the PhD plan).

## Run (on wave1)

    cd data
    python3 ../scripts/india_open_stations.py          # Indian plate box 5-36N, 66-98E
    python3 ../scripts/india_open_stations.py --south  # South India 8-18N, 73-84E

Outputs `india_stations.csv` and `india_networks.csv` in `data/` (not tracked by git).

## Sri Lanka ambient-noise adjoint tomography (draft run)

`srilanka_anat/`: download -> noise cross-correlation -> EGF QC -> SPECFEM3D inputs ->
traveltime measurement and adjoint sources. Brief for Claude Code: `srilanka_anat/RUN_TONIGHT.md`.
Settings in `srilanka_anat/config.py`; run scripts from inside `srilanka_anat/`.
