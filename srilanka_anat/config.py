"""Shared settings for the Sri Lanka ambient-noise adjoint tomography draft run.

Every script imports this file. Change values here, not in the scripts.
All paths are under /Data/apurba (rule on wave1: work only there).
"""
import os

# ---- paths ---------------------------------------------------------------
ROOT = os.environ.get("ANAT_ROOT", "/Data/apurba/projects/srilanka_anat")
RAW = os.path.join(ROOT, "data", "raw")            # day-long miniSEED
STAXML = os.path.join(ROOT, "data", "stationxml")  # instrument responses
PROC = os.path.join(ROOT, "data", "proc")          # per-day preprocessed npz
XCORR = os.path.join(ROOT, "data", "xcorr")        # stacked cross-correlations
EGF = os.path.join(ROOT, "data", "egf")            # QC'd EGFs for inversion
SPECFEM_RUN = os.path.join(ROOT, "specfem")        # SPECFEM working dirs
FIG = os.path.join(ROOT, "figures")
REPORT = os.path.join(ROOT, "reports")

# ---- data selection ------------------------------------------------------
# Tonight: 4 months. Extend to the full deployment (2016-05-25 .. 2017-07-04)
# later by changing T_END and re-running 01 (it skips files already present).
T_START = "2016-07-01"
T_END = "2016-11-01"

# (network, station pattern, channel pattern)
SELECTION = [
    ("1A", "*", "HHZ"),       # Sri Lanka temporary broadband network, 30 sta
    ("GE", "HALK", "BHZ"),    # GEOFON Hakmana
    ("GE", "MALK", "BHZ"),    # GEOFON Mahakanadarawa
    ("II", "PALK", "BHZ"),    # GSN Pallekele
]
# Download domain (also used to reject stray stations)
DL_BOX = dict(minlatitude=5.5, maxlatitude=9.5, minlongitude=79.2, maxlongitude=82.4)

# ---- preprocessing / correlation ------------------------------------------
FS = 2.0                    # target sampling rate after decimation, Hz
PRE_FILT = (0.01, 0.015, 0.35, 0.45)  # response-removal taper, Hz (applied at FS)
ANTIALIAS_HZ = 0.4          # low-pass before decimating to FS
WHITEN_BAND = (1 / 60.0, 1 / 4.0)     # spectral whitening band, Hz (4-60 s)
TNORM_BAND = (1 / 50.0, 1 / 15.0)     # band for running-absolute-mean weights
TNORM_HALFWIN = 25.0        # s, half-window for running absolute mean
WIN_LEN = 3600.0            # s, correlation window
WIN_STEP = 1800.0           # s, 50 % overlap
MAX_LAG = 300.0             # s, kept lag range of each CCF
MIN_FILL = 0.8              # skip a window if <80 % of samples exist

# ---- QC ------------------------------------------------------------------
BANDS = {                   # name: (Tmin, Tmax) in seconds
    "08-20s": (8.0, 20.0),
    "10-25s": (10.0, 25.0),
    "15-30s": (15.0, 30.0),
}
U_SIGNAL = (2.0, 4.5)       # km/s group-velocity window for "signal"
SNR_MIN = 5.0
MIN_DIST_WAVELENGTHS = 2.0  # drop pairs closer than 2 wavelengths (far-field)

# ---- SPECFEM model / mesh (SPECFEM3D_Cartesian) -------------------------
UTM_ZONE = 44               # 78-84E, northern hemisphere
DEPTH_KM = 80.0
ELEMENT_KM = 15.0           # horizontal element size: >=5 GLL pts/wavelength at 10 s
# starting 1-D model: (top depth km, vp km/s, vs km/s, rho g/cc)
MODEL_1D = [
    (0.0, 6.00, 3.50, 2.70),
    (20.0, 6.60, 3.80, 2.90),
    (36.0, 8.00, 4.50, 3.30),
]
VPVS_FIXED = True           # invert vs only; scale vp to keep vp/vs

# ---- inversion -----------------------------------------------------------
STAGES = [                  # multiscale: (Tmin, Tmax, n_iterations)
    (15.0, 30.0, 3),
    (10.0, 25.0, 3),
]
SMOOTH_H_KM = 25.0
SMOOTH_V_KM = 8.0
STEP_TRIALS = (0.02, 0.04)  # max relative vs change per line-search trial
