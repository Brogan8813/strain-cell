"""
RuCl3 - all-samples, all-techniques comparison
===============================================

Standalone script (does not import or modify any existing notebook / script).
All data it reads were COPIED into ./data/ (see ./data/MANIFEST.csv for the
original location and md5 of every file).

What it does
------------
1. Loads every RuCl3 chi(T) run (MPMS3 + PPMS-VSM), every heat-capacity run,
   the MvH loop, the rotator M(theta) series and the 35Cl NQR T1 recovery curves.
2. Converts everything to normalised units:
       chi_mol   = M/H * Mw/m              (emu mol^-1 Oe^-1, per mol RuCl3 = per Ru)
       chi_SI    = 4*pi*1e-6 * chi_mol     (m^3 mol^-1)
       M         = M_emu * Mw/(m*N_A*mu_B) (mu_B / Ru)
       chi/chi(300 K), chi/chi(20 K)       (shape only: removes mass errors)
       C/T                                 (J mol^-1 K^-2)
       d(chi T)/dT, C/T, 1/T1              each scaled to 1 at its max -> one common axis
3. Splits every file into its cooling / warming sweeps automatically.
4. Detects transitions:
     * low-T magnetic order: peaks of the Fisher specific heat d(chi T)/dT, 2.5-18 K
     * structural (~150-170 K): anomaly in d(1/chi)/dT and cool/warm hysteresis
     * heat capacity: peaks in C/T (low T) and background-subtracted C (100-200 K)
     * field-induced: peaks in dM/dH at 1.8 K and T_N(H) from the TB001X1 field series
5. Writes figures to ./figures/ and tables to ./results/ and prints a summary.

Run:   python rucl3_compare_all_samples.py           (from any directory)
"""

import os
import glob
import warnings

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.signal import savgol_filter, find_peaks
from scipy.optimize import curve_fit

warnings.filterwarnings("ignore", category=RuntimeWarning)

# ---------------------------------------------------------------------------
# Paths and constants
# ---------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIG = os.path.join(HERE, "figures")
RES = os.path.join(HERE, "results")
os.makedirs(FIG, exist_ok=True)
os.makedirs(RES, exist_ok=True)

MW = 207.43            # g/mol RuCl3
# TB001 (= TB001X1) is one crystal: one mass for every measurement of it (chi and heat capacity).
# Recorded 33 mg (Jan 2025 VSM + HC) and 34.0 mg (Nov 2026 MPMS3) -> 33.5 +- 0.5 mg; the Jun 2025
# MPMS3 header value 61.2 mg is an entry error. +-0.5 mg = +-1.5 % on every per-mol TB001X1 quantity.
TB001X1_MASS_MG = 33.5
TB001X1_MASS_ERR_MG = 0.5
N_A = 6.02214076e23
MU_B_EMU = 9.2740100783e-21   # erg/G
EMU_TO_MUB_PER_MOL = 1.0 / (N_A * MU_B_EMU)   # = 1/5585
CW_RANGE = (180.0, 300.0)     # K; above the ~150-170 K structural transition
LOWT_WINDOW = (2.5, 18.0)     # K; Fisher peak search
STRUCT_WINDOW = (110.0, 220.0)

# Fixed categorical order (one hue per batch, never cycled)
BATCH_COLOURS = {
    "TB001":  "#257de0",
    "TB002b": "#f2a600",
    "TB003":  "#ee7fac",
    "TB005":  "#008a17",
}
PIECE_COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
PIECE_MARKERS = ["", "o", "s", "^", "v", "D", "x", "+"]
REF_GREY = "#8c8c8c"
INK = "#222222"

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 200, "font.size": 10,
    "axes.titlesize": 11, "axes.labelsize": 10, "legend.fontsize": 7.5,
    "axes.grid": True, "grid.color": "#e3e3e3", "grid.linewidth": 0.6,
    "axes.edgecolor": "#555555", "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "lines.linewidth": 1.6,
    "legend.frameon": False,
})

# ---------------------------------------------------------------------------
# Sample catalogue - one entry per measured piece.
# mass in mg (cross-checked against the SAMPLE_MASS stored in each file header)
# orient: field direction where recorded in the file name / header comment
# files: (relative path inside data/magnetisation/<folder>, protocol label)
#        protocol "auto" = file holds both sweeps; labelled by direction.
# ---------------------------------------------------------------------------
SAMPLES = [
    # TB001 == TB001X1: ONE single crystal measured three times (and in HC). Suffixes X2, 2X2, ... are other,
    # smaller crystals from the same batch. Recorded masses 33 mg (Jan 2025, also the HC header) and 34.0 mg
    # (Nov 2026) agree within weighing/rounding. The Jun 2025 MPMS3 files carry SAMPLE_MASS = 61.2 mg, but their
    # chi(T) is 0.58x TB001X1 with a T-independent ratio (20-290 K, 0.01 and 7 T), i.e. the SAME crystal in the
    # same orientation: 61.2 mg is a header/entry error. All three use TB001X1_MASS_MG = 33.5 +- 0.5 mg;
    # header_mass keeps the value written in each file. See check_tb001x1_mass() below.
    dict(key="TB001X1 Jan25 VSM", batch="TB001", folder="TB001X1_PPMS-VSM_Jan2025", mass=TB001X1_MASS_MG,
         header_mass=33.0, inst="PPMS-VSM", date="2025-01", orient="H||ab", crystal="TB001X1",
         files=[("27-01-2025_RUCL3_TB001_0.1T_FCC.dat", "FCC"),
                ("27-01-2025_RUCL3_TB001_0.1T_00002FCW.dat", "FCW")]),
    dict(key="TB001X1 Jun25 MPMS3", batch="TB001", folder="TB001X1_MPMS3_Jun2025", mass=TB001X1_MASS_MG, base_field=0.01,
         header_mass=61.2, inst="MPMS3", date="2025-06", orient="H||ab", crystal="TB001X1",
         files=[("TB001_RuCl3_H-parra-ab_61p2_mg_11-06-25_FCC.dat", "FCC"),
                ("TB001_RuCl3_H-parra-ab_61p2_mg_11-06-25_ZFCW_00003.dat", "ZFCW"),
                ("TB001_RuCl3_H-parra-ab_61p2_mg_11-06-25_FCC_7T.dat", "FCC"),
                ("TB001_RuCl3_H-parra-ab_61p2_mg_11-06-25_ZFCW-7T.dat", "ZFCW")]),
    dict(key="TB001-2X2 1.7mg", batch="TB001", folder="TB001-2X2_1p7mg_MPMS3_Apr2025", mass=1.7,
         inst="MPMS3", date="2025-04", orient="H||ab",
         files=[("TTB001_2X2_RuCl3_MvT_FC_0p1T_1p7mg_MvT_FCC_01-04-25.dat", "FCC"),
                ("TB001_2X2_RuCl3_MvT_FC_0p1T_1p7mg_MvT_ZFCW_01-04-25_00001.dat", "ZFCW"),
                ("TB001_2X2_H_parra_ab_RuCl3_MvT_FC_0p1T_1p7mg_1-04-25_inital_cooling.dat", "FC-init")]),
    dict(key="TB001-2X3 0.9mg", batch="TB001", folder="TB001-2X3_0p9mg_MPMS3_Apr2025", mass=0.9,
         inst="MPMS3", date="2025-04", orient="H||ab",
         files=[("TB001_2X3_RuCl3_MvT_FC_0p1T_0p9mg_MvT_FCC_02-04-25.dat", "FCC"),
                ("TB001_2X3_RuCl3_MvT_FC_0p1T_0p9mg_MvT_ZFCW_02-04-25.dat", "ZFCW"),
                ("TB001_2X3_H_parra_ab_RuCl3_MvT_FC_0p1T_0p9mg_2-04-25_inital_cooling.dat", "FC-init")]),
    dict(key="TB001-crystal2 1.8mg", batch="TB001", folder="TB001-crystal2_1p8mg_MPMS3_Mar2025", mass=1.8,
         inst="MPMS3", date="2025-03", orient="not recorded (many domains)",
         files=[("TB001_RuCl3_second_stage_crystal2_MvT_FCC__0p1T_1p8_mg_31-03-25.dat", "FCC"),
                ("TB001_RuCl3_second_stage_crystal2_MvT_ZFCW_0p1T_1p8_mg_31-03-25.dat", "ZFCW"),
                ("TB001_RuCl3_second_stage_crystal2_MvT_FC_0p1T_1p8_mg_31-03-25_inital_cooling.dat", "FC-init")]),
    dict(key="TB001X1 Nov26 MPMS3", batch="TB001", folder="TB001X1_MPMS3_Nov2026", mass=TB001X1_MASS_MG,
         header_mass=34.0, inst="MPMS3", date="2026-11", orient="H||ab (inferred: chi(T) shape = H||ab runs to <1 %)", crystal="TB001X1",
         files=[("RuCl3_TB001X1_11112026_FCC.dat", "FCC"),
                ("RuCl3_TB001X1_11112026_FCW.dat", "FCW"),
                ("TB001X1_chiVTvH_10112026_0.1T_FCC_00002.dat", "auto")]),
    dict(key="TB001X2 0.5mg", batch="TB001", folder="TB001X2_0p5mg_PPMS-VSM_Feb2026", mass=0.5,
         inst="PPMS-VSM", date="2026-02", orient="not recorded (single crystal)",
         files=[("20-02-2026_RUCL3_TB001X2_0.1T_FCC_00001.dat", "FCC")]),
    dict(key="TB002b 42.7mg", batch="TB002b", folder="TB002b_42p7mg_MPMS3_Apr2025", mass=42.7,
         inst="MPMS3", date="2025-04", orient="H||ab",
         files=[("TB002b_RuCl3_H-parra-ab_42p7_mg_03-04-25_FCC_00001.dat", "FCC"),
                ("TB002b_RuCl3_H-parra-ab_42p7_mg_03-04-25_ZFCW.dat", "ZFCW"),
                ("TB002b_RuCl3_H-parra-ab_42p7_mg_03-04-25_FCW.dat", "FCW"),
                ("TB002b_RuCl3_H-parra-ab_42p7_mg_03-04-25_ZFCW_2.dat", "ZFCW"),
                ("TB002b_RuCl3_H-parra-ab_42p7_mg_03-04-25_inital_cooling.dat", "FC-init")]),
    dict(key="TB003X2 1.7mg", batch="TB003", folder="TB003X2_1p7mg_PPMS-VSM_2026", mass=1.7,
         inst="PPMS-VSM", date="2026-02/03", orient="H||ab",
         files=[("24-03-2026_RUCL3_TB003X2_0.1T_H_PARRA_ABPLANE_FCC_00002.dat", "FCC"),
                ("20-02-2026_RUCL3_TB003X2_0.1T_H_PARRA_ABPLANE_FCC.DAT", "FCC"),
                ("20-02-2026_RUCL3_TB003X2_0.1T_H_PARRA_ABPLANE_FCC_00001.dat", "FCC")]),
    dict(key="TB003X3 4.1mg", batch="TB003", folder="TB003X3_4p1mg_PPMS-VSM_Mar2026", mass=4.1,
         inst="PPMS-VSM", date="2026-03", orient="H||ab",
         files=[("30-03-2026_RUCL3_TB003X3_0.1T_H_PARRA_ABPLANE_FCC__00001.dat", "FCC")]),
    dict(key="TB005-2X1 88.1mg", batch="TB005", folder="TB005-2X1_88p1mg_MPMS3_Nov2026", mass=88.1,
         inst="MPMS3", date="2026-11", orient="not recorded",
         files=[("RuCl3_TB005-2X1_11112026_FCC.dat", "FCC"),
                ("RuCl3_TB005-2X1_11112026_FCW_00001.dat", "FCW")]),
]
SAMPLE_BY_KEY = {s["key"]: s for s in SAMPLES}

# Naming convention: TBnnn[a|b][Xn]
#   a  = material from the FIRST stage of the growth (not fully grown)  -> NOT compared with anything
#   b  = fully grown, comparable
#   Xn = n-th catalogued crystal of a multi-crystal batch (different crystals, comparable)
#   TB001 grew one big crystal, so "TB001" and "TB001X1" are the same crystal.
# First-stage ('a') pieces: data are copied into data/magnetisation/ for completeness, but they are
# deliberately left out of every figure, table and transition list below.
FIRST_STAGE_SAMPLES = [
    dict(key="TB001a small-xtals 1.8mg", batch="TB001a", folder="TB001a-smallcrystals_1p8mg_MPMS3_Mar2025", mass=1.8,
         inst="MPMS3", date="2025-03", orient="random (small crystals)",
         files=[("TB001a_RuCl3_small_crystals_MvT_FCC_0p1T_1p8_mg_28-03-25.dat", "FCC"),
                ("TB001a_RuCl3_Small_crystals_MvT_ZFCW_0p1T_p8_mg_26-03-25.dat", "ZFCW"),
                ("TB001a_RuCl3_small_crystals_MvT_FC_0p1T_1p8_mg_28-03-25_inital_cooling.dat", "FC-init")]),
    dict(key="TB001a foil 0.3mg", batch="TB001a", folder="TB001a-foil_0p3mg_MPMS3_Mar2025", mass=0.3,
         inst="MPMS3", date="2025-03", orient="not recorded",
         files=[("TB001_RuCl3_MvT_FC_0p1T_0p3_mg_26-03-25.dat", "FCC"),
                ("TB001_RuCl3_MvT_ZFC_0p1T_0p3_mg_26-03-25_00001.dat", "ZFCW")]),
    dict(key="TB002a colder-poly 3.9mg", batch="TB002a", folder="TB002a-colder-poly_3p9mg_MPMS3_Apr2025", mass=3.9,
         inst="MPMS3", date="2025-04", orient="polycrystal",
         files=[("TB002a_RuCl3_colder_side_polycrystalline_MvT_FCC_0p1T_3p9_mg_01-04-25.dat", "FCC"),
                ("TB002a_RuCl3_colder_side_polycrystalline_MvT_ZFCW_0p1T_3p9_mg_01-04-25.dat", "ZFCW"),
                ("TB002a_RuCl3_colder_side_polycrystalline_MvT_FC_0p1T_3p9_mg_1-04-25_inital_cooling.dat", "FC-init")]),
    dict(key="TB002a warmer-poly 2.1mg", batch="TB002a", folder="TB002a-warmer-poly_2p1mg_MPMS3_Mar2025", mass=2.1,
         inst="MPMS3", date="2025-03", orient="polycrystal / powder",
         files=[("TB002a_RuCl3_warmer_side_polycrystalline_MvT_ZFCW_0p1T_2p1_mg_31-03-25.dat", "ZFCW"),
                ("TB002a_RuCl3_warmer_side_polycrystalline_MvT_FC_0p1T_2p1_mg_31-03-25_inital_cooling.dat", "FC-init")]),
]


def LF(key):
    """Low ('base') field of a sample in tesla: 0.1 T for all except the Jun 2025 TB001X1 runs (100 Oe)."""
    return SAMPLE_BY_KEY[key].get("base_field", 0.1)

TB001X1_FIELD_FILES = {0.1: "TB001X1_chiVTvH_10112026_0.1T_FCC_00002.dat"}
for _h, _tag in [(1, "1"), (2, "2"), (3, "3"), (4, "4"), (5, "5"), (6, "6"), (6.5, "6p5"), (6.75, "6p75"), (7, "7")]:
    TB001X1_FIELD_FILES[_h] = f"TB001X1_chiVTvH_10112026_{_tag}T_FCC.dat"

HC_DIR = os.path.join(DATA, "heat_capacity", "TB001X1_PPMS-HC_2025")
HC_RUNS = [  # (file, label, field label); all TB001X1, zero field; renormalised to TB001X1_MASS_MG
    ("RuCl3_TB001_HeatCapacity_1.csv", "0 T fine (2.9-15 K)", "0 T"),
    ("28-03-2025_RuCl3_TB001_0T__001_300-3K.csv", "0 T 3-300 K", "0 T"),
    ("28-03-2025_RuCl3_TB001_0T__001_110-180K1.csv", "0 T 130-170 K", "0 T"),
]
# NOT COMPARABLE - excluded from all analysis and figures: the 9 T TB001X1 heat-capacity runs.
# The file names say H||c, but the sample canted during these measurements, giving the field an
# in-plane (H||ab) component of unknown size (consistent with no lambda peak surviving at 9 T).
# The files are copied into data/heat_capacity/ for completeness only.
HC_RUNS_NOT_COMPARABLE = [
    ("RuCl3_TB001_HC_9T_06-04-2025.csv", "9 T, sample canted (2.9-17 K)", "9 T"),
    ("07-04-2025_RuCl3_TB001_9T_ZFCW_coarse_Scan_15-300K_001.csv", "9 T, sample canted (15-300 K)", "9 T"),
    ("28-03-2025_RuCl3_TB001_9T__001_1.csv", "9 T, sample canted (uJ/K export)", "9 T"),
]

NQR_DIR = os.path.join(DATA, "nqr", "T1_processed_NovDec2025")
# file -> (T in K, set). Temperatures taken from NMR/RuCl3_Data_analysis/T1_plotting.ipynb
NQR_RUNS = {
    "894_T1.csv": (7.5, "Dec 2025"), "898_T1.csv": (20.0, "Dec 2025"), "903_T1.csv": (8.5, "Dec 2025"),
    "905_T1.csv": (9.5, "Dec 2025"), "907_T1.csv": (10.5, "Dec 2025"), "867_T1.csv": (9.0, "Nov 2025"),
    "869_T1.csv": (8.0, "Nov 2025"), "855_T1.csv": (10.0, "Nov 2025"), "857_T1.csv": (14.0, "Nov 2025"),
    "859_T1.csv": (18.0, "Nov 2025"), "861_T1.csv": (22.0, "Nov 2025"), "863_T1.csv": (26.0, "Nov 2025"),
}

REF_DIR = os.path.join(DATA, "reference_literature")

transitions = []   # rows appended by every detector


def add_transition(sample, batch, technique, quantity, branch, field_T, T, strength, kind, note=""):
    """rel_strength: relative peak prominence (magnetic) or signal/noise (structural)."""
    if kind.startswith("magnetic") or kind == "field-induced":
        conf = "strong" if strength >= 0.3 else ("weak" if strength >= 0.1 else "marginal")
    elif kind == "structural hysteresis":
        conf = "strong" if strength >= 0.02 else "weak"
    else:
        conf = "strong" if strength >= 10 else ("weak" if strength >= 6 else "marginal")
    transitions.append(dict(sample=sample, batch=batch, technique=technique, quantity=quantity,
                            branch=branch, field_T=field_T, T_K=round(float(T), 2),
                            rel_strength=round(float(strength), 3), confidence=conf, kind=kind, note=note))


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------
def read_qd_header(path):
    with open(path, encoding="latin-1") as f:
        lines = f.read().splitlines()
    info = {}
    for line in lines[:80]:
        if line.startswith("INFO,"):
            parts = line.split(",")
            info[parts[-1].strip()] = parts[1].strip()
    idx = next((i + 1 for i, l in enumerate(lines) if l.strip().lower() == "[data]"), None)
    return info, idx


def load_magnetometry(path):
    """Quantum Design MPMS3 / PPMS-VSM .dat -> DataFrame(time, T, H_Oe, M_emu), time ordered."""
    info, idx = read_qd_header(path)
    if idx is None:
        raise ValueError(f"No [Data] section in {path}")
    df = pd.read_csv(path, skiprows=idx, encoding="latin-1", low_memory=False)
    df.columns = [c.strip() for c in df.columns]

    def col(*names):
        for n in names:
            if n in df.columns and pd.to_numeric(df[n], errors="coerce").notna().sum() > 0:
                return pd.to_numeric(df[n], errors="coerce")
        return None

    t = col("Time Stamp (sec)", "Time")
    T = col("Temperature (K)")
    H = col("Magnetic Field (Oe)", "Field (Oe)")
    M = col("Moment (emu)", "DC Moment Free Ctr (emu)", "DC Moment Fixed Ctr (emu)")
    out = pd.DataFrame({"t": t if t is not None else np.arange(len(df)), "T": T, "H": H, "M": M})
    extra = col("Rotation Angle (deg)")
    if extra is not None:
        out["angle"] = extra
    out = out.dropna(subset=["T", "H", "M"]).sort_values("t").reset_index(drop=True)
    return out, info


def split_sweeps(T, min_span=1.5, min_pts=8):
    """Split a time-ordered temperature trace into monotonic cool / warm sweeps.
    Returns list of (index_array, 'cool'|'warm')."""
    T = np.asarray(T, float)
    if len(T) < min_pts:
        return []
    Ts = pd.Series(T).rolling(5, center=True, min_periods=1).median().values
    d = np.diff(Ts)
    tol = max(1e-3, 0.002 * np.nanmedian(np.abs(d[d != 0])) if np.any(d != 0) else 1e-3)
    s = np.where(d > tol, 1, np.where(d < -tol, -1, 0))
    s = pd.Series(s, dtype=float).replace(0, np.nan).ffill().bfill().fillna(1).to_numpy(copy=True)
    for _ in range(3):   # absorb short spurious runs into neighbours
        runs, start = [], 0
        for i in range(1, len(s) + 1):
            if i == len(s) or s[i] != s[start]:
                runs.append((start, i))
                start = i
        changed = False
        for a, b in runs:
            span = abs(Ts[min(b, len(Ts) - 1)] - Ts[a])
            if (b - a < min_pts or span < min_span) and len(runs) > 1:
                s[a:b] = np.nan
                changed = True
        s = pd.Series(s).ffill().bfill().to_numpy(copy=True)
        if not changed:
            break
    segs, start = [], 0
    for i in range(1, len(s) + 1):
        if i == len(s) or s[i] != s[start]:
            idx = np.arange(start, min(i + 1, len(T)))
            if len(idx) >= min_pts and np.ptp(T[idx]) >= min_span:
                segs.append((idx, "warm" if s[start] > 0 else "cool"))
            start = i
    return segs


def despike(T, y, nsig=6.0, win=41, n_pass=3):
    """Mask (True=keep). Same idea as the cleaning cell in RuCl3_MPMS_Nov_2026.ipynb:
    a point is a spike only if it sits > nsig * local robust sigma off the line joining
    its two neighbours AND both neighbours deviate the opposite way (-,+,- signature).
    Smooth steps / curvature (e.g. at T_N, or a Curie tail) are never flagged; end
    points are never flagged. Works on the data in temperature order."""
    T, y = np.asarray(T, float), np.asarray(y, float)
    keep = np.isfinite(y)
    if len(y) < 7:
        return keep
    order = np.argsort(T, kind="stable")
    for _ in range(n_pass):
        idx = order[keep[order]]
        t, v = T[idx], y[idx]
        s = np.zeros(len(v))
        dt = t[2:] - t[:-2]
        w = np.divide(t[1:-1] - t[:-2], dt, out=np.full(len(dt), 0.5), where=dt != 0)
        s[1:-1] = v[1:-1] - (v[:-2] + w * (v[2:] - v[:-2]))
        sig = 1.4826 * pd.Series(np.abs(s)).rolling(win, center=True, min_periods=5).median().values
        sig = np.maximum(sig, np.median(sig) + 1e-30)
        opp = np.zeros(len(s), bool)
        opp[1:-1] = (s[:-2] * s[1:-1] < 0) & (s[2:] * s[1:-1] < 0)
        bad = (np.abs(s) > nsig * sig) & opp
        if not bad.any():
            break
        keep[idx[bad]] = False
    return keep


def uniform(T, y, dT):
    order = np.argsort(T)
    T, y = np.asarray(T)[order], np.asarray(y)[order]
    Tu, inv = np.unique(np.round(T, 4), return_inverse=True)
    yu = np.bincount(inv, weights=y) / np.bincount(inv)
    Tg = np.arange(Tu.min(), Tu.max(), dT)
    return Tg, np.interp(Tg, Tu, yu), np.median(np.diff(Tu)) if len(Tu) > 2 else dT


def sg(Tg, yg, window_K, dT, deriv=0, poly=3):
    w = int(round(window_K / dT)) | 1
    w = max(w, (poly + 2) | 1)
    if w >= len(yg):
        w = (len(yg) - 1) | 1 if (len(yg) - 1) % 2 else len(yg) - 2
    if w <= poly:
        return None
    return savgol_filter(yg, w, poly, deriv=deriv, delta=dT)


MAX_NOISE = 0.10      # point-to-point robust scatter / median|chi|; good runs are 0.005-1.3 %
MAX_BG_RATIO = 0.5    # chi(300 K)/chi_max; RuCl3 gives ~0.06-0.33, a background-dominated run ~1


def run_quality(T, chi):
    """(relative point-to-point noise, chi(>280 K)/chi_max, fraction of negative chi)."""
    o = np.argsort(T)
    t, v = np.asarray(T)[o], np.asarray(chi)[o]
    if len(v) < 5:
        return np.inf, np.nan, 1.0
    dt = t[2:] - t[:-2]
    w = np.divide(t[1:-1] - t[:-2], dt, out=np.full(len(dt), 0.5), where=dt != 0)
    s = v[1:-1] - (v[:-2] + w * (v[2:] - v[:-2]))
    noise = 1.4826 * np.median(np.abs(s)) / (np.median(np.abs(v)) + 1e-30)
    bg = np.median(v[t > 280]) / np.max(v) if (t > 280).any() else np.nan
    return noise, bg, float(np.mean(v < 0))


# ---------------------------------------------------------------------------
# Build chi(T) runs
# ---------------------------------------------------------------------------
runs = []        # one dict per sweep
mass_check = []

for s in SAMPLES:
    for fname, proto in s["files"]:
        path = os.path.join(DATA, "magnetisation", s["folder"], fname)
        df, info = load_magnetometry(path)
        hdr_mass = info.get("SAMPLE_MASS", "")
        mass_check.append(dict(sample=s["key"], file=fname, catalogue_mass_mg=s["mass"], header_mass_mg=hdr_mass,
                               header_comment=info.get("SAMPLE_COMMENT", "")))
        nmol = s["mass"] * 1e-3 / MW
        for idx, direction in split_sweeps(df["T"].values):
            d = df.iloc[idx]
            H = d["H"].values
            Hnom = np.median(H)
            if abs(Hnom) < 1:      # zero-field segments carry no chi
                continue
            if proto == "auto":
                label = "FCC" if direction == "cool" else "FCW"
            elif proto == "ZFCW" and direction == "cool":
                continue           # the zero-field cool-down part of a ZFC protocol
            elif proto in ("FCC", "FC-init") and direction == "warm":
                label = proto + "(warm part)"
            elif proto in ("FCW",) and direction == "cool":
                label = "FC(cool part)"
            else:
                label = proto
            T = d["T"].values
            chi = d["M"].values / H / nmol              # emu mol^-1 Oe^-1
            keep = despike(T, chi) & np.isfinite(chi)
            noise, bg_ratio, neg = run_quality(T[keep], chi[keep])
            flag = ""
            if noise > MAX_NOISE or neg > 0.05:
                flag = "unusable: noise/sign"
            elif np.isfinite(bg_ratio) and bg_ratio > MAX_BG_RATIO:
                flag = "background-dominated"
            runs.append(dict(sample=s["key"], batch=s["batch"], inst=s["inst"], orient=s["orient"],
                             file=fname, proto=label, direction=direction, H_T=Hnom / 1e4,
                             T=T[keep], chi=chi[keep], M_muB=(d["M"].values / nmol * EMU_TO_MUB_PER_MOL)[keep],
                             n_removed=int((~keep).sum()), noise=noise, bg_ratio=bg_ratio, neg_frac=neg, flag=flag))

pd.DataFrame(mass_check).to_csv(os.path.join(RES, "mass_crosscheck.csv"), index=False)
for m in mass_check:
    hm = SAMPLE_BY_KEY[m["sample"]].get("header_mass")
    if SAMPLE_BY_KEY[m["sample"]].get("crystal") == "TB001X1":
        m["note"] = (f"header {m['header_mass_mg']} mg -> common TB001X1 mass {TB001X1_MASS_MG} +- {TB001X1_MASS_ERR_MG} mg"
                     + (" (header entry error)" if hm and hm > 40 else ""))
    else:
        m["note"] = f"header {hm} mg corrected to {m['catalogue_mass_mg']} mg" if hm else ""
pd.DataFrame(mass_check).to_csv(os.path.join(RES, "mass_crosscheck.csv"), index=False)
bad_mass = [m for m in mass_check if m["header_mass_mg"] not in ("", None) and not m["note"]
            and abs(float(m["header_mass_mg"]) - m["catalogue_mass_mg"]) > 0.05]
if bad_mass:
    print("WARNING mass mismatch catalogue vs header:")
    for m in bad_mass:
        print("   ", m)

run_quality_table = pd.DataFrame([dict(sample=r["sample"], file=r["file"], protocol=r["proto"], field_T=round(r["H_T"], 3),
                                       T_min=round(r["T"].min(), 2), T_max=round(r["T"].max(), 1), n_points=len(r["T"]),
                                       spikes_removed=r["n_removed"], rel_noise_pct=round(100 * r["noise"], 4),
                                       chi300_over_chimax=round(r["bg_ratio"], 3), neg_frac=round(r["neg_frac"], 2),
                                       flag=r["flag"] or "ok") for r in runs])
run_quality_table.to_csv(os.path.join(RES, "run_quality.csv"), index=False)


def pick_runs(sample=None, field=0.1, Tmin_below=None, Tmax_above=None, directions=("cool", "warm"),
              exclude_init=True, include_flagged=False):
    out = []
    for r in runs:
        if sample is not None and r["sample"] != sample:
            continue
        if r["flag"] and not include_flagged:
            continue
        if abs(r["H_T"] - field) > 0.02 * max(field, 0.01) + 0.001:
            continue
        if r["direction"] not in directions:
            continue
        if exclude_init and r["proto"].startswith("FC-init"):
            continue
        if Tmin_below is not None and r["T"].min() > Tmin_below:
            continue
        if Tmax_above is not None and r["T"].max() < Tmax_above:
            continue
        out.append(r)
    return out


def best_run(sample, field=0.1, lo=None, hi=None, prefer=("cool", "warm")):
    """Longest-coverage run of a sample, preferring cooling."""
    for d in prefer:
        c = pick_runs(sample, field, Tmin_below=lo, Tmax_above=hi, directions=(d,))
        if c:
            return max(c, key=lambda r: len(r["T"]))
    return None


def chi_at(r, T0, width=3.0):
    m = np.abs(r["T"] - T0) < width
    return np.nanmedian(r["chi"][m]) if m.sum() else np.nan


# ---------------------------------------------------------------------------
# Detectors
# ---------------------------------------------------------------------------
def fisher(r, lo=1.8, hi=25.0):
    m = (r["T"] >= lo) & (r["T"] <= hi)
    if m.sum() < 12 or r["T"][m].min() > 4.5 or r["T"][m].max() < 14:
        return None
    Tg, yg, spacing = uniform(r["T"][m], r["chi"][m] * r["T"][m], 0.02)
    window = max(0.8, 3.0 * spacing)
    d1 = sg(Tg, yg, window, 0.02, deriv=1)
    if d1 is None:
        return None
    edge = int(round(window / 0.02)) // 2
    return Tg[edge:-edge], d1[edge:-edge], window


def lowT_peaks(Tg, f, lo=LOWT_WINDOW[0], hi=LOWT_WINDOW[1], rel_prom=0.08):
    m = (Tg >= lo) & (Tg <= hi)
    if m.sum() < 10:
        return []
    x, y = Tg[m], f[m]
    rng = np.nanmax(y) - np.nanmin(y)
    if not np.isfinite(rng) or rng <= 0:
        return []
    pk, props = find_peaks(y, prominence=rel_prom * rng, distance=max(1, int(0.8 / (x[1] - x[0]))))
    return [(x[i], props["prominences"][j] / rng) for j, i in enumerate(pk)]


SEC_SNR = 4.0      # secondary-bump threshold, in units of the local noise of d(chiT)/dT
SEC_HI = 19.0


def secondary_bumps(Tg, f, snr_min=SEC_SNR):
    """Weak features ABOVE T_N that lowT_peaks misses because they are a few % of the T_N peak height.
    Fit a smooth cubic to d(chiT)/dT from T_N + 1.2 K to 19 K, then find positive bumps in the residual whose
    height is >= snr_min x the residual noise (MAD). Returns [(T, snr, height / Fisher-curve range)]."""
    m0 = (Tg >= LOWT_WINDOW[0]) & (Tg <= LOWT_WINDOW[1])
    if m0.sum() < 10:
        return []
    TN = Tg[m0][np.argmax(f[m0])]
    m = (Tg >= TN + 1.2) & (Tg <= SEC_HI)
    if m.sum() < 40 or Tg[m].max() < 14:
        return []
    x, y = Tg[m], f[m]
    res = y - np.polyval(np.polyfit(x, y, 3), x)
    noise = 1.4826 * np.median(np.abs(res - np.median(res))) + 1e-30
    rng = np.nanmax(f[m0]) - np.nanmin(f[m0])
    pk, props = find_peaks(res, height=snr_min * noise, distance=max(1, int(0.8 / (x[1] - x[0]))))
    edge = (x[pk] > x.min() + 0.4) & (x[pk] < x.max() - 0.6)       # ignore fit-edge artefacts
    return [(x[i], res[i] / noise, res[i] / rng) for i in pk[edge]]


def structural_anomaly(r, lo=80.0, hi=260.0):
    """Anomaly in d(1/chi)/dT on top of a smooth (quadratic) background, 110-220 K."""
    m = (r["T"] >= lo) & (r["T"] <= hi) & (r["chi"] > 0)
    if m.sum() < 25 or r["T"][m].min() > 105 or r["T"][m].max() < 230:
        return None
    Tg, yg, spacing = uniform(r["T"][m], 1.0 / r["chi"][m], 0.25)
    window = max(8.0, 4.0 * spacing)
    d1 = sg(Tg, yg, window, 0.25, deriv=1, poly=2)
    if d1 is None:
        return None
    edge = int(round(window / 0.25)) // 2
    Tg, d1 = Tg[edge:-edge], d1[edge:-edge]
    p = np.polyfit(Tg, d1, 2)
    res = d1 - np.polyval(p, Tg)
    noise = 1.4826 * np.median(np.abs(res - np.median(res))) + 1e-30
    w = (Tg >= STRUCT_WINDOW[0]) & (Tg <= STRUCT_WINDOW[1])
    if w.sum() < 5:
        return None
    i = np.argmax(np.abs(res[w]))
    return dict(Tg=Tg, res=res / noise, T=Tg[w][i], snr=abs(res[w][i]) / noise, sign=np.sign(res[w][i]))


def hysteresis(cool, warm, lo=90.0, hi=250.0):
    a, b = max(cool["T"].min(), warm["T"].min(), lo), min(cool["T"].max(), warm["T"].max(), hi)
    if b - a < 60:
        return None
    Tg = np.arange(a, b, 0.5)

    def smooth_interp(r):
        T, y, sp = uniform(r["T"], r["chi"], 0.25)
        ys = sg(T, y, max(3.0, 3 * sp), 0.25, poly=2)
        return np.interp(Tg, T, ys if ys is not None else y)

    c, w = smooth_interp(cool), smooth_interp(warm)
    rel = (w - c) / (0.5 * (w + c))
    base = (Tg > 225) | (Tg < 105)
    off = np.median(rel[base]) if base.sum() > 5 else 0.0
    rel = rel - off
    noise = 1.4826 * np.median(np.abs(rel[base] - np.median(rel[base]))) if base.sum() > 5 else np.nan
    inside = (Tg >= STRUCT_WINDOW[0]) & (Tg <= STRUCT_WINDOW[1])
    i = np.argmax(np.abs(rel[inside]))
    # loop-closing temperature: highest T (<= 200 K) at which |delta| still exceeds threshold,
    # i.e. where cooling and warming curves re-join on the way up
    thr = max(5 * noise, 0.003) if np.isfinite(noise) else 0.003
    above = np.flatnonzero((np.abs(rel) > thr) & (Tg >= STRUCT_WINDOW[0]) & (Tg <= 200))
    T_close = Tg[above.max()] if above.size else np.nan
    return dict(Tg=Tg, rel=rel, T=Tg[inside][i], amp=rel[inside][i], noise=noise, T_close=T_close, thr=thr)


def curie_weiss(T, C, theta, chi0):
    return C / (T - theta) + chi0


def fit_cw(r):
    m = (r["T"] >= CW_RANGE[0]) & (r["T"] <= CW_RANGE[1]) & np.isfinite(r["chi"])
    if m.sum() < 8 or np.ptp(r["T"][m]) < 60:
        return None
    try:
        p, cov = curve_fit(curie_weiss, r["T"][m], r["chi"][m], p0=(0.5, 20.0, 0.0), maxfev=20000)
        e = np.sqrt(np.diag(cov))
        return dict(C=p[0], C_err=e[0], theta=p[1], theta_err=e[1], chi0=p[2], chi0_err=e[2],
                    mu_eff=np.sqrt(8 * abs(p[0])), mu_eff_err=np.sqrt(8) * 0.5 / np.sqrt(abs(p[0])) * e[0])
    except Exception:
        return None


# ---------------------------------------------------------------------------
# Heat capacity
# ---------------------------------------------------------------------------
def load_hc(fname):
    path = os.path.join(HC_DIR, fname)
    with open(path, encoding="latin-1") as f:
        lines = f.read().splitlines()
    h = next(i for i, l in enumerate(lines) if l.startswith("Time Stamp (Seconds)"))
    df = pd.read_csv(path, skiprows=h, encoding="latin-1", low_memory=False)
    T = pd.to_numeric(df["Sample Temp (Kelvin)"], errors="coerce")
    ccol = next(c for c in df.columns if c.startswith("Samp HC (") and "Err" not in c)
    C = pd.to_numeric(df[ccol], errors="coerce")
    hdr = {l.split(",")[2].split(":")[0]: l.split(",")[1] for l in lines[:h] if l.startswith("INFO,") and l.count(",") >= 2}
    try:
        hdr_mass = float(hdr.get("MASS", "nan"))
    except ValueError:
        hdr_mass = np.nan
    if "J/mole-K" not in ccol:   # uJ/K -> J/mol/K with the common TB001X1 mass
        C = C * 1e-6 / (TB001X1_MASS_MG * 1e-3 / MW)
    elif np.isfinite(hdr_mass) and hdr_mass > 0:   # PPMS used the header mass: rescale to the common mass
        C = C * hdr_mass / TB001X1_MASS_MG
    cpl = pd.to_numeric(df.get("Sample Coupling (Percent)", pd.Series(np.nan, index=df.index)), errors="coerce")
    out = pd.DataFrame({"T": T, "C": C, "coupling": cpl}).dropna(subset=["T", "C"])
    out = out[(out["C"] > 0) & ((out["coupling"].isna()) | (out["coupling"] > 80))]
    out = out.sort_values("T").reset_index(drop=True)
    keep = despike(out["T"].values, out["C"].values / out["T"].values, nsig=5, win=7)
    return out[keep].reset_index(drop=True)


hc = {lab: (load_hc(f), fld) for f, lab, fld in HC_RUNS}

# literature references
namba_chi = pd.read_csv(os.path.join(REF_DIR, "Namba_raw_data.csv"), skipinitialspace=True)
namba_chi.columns = [c.strip() for c in namba_chi.columns]
namba_hc = pd.read_csv(os.path.join(REF_DIR, "Namba_data_HC.csv"), skipinitialspace=True)
namba_hc.columns = [c.strip() for c in namba_hc.columns]
# Namba_data_HC.csv holds C/T (J/mol/K^2) vs T - the curve compared with TB001 in
# 'Plotted Figures/Heat_capacity_per_K_RuCl3_TB001_Namba_compared_12_2_2025.png'.
# red_curve_C_over_T_vs_T_final.csv (also copied) peaks at ~4.7 K on a ~0.7 offset, i.e. its digitisation
# axes are not calibrated; it is NOT used.

# ---------------------------------------------------------------------------
# NQR 1/T1
# ---------------------------------------------------------------------------
def t1_model(t, M0, A, T1):
    return M0 * (1 - A * np.exp(-t / T1))


nqr_rows = []
for fname, (Tk, sset) in NQR_RUNS.items():
    p = os.path.join(NQR_DIR, fname)
    if not os.path.exists(p):
        continue
    arr = np.loadtxt(p, delimiter=",")
    t, y = arr[:, 0], arr[:, 1]
    try:   # same model + bounds as T1_plotting.ipynb
        popt, pcov = curve_fit(t1_model, t, y, p0=(y.max(), 0.73, 0.3 * t.max()),
                               bounds=([y.min(), 0.68, 0], [y.max(), 0.78, t.max()]))
        T1_ms, T1_err = popt[2], np.sqrt(np.diag(pcov))[2]
    except Exception:
        T1_ms, T1_err = np.nan, np.nan
    nqr_rows.append(dict(file=fname, set=sset, T_K=Tk, T1_ms=T1_ms, T1_err_ms=T1_err,
                         inv_T1_per_s=1e3 / T1_ms, inv_T1_err=1e3 * T1_err / T1_ms ** 2))
nqr = pd.DataFrame(nqr_rows).sort_values("T_K")
nqr.to_csv(os.path.join(RES, "nqr_T1_vs_T.csv"), index=False)

# ===========================================================================
# ANALYSIS
# ===========================================================================
summary_rows = []
fisher_cache = {}
peak_cache = {}


def prom_for(r):
    """Peak prominence threshold (fraction of the Fisher-curve range): lower for clean data."""
    return 0.04 if r["noise"] < 1e-3 else 0.08

for s in SAMPLES:
    key = s["key"]
    r300 = best_run(key, LF(key), hi=280)
    row = dict(sample=key, batch=s["batch"], instrument=s["inst"], date=s["date"], mass_mg=s["mass"],
               mass_err_mg=TB001X1_MASS_ERR_MG if s.get("crystal") == "TB001X1" else np.nan,
               orientation=s["orient"])
    if r300 is not None:
        row["chi_300K_emu_per_mol_Oe"] = chi_at(r300, 295, 6)
        row["chi_300K_SI_m3_per_mol"] = 4 * np.pi * 1e-6 * row["chi_300K_emu_per_mol_Oe"]
        cw = fit_cw(r300)
        if cw:
            row.update({f"CW_{k}": v for k, v in cw.items()})
            row["CW_fit_range_K"] = f"{CW_RANGE[0]:.0f}-{CW_RANGE[1]:.0f}"
            row["CW_run"] = f"{r300['file']} [{r300['proto']}]"
    rlow = best_run(key, LF(key), lo=4.5)
    if rlow is not None:
        row["chi_2K_over_chi_20K"] = chi_at(rlow, rlow["T"].min() + 0.2, 0.4) / chi_at(rlow, 20, 1.0)
    summary_rows.append(row)

    # low-T Fisher peaks on every 0.1 T sweep
    for r in pick_runs(key, LF(key), Tmin_below=4.5):
        fr = fisher(r)
        if fr is None:
            continue
        fisher_cache[(key, r["file"], r["direction"])] = fr
        peak_cache[(key, r["file"], r["direction"])] = lowT_peaks(fr[0], fr[1], rel_prom=prom_for(r))
        for T0, prom in peak_cache[(key, r["file"], r["direction"])]:
            add_transition(key, s["batch"], "magnetometry " + s["inst"], "d(chiT)/dT peak", r["proto"], round(r["H_T"], 2),
                           T0, prom, "magnetic order", f"{r['file']}; SG window {fr[2]:.2f} K")
        # weak secondary bumps above T_N (judged against the local noise, not the T_N peak height)
        main = [t for t, _ in peak_cache[(key, r["file"], r["direction"])]]
        for T0, snr, hrel in secondary_bumps(fr[0], fr[1]):
            if any(abs(T0 - t) < 0.5 for t in main):
                continue
            add_transition(key, s["batch"], "magnetometry " + s["inst"], "d(chiT)/dT bump above smooth bkg",
                           r["proto"], round(r["H_T"], 2), T0, hrel, "magnetic order",
                           f"{r['file']}; SNR {snr:.1f} vs local noise; height {100 * hrel:.1f}% of T_N peak")

    # structural: d(1/chi)/dT anomaly, every 0.1 T sweep spanning 105-230 K
    for r in pick_runs(key, LF(key), Tmin_below=105, Tmax_above=230):
        sa = structural_anomaly(r)
        if sa and sa["snr"] >= 5:
            kind = "structural (candidate)" if 115 <= sa["T"] <= 175 else "other high-T anomaly (check)"
            add_transition(key, s["batch"], "magnetometry " + s["inst"], "d(1/chi)/dT anomaly", r["proto"],
                           round(r["H_T"], 2), sa["T"], sa["snr"], kind, f"{r['file']}; SNR {sa['snr']:.1f}")

    # structural: cool vs warm hysteresis
    cools = pick_runs(key, LF(key), Tmin_below=100, Tmax_above=240, directions=("cool",))
    warms = pick_runs(key, LF(key), Tmin_below=100, Tmax_above=240, directions=("warm",))
    if cools and warms:
        hy = hysteresis(max(cools, key=lambda r: len(r["T"])), max(warms, key=lambda r: len(r["T"])))
        if hy is not None:
            fisher_cache[(key, "hyst")] = hy
            if np.isfinite(hy["T_close"]) and abs(hy["amp"]) > hy["thr"]:
                add_transition(key, s["batch"], "magnetometry " + s["inst"], "cool/warm hysteresis closes",
                               "cool vs warm", LF(key), hy["T_close"], abs(hy["amp"]), "structural hysteresis",
                               f"loop closes at {hy['T_close']:.1f} K; max |dchi/chi| {100 * abs(hy['amp']):.2f}% "
                               f"at {hy['T']:.1f} K (threshold {100 * hy['thr']:.2f}%)")

summary = pd.DataFrame(summary_rows)

# high-field chi(T) sweeps of samples other than the TB001X1 field series (e.g. TB001X1 Jun 2025 at 7 T)
high_field_fisher = {}
for r in runs:
    if r["flag"] or r["sample"] == "TB001X1 Nov26 MPMS3" or r["H_T"] < 0.5 or r["proto"].startswith("FC-init") or r["T"].min() > 4.5:
        continue
    fr = fisher(r)
    if fr is None:
        continue
    high_field_fisher[(r["sample"], r["file"], r["direction"])] = (r, fr)
    for T0, prom in lowT_peaks(fr[0], fr[1], rel_prom=prom_for(r)):
        add_transition(r["sample"], r["batch"], "magnetometry " + r["inst"], "d(chiT)/dT peak", r["proto"],
                       round(r["H_T"], 2), T0, prom, "magnetic order (field)", f"{r['file']}; {r['orient']}")

# heat-capacity transitions
for lab, (d, fld) in hc.items():
    T, CT = d["T"].values, d["C"].values / d["T"].values
    lowm = (T > 2.5) & (T < 18)
    if lowm.sum() > 15:
        Tg, yg, sp = uniform(T[lowm], CT[lowm], 0.02)
        ys = sg(Tg, yg, max(0.3, 3 * sp), 0.02, poly=2)
        for T0, prom in lowT_peaks(Tg, ys if ys is not None else yg, rel_prom=0.05):
            add_transition("TB001X1 Jan25 VSM", "TB001", "heat capacity PPMS", "C/T peak", lab, 9.0 if fld == "9 T" else 0.0,
                           T0, prom, "magnetic order", lab)
    hm = (T > 100) & (T < 200)
    if hm.sum() > 25:
        Th, Ch = T[hm], d["C"].values[hm]
        p = np.polyfit(Th, Ch, 3)
        res = Ch - np.polyval(p, Th)
        Tg, rg, sp = uniform(Th, res, 0.25)
        rs = sg(Tg, rg, max(3.0, 3 * sp), 0.25, poly=2)
        rs = rs if rs is not None else rg
        noise = 1.4826 * np.median(np.abs(rs - np.median(rs)))
        i = np.argmax(rs)
        n_hi = int(np.sum(np.abs(res) > 4 * 1.4826 * np.median(np.abs(res - np.median(res)))))
        if rs[i] > 4 * noise:
            add_transition("TB001X1 Jan25 VSM", "TB001", "heat capacity PPMS", "C - smooth background", lab,
                           9.0 if fld == "9 T" else 0.0, Tg[i], rs[i] / noise, "structural (candidate)",
                           f"{lab}; dC={rs[i]:.2f} J/mol/K, SNR {rs[i] / noise:.1f}; "
                           f"{n_hi} raw point(s) > 4 sigma" + (" - single-point spike: possible latent heat "
                           "of a first-order transition, or a glitch; re-measure to confirm" if n_hi <= 2 else ""))

# MvH at 1.8 K - field-induced transitions
mvh, _ = load_magnetometry(os.path.join(DATA, "magnetisation", "TB001X1_MPMS3_Jun2025",
                                        "TB001_RuCl3_H-parra-ab_61p2_mg_11-06-25_MvH-1p8K.dat"))
nmol_61 = TB001X1_MASS_MG * 1e-3 / MW   # common TB001X1 mass (Jun 2025 header said 61.2 mg)
mvh["B_T"] = mvh["H"] / 1e4
mvh["M_muB"] = mvh["M"] / nmol_61 * EMU_TO_MUB_PER_MOL
up = mvh.iloc[:int(np.argmax(mvh["B_T"].values)) + 1]
Bg, Mg, spB = uniform(up["B_T"].values, up["M_muB"].values, 0.01)
dMdB = sg(Bg, Mg, max(0.4, 3 * spB), 0.01, deriv=1, poly=3)
edgeB = int(round(max(0.4, 3 * spB) / 0.01)) // 2
Bg_d, dMdB = Bg[edgeB:-edgeB], dMdB[edgeB:-edgeB]
mB = Bg_d > 1.0
rngB = np.ptp(dMdB[mB])
pkB, prB = find_peaks(dMdB[mB], prominence=0.08 * rngB)
mvh_peaks = [(Bg_d[mB][i], prB["prominences"][j] / rngB) for j, i in enumerate(pkB)]
for B0, prom in mvh_peaks:
    add_transition("TB001X1 Jun25 MPMS3", "TB001", "magnetometry MPMS3", "dM/dH peak (field sweep up)", "1.8 K",
                   round(B0, 2), 1.8, prom, "field-induced", f"H_c = {B0:.2f} T at 1.8 K, H||ab")
# If dM/dH is still rising at the top of the sweep the critical field is >= B_max;
# report instead the field of maximum curvature d2M/dH2 (onset of the steep rise).
d2MdB = sg(Bg, Mg, max(0.8, 6 * spB), 0.01, deriv=2, poly=3)
edge2 = int(round(max(0.8, 6 * spB) / 0.01)) // 2
Bg_2, d2MdB = Bg[edge2:-edge2], d2MdB[edge2:-edge2]
m2 = (Bg_2 > 1.0) & (Bg_2 < Bg_2.max() - 0.1)
mvh_onset = Bg_2[m2][np.argmax(d2MdB[m2])]
mvh_rising_at_end = dMdB[-1] >= 0.95 * dMdB.max()
add_transition("TB001X1 Jun25 MPMS3", "TB001", "magnetometry MPMS3", "d2M/dH2 max (onset of steep rise)", "1.8 K",
               round(mvh_onset, 2), 1.8, 1.0, "field-induced",
               f"onset {mvh_onset:.2f} T; dM/dH still rising at {Bg_d.max():.2f} T -> H_c >= sweep max"
               if mvh_rising_at_end else f"onset {mvh_onset:.2f} T")

# TB001X1 T_N(H)
tnh_rows = []
fisher_field = {}
for Hn, fname in TB001X1_FIELD_FILES.items():
    df, _ = load_magnetometry(os.path.join(DATA, "magnetisation", "TB001X1_MPMS3_Nov2026", fname))
    nmol = SAMPLE_BY_KEY["TB001X1 Nov26 MPMS3"]["mass"] * 1e-3 / MW
    for idx, direction in split_sweeps(df["T"].values):
        d = df.iloc[idx]
        T, chi = d["T"].values, (d["M"] / d["H"]).values / nmol
        if T.min() > 4.5:
            continue
        keep = despike(T, chi)
        r = dict(T=T[keep], chi=chi[keep])
        fr = fisher(r)
        if fr is None:
            continue
        fisher_field[(Hn, direction)] = (r, fr)
        pks = lowT_peaks(fr[0], fr[1], rel_prom=0.04)
        for T0, prom in pks:
            tnh_rows.append(dict(field_T=Hn, branch=direction, T_peak_K=round(T0, 2), rel_prominence=round(prom, 3)))
            if Hn != 0.1:   # 0.1 T already logged above
                add_transition("TB001X1 Nov26 MPMS3", "TB001", "magnetometry MPMS3", "d(chiT)/dT peak",
                               "FCC" if direction == "cool" else "FCW", Hn, T0, prom, "magnetic order (field)", fname)
tnh = pd.DataFrame(tnh_rows)


def check_tb001x1_mass():
    """TB001 == TB001X1 is one crystal: its mass-normalised chi(T) must agree between measurements.
    For every TB001-batch run, chi_run/chi_ref is evaluated in 5 temperature bands (ref = TB001X1 Nov 2026,
    same field: 0.1 T file for low-field runs, the 7 T field-series file for 7 T runs).
    A T-independent ratio (small spread) => same crystal & orientation, differing only by normalisation;
    mass_to_match_ref = mass_used * ratio.  A drifting ratio => different crystal or orientation."""
    ref01 = [r for r in runs if r["sample"] == "TB001X1 Nov26 MPMS3" and r["file"].startswith("RuCl3_TB001X1")
             and r["direction"] == "cool"][0]
    ref7 = max([fisher_field[k][0] for k in fisher_field if k[0] == 7], key=lambda r: r["T"].max())

    def smooth_at(r, Tg):
        o = np.argsort(r["T"])
        y = pd.Series(r["chi"][o]).rolling(9, center=True, min_periods=1).median().values
        return np.interp(Tg, r["T"][o], y, left=np.nan, right=np.nan)

    bands = [(20, 50), (50, 100), (100, 130), (180, 240), (240, 290)]
    rows = []
    for r in runs:
        if r["batch"] != "TB001" or r["flag"] or r["proto"].startswith("FC-init"):
            continue
        ref = ref7 if r["H_T"] > 1 else ref01
        q = np.array([np.nanmedian(smooth_at(r, np.linspace(a, b, 40)) / smooth_at(ref, np.linspace(a, b, 40)))
                      for a, b in bands])
        s_ = SAMPLE_BY_KEY[r["sample"]]
        spread = 100 * np.nanstd(q) / np.nanmedian(q)
        same = s_.get("crystal") == "TB001X1"
        rows.append(dict(sample=r["sample"], file=r["file"], protocol=r["proto"], field_T=round(r["H_T"], 2),
                         header_mass_mg=s_.get("header_mass", s_["mass"]), mass_used_mg=s_["mass"],
                         **{f"ratio_{a}-{b}K": round(v, 3) for (a, b), v in zip(bands, q)},
                         ratio_spread_pct=round(spread, 1),
                         mass_to_match_ref_mg=round(s_["mass"] * np.nanmedian(q), 1),
                         verdict=("same crystal (TB001X1)" if same else "other crystal") +
                         ("; consistent shape" if spread < 2 else "; chi(T) SHAPE differs from TB001X1")))
    return pd.DataFrame(rows)


tb001_mass = check_tb001x1_mass()
tb001_mass.to_csv(os.path.join(RES, "TB001X1_mass_consistency.csv"), index=False)
tnh.to_csv(os.path.join(RES, "TB001X1_TN_vs_field.csv"), index=False)

trans = pd.DataFrame(transitions)


STRUCT_HYST_MAX = 50.0   # K; largest cooling-warming split accepted for one hysteretic structural transition


def _is_cool(branch):
    return "C" in str(branch) and "W" not in str(branch)


def _confirmed(i, row):
    """True if another sweep/run of the same sample, technique and field sees the same feature.
    magnetic: within +-1 K.
    structural: a first-order stacking transition is hysteretic, so the cooling anomaly sits BELOW the warming one.
      A cooling anomaly is confirmed by a warming anomaly 0-50 K above it (and vice versa); same-direction
      repeats within +-25 K also count; the hysteresis loop-closing T is confirmed by a warming anomaly within 10 K."""
    o = trans[(trans.index != i) & (trans["sample"] == row["sample"]) & (trans["technique"] == row["technique"])
              & (trans["field_T"] == row["field_T"])
              & ((trans["branch"] != row["branch"]) | (trans["note"] != row["note"]))]
    if row["kind"].startswith("magnetic"):
        o = o[o["kind"] == row["kind"]]
        return bool((np.abs(o["T_K"] - row["T_K"]) <= 1.0).any())
    if row["kind"] == "structural (candidate)":
        oc = o[o["kind"] == "structural (candidate)"]
        same = oc[oc["branch"].map(_is_cool) == _is_cool(row["branch"])]
        opp = oc[oc["branch"].map(_is_cool) != _is_cool(row["branch"])]
        d = (opp["T_K"] - row["T_K"]) if _is_cool(row["branch"]) else (row["T_K"] - opp["T_K"])
        hy = o[o["kind"] == "structural hysteresis"]
        return bool((np.abs(same["T_K"] - row["T_K"]) <= 25.0).any() or ((d >= -2) & (d <= STRUCT_HYST_MAX)).any()
                    or (not _is_cool(row["branch"]) and (np.abs(hy["T_K"] - row["T_K"]) <= 10.0).any()))
    if row["kind"] == "structural hysteresis":
        w = o[(o["kind"] == "structural (candidate)") & ~o["branch"].map(_is_cool)]
        return bool((np.abs(w["T_K"] - row["T_K"]) <= 10.0).any())
    o = o[o["kind"] == row["kind"]]
    return bool((np.abs(o["T_K"] - row["T_K"]) <= 25.0).any())


trans["confirmed_by_other_sweep"] = [_confirmed(i, r) for i, r in trans.iterrows()]
trans["shown_in_map"] = (trans["confidence"] == "strong") | trans["confirmed_by_other_sweep"]
trans = trans.sort_values(["kind", "batch", "sample", "T_K"])
trans.to_csv(os.path.join(RES, "all_transitions.csv"), index=False)
summary.to_csv(os.path.join(RES, "sample_summary.csv"), index=False)

# ===========================================================================
# FIGURES
# ===========================================================================
BATCHES = list(BATCH_COLOURS)
batch_pieces = {b: [s["key"] for s in SAMPLES if s["batch"] == b] for b in BATCHES}
piece_colour = {}
for b, keys in batch_pieces.items():
    for i, k in enumerate(keys):
        piece_colour[k] = PIECE_COLOURS[i % len(PIECE_COLOURS)]
LS = {"cool": "-", "warm": "--"}


def save(fig, name):
    fig.savefig(os.path.join(FIG, name), bbox_inches="tight")
    plt.close(fig)
    print("  wrote figures/" + name)


def legend_dirs(ax):
    h = [Line2D([], [], color=INK, ls="-", label="cooling (FCC)"),
         Line2D([], [], color=INK, ls="--", label="warming (FCW / ZFCW)")]
    return h


def hc_norm_ct(lo=2.0, hi=20.0, label="0 T fine (2.9-15 K)"):
    d = hc[label][0]
    m = (d["T"] > lo) & (d["T"] < hi)
    T, CT = d["T"][m].values, (d["C"] / d["T"])[m].values
    return T, CT / CT.max()


print("\nFigures:")

# ---- Fig 1: overview chi_mol and chi/chi(300K) -------------------------------
fig, axes = plt.subplots(1, 3, figsize=(17, 5.6))
handles = []
for s in SAMPLES:
    r = best_run(s["key"], LF(s["key"]), lo=5, hi=250)
    if r is None:
        continue
    c = BATCH_COLOURS[s["batch"]]
    ipc = batch_pieces[s["batch"]].index(s["key"])
    ls = ["-", "--", ":", "-."][ipc % 4]
    st = dict(ls=ls, color=c, lw=1.3, marker=PIECE_MARKERS[ipc], ms=5, mfc="white", mew=1.0,
              markevery=0.08)
    o = np.argsort(r["T"])
    T, chi = r["T"][o], r["chi"][o]
    lab = f"{s['key']} ({s['orient'].split(' (')[0]}, {r['proto']})"
    axes[0].plot(T, chi, label=lab, **st)
    axes[1].plot(T, chi / chi_at(r, 295, 6), **st)
    axes[2].plot(T, 1 / chi, **st)
    cw = fit_cw(r)
    if cw:
        Tf = np.linspace(100, 300, 200)
        axes[2].plot(Tf, 1 / curie_weiss(Tf, cw["C"], cw["theta"], cw["chi0"]), color=c, lw=0.7, alpha=0.6)
nam = namba_chi
axes[0].plot(nam["x"], nam["y"], "o", ms=3, mfc="none", color=REF_GREY, label="Namba et al. (reference)")
axes[0].set_yscale("log")
axes[0].set_ylabel(r"$\chi_{mol}=M/H$ (emu mol$^{-1}$ Oe$^{-1}$)")
axes[0].set_title("(a) Molar susceptibility, low field")
axes[1].set_ylabel(r"$\chi(T)/\chi(300\,\mathrm{K})$")
axes[1].set_title("(b) Normalised to 300 K (removes mass error)")
axes[1].set_yscale("log")
axes[2].set_ylabel(r"$1/\chi_{mol}$ (mol Oe emu$^{-1}$)")
axes[2].set_title(f"(c) Inverse; thin lines = CW fit {CW_RANGE[0]:.0f}-{CW_RANGE[1]:.0f} K")
axes[2].set_ylim(0, None)
for a in axes:
    a.set_xlabel("Temperature (K)")
    a.set_xlim(0, 305)
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.16))
fig.suptitle(r"RuCl$_3$: all samples, $\mu_0H$ = 0.1 T (TB001X1 Jun 2025: 0.01 T); one representative sweep per piece, colour = batch)", y=1.02)
flagged = sorted({f"{r['sample']}: {r['file']} ({r['flag']})" for r in runs if r["flag"]})
if flagged:
    fig.text(0.5, -0.25, "Excluded from analysis (see results/run_quality.csv):\n" + "\n".join(flagged),
             ha="center", va="top", fontsize=7.5, color="#555555")
save(fig, "fig01_chi_overview_all_samples.png")

# ---- Fig 2: low-T per batch, chi/chi(20K) and Fisher, with HC overlay --------
Thc, CThc = hc_norm_ct()
fig, axes = plt.subplots(2, len(BATCHES), figsize=(4.0 * len(BATCHES), 7.8), sharex=True)
for j, b in enumerate(BATCHES):
    a1, a2 = axes[0, j], axes[1, j]
    a2.fill_between(Thc, 0, CThc, color=REF_GREY, alpha=0.25, lw=0, label=f"C/T TB001X1 {TB001X1_MASS_MG:g} mg, 0 T (norm.)")
    for k in batch_pieces[b]:
        for r in pick_runs(k, LF(k), Tmin_below=4.5):
            o = np.argsort(r["T"])
            m = r["T"][o] <= 25
            c = piece_colour[k]
            a1.plot(r["T"][o][m], r["chi"][o][m] / chi_at(r, 20, 1.0), LS[r["direction"]], color=c, lw=1.2,
                    label=f"{k} {r['proto']}")
            fr = fisher_cache.get((k, r["file"], r["direction"]))
            if fr is not None:
                Tg, f = fr[0], fr[1]
                mm = (Tg > 2.5) & (Tg < 22)
                a2.plot(Tg, f / np.nanmax(f[mm]), LS[r["direction"]], color=c, lw=1.2)
                for T0, prom in peak_cache.get((k, r["file"], r["direction"]), []):
                    a2.plot(T0, np.interp(T0, Tg, f) / np.nanmax(f[mm]), "v", color=c, ms=8, mec="white", mew=1.5)
    a1.set_title(b)
    a1.legend(fontsize=6.3, loc="upper right")
    a2.set_ylim(-0.3, 1.15)
    a2.set_xlabel("Temperature (K)")
    a1.set_xlim(1.5, 22)
    for T0 in (7.0, 14.0):
        a1.axvline(T0, color=REF_GREY, lw=0.8, ls=":")
        a2.axvline(T0, color=REF_GREY, lw=0.8, ls=":")
axes[0, 0].set_ylabel(r"$\chi(T)/\chi(20\,\mathrm{K})$")
axes[1, 0].set_ylabel(r"$d(\chi T)/dT$ and $C/T$ (scaled to max = 1)")
axes[1, 0].legend(handles=[Line2D([], [], color=REF_GREY, lw=6, alpha=0.4, label=f"C/T TB001X1 {TB001X1_MASS_MG:g} mg, 0 T"),
                           Line2D([], [], marker="v", ls="", color=INK, label="detected peak")] + legend_dirs(None),
                  loc="upper right", fontsize=6.5)
fig.suptitle(r"Low-temperature magnetic order: $\chi$ and Fisher heat capacity $d(\chi T)/dT$ vs heat capacity  "
             r"(dotted: 7 K ABC-stacked zigzag, 14 K stacking-fault phase)", y=1.0)
fig.tight_layout()
save(fig, "fig02_lowT_order_by_batch_with_HC.png")

# ---- Fig 3: structural transition (cool vs warm, d(1/chi)/dT, HC) -----------
fig, axes = plt.subplots(1, 3, figsize=(17, 5.4))
for s in SAMPLES:
    k = s["key"]
    hy = fisher_cache.get((k, "hyst"))
    c = BATCH_COLOURS[s["batch"]]
    ls = ["-", "--", ":", "-."][batch_pieces[s["batch"]].index(k) % 4]
    if hy is not None:
        axes[0].plot(hy["Tg"], 100 * hy["rel"], ls=ls, color=c, lw=1.2, label=k)
    for r in pick_runs(k, LF(k), Tmin_below=105, Tmax_above=230):
        sa = structural_anomaly(r)
        if sa is not None:
            axes[1].plot(sa["Tg"], sa["res"], LS[r["direction"]], color=c, lw=1.0, alpha=0.9)
axes[0].axhline(0, color=INK, lw=0.6)
axes[0].set_ylabel(r"$(\chi_{warm}-\chi_{cool})/\chi$ (%)")
axes[0].set_title("(a) Thermal hysteresis, low field")
axes[0].legend(fontsize=6.5, ncol=2)
axes[0].set_ylim(-2, 10)   # TB005-2X1 loop reaches ~9 %
axes[1].set_ylabel(r"$d(1/\chi)/dT$ minus quadratic bkg. (units of noise $\sigma$)")
axes[1].set_title("(b) Anomaly in d(1/chi)/dT (solid cool, dashed warm)")
axes[1].axhspan(-5, 5, color=REF_GREY, alpha=0.15, lw=0)
axes[1].set_ylim(-40, 40)
for lab, col in [("0 T 130-170 K", "#257de0"), ("0 T 3-300 K", "#f47230")]:
    d = hc[lab][0]
    m = (d["T"] > 100) & (d["T"] < 200)
    Th, Ch = d["T"][m].values, d["C"][m].values
    p = np.polyfit(Th, Ch, 3)
    axes[2].plot(Th, Ch - np.polyval(p, Th), "o-", ms=3, lw=0.8, color=col, label=f"TB001 {lab}")
axes[2].axhline(0, color=INK, lw=0.6)
axes[2].set_ylabel(r"$C - C_{bkg}$ (J mol$^{-1}$ K$^{-1}$), cubic bkg 100-200 K")
axes[2].set_title("(c) Heat capacity, background removed")
axes[2].legend()
for a in axes:
    a.set_xlabel("Temperature (K)")
    a.set_xlim(95, 235)
    a.axvspan(150, 170, color=REF_GREY, alpha=0.12, lw=0)
fig.suptitle("High-temperature (structural) transition - shaded 150-170 K: literature monoclinic/rhombohedral "
             "stacking transition range", y=1.02)
fig.tight_layout()
save(fig, "fig03_structural_transition.png")

# ---- Fig 4: heat capacity overview --------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
hc_cols = {"0 T fine (2.9-15 K)": "#257de0", "0 T 3-300 K": "#f47230", "0 T 130-170 K": "#00b894"}
for lab, (d, fld) in hc.items():
    axes[0].plot(d["T"], d["C"] / d["T"], "o-", ms=2.5, lw=0.8, color=hc_cols[lab], label=lab)
    axes[1].plot(d["T"], d["C"], "o-", ms=2.5, lw=0.8, color=hc_cols[lab], label=lab)
axes[0].plot(namba_hc["x"], namba_hc["y"], "o", ms=3, mfc="none", color=REF_GREY, label="Namba et al. C/T (ref.)")
axes[0].set_xlim(0, 20)
axes[0].set_ylim(0, None)
axes[0].set_ylabel(r"$C_p/T$ (J mol$^{-1}$ K$^{-2}$)")
axes[0].set_title(f"(a) C/T, low temperature, TB001X1 {TB001X1_MASS_MG:g} mg")
axes[0].legend()
axes[1].plot(namba_hc["x"], namba_hc["x"] * namba_hc["y"], "o", ms=3, mfc="none", color=REF_GREY,
             label="Namba et al. (ref., C = T x C/T)")
axes[1].set_xscale("log")
axes[1].set_yscale("log")
axes[1].set_ylabel(r"$C_p$ (J mol$^{-1}$ K$^{-1}$)")
axes[1].set_title("(b) C, full range")
axes[1].axhline(4 * 3 * 8.314, color=REF_GREY, ls=":", lw=0.8)
axes[1].text(3.5, 4 * 3 * 8.314 * 1.08, "Dulong-Petit 12R", color=REF_GREY, fontsize=8)
for a in axes:
    a.set_xlabel("Temperature (K)")
fig.tight_layout()
save(fig, "fig04_heat_capacity.png")

# ---- Fig 5: field dependence (TB001X1 series, MvH, phase diagram) -------------
fig, axes = plt.subplots(2, 2, figsize=(13, 10))
fields = sorted(TB001X1_FIELD_FILES)
cmap = plt.get_cmap("viridis")
for i, Hn in enumerate(fields):
    c = cmap(i / max(1, len(fields) - 1))
    item = fisher_field.get((Hn, "cool"))
    if item is None:
        continue
    r, fr = item
    o = np.argsort(r["T"])
    m = r["T"][o] < 20
    axes[0, 0].plot(r["T"][o][m], r["chi"][o][m] / chi_at(r, 20, 0.5), color=c, lw=1.2, label=f"{Hn:g} T")
    mm = (fr[0] > 2.5) & (fr[0] < 18)
    axes[0, 1].plot(fr[0], fr[1] / np.nanmax(fr[1][mm]) + 0.0 * i, color=c, lw=1.2, label=f"{Hn:g} T")
axes[0, 1].plot(Thc, CThc, color=REF_GREY, lw=2, alpha=0.6, label=f"C/T 0 T (TB001X1 {TB001X1_MASS_MG:g} mg)")
for a, t, yl in [(axes[0, 0], "(a) TB001X1 chi(T)/chi(20 K), field-cooled", r"$\chi/\chi(20\,\mathrm{K})$"),
                 (axes[0, 1], "(b) Fisher d(chiT)/dT (each scaled to max) + C/T", "scaled to max = 1")]:
    a.set_xlim(2, 18)
    a.set_xlabel("Temperature (K)")
    a.set_ylabel(yl)
    a.set_title(t)
    a.legend(fontsize=7, ncol=2)
axes[0, 1].set_ylim(-0.4, 1.15)
ax = axes[1, 0]
ax.plot(up["B_T"], up["M_muB"], color="#257de0", lw=1.4, label=r"$M$ ($\mu_B$/Ru)")
ax.set_xlabel(r"$\mu_0H$ (T)")
ax.set_ylabel(r"$M$ ($\mu_B$/Ru)")
ax.set_title("(c) M(H) at 1.8 K, TB001X1 (Jun 2025), H||ab (sweep up); inset dM/dH")
ins = ax.inset_axes([0.55, 0.1, 0.42, 0.42])
ins.plot(Bg_d, dMdB, color=INK, lw=1)
for B0, _ in mvh_peaks:
    ins.axvline(B0, color="#ec4647", lw=0.8, ls="--")
    ax.axvline(B0, color="#ec4647", lw=0.8, ls="--")
    ax.text(B0, ax.get_ylim()[1] * 0.95, f" {B0:.2f} T", color="#ec4647", fontsize=8, va="top")
ins.axvline(mvh_onset, color="#f47230", lw=0.8, ls=":")
ax.axvline(mvh_onset, color="#f47230", lw=0.8, ls=":")
ax.text(mvh_onset, ax.get_ylim()[1] * 0.97, f"max curvature {mvh_onset:.2f} T ", color="#f47230", fontsize=8,
        va="top", ha="right")
ins.set_xlabel("T", fontsize=7)
ins.set_ylabel(r"dM/dH ($\mu_B$/Ru/T)", fontsize=7)
ins.tick_params(labelsize=7)
ins.grid(False)
ax = axes[1, 1]
if not tnh.empty:
    for br, mk in (("cool", "o"), ("warm", "s")):
        sub = tnh[tnh.branch == br]
        main = sub.loc[sub.groupby("field_T")["rel_prominence"].idxmax()] if not sub.empty else sub
        minor = sub.drop(main.index) if not sub.empty else sub
        minor = minor[minor["rel_prominence"] >= 0.1]
        ax.plot(main["T_peak_K"], main["field_T"], mk + "-", color="#257de0", mfc="#257de0" if br == "cool" else "white",
                label=f"TB001X1 main Fisher peak ({'FCC' if br == 'cool' else 'FCW'}), H orient. n.r.")
        ax.plot(minor["T_peak_K"], minor["field_T"], mk, color="#f47230", mfc="none", label=f"secondary peaks ({br})")
for B0, _ in mvh_peaks:
    ax.plot(1.8, B0, "D", color="#ec4647", ms=8, label="dM/dH peak, 1.8 K (TB001X1 Jun25, H||ab)")
ax.plot(1.8, mvh_onset, "D", color="#f47230", mfc="white", ms=8, label="M(H) max curvature, 1.8 K (TB001X1 Jun25, H||ab)")
for _, t in trans[trans["shown_in_map"]].iterrows():
    if t["sample"] == "TB001X1 Jun25 MPMS3" and t["kind"].startswith("magnetic"):
        ax.plot(t["T_K"], t["field_T"], "^", color="#6a4ce2", ms=9,
                mfc="#6a4ce2" if "C" in t["branch"] and "W" not in t["branch"] else "white",
                label="Fisher peak, TB001X1 Jun25 H||ab (0.01 & 7 T)")
hc_tr = [t for t in transitions if t["technique"].startswith("heat") and t["kind"] == "magnetic order"]
for t in hc_tr:
    ax.plot(t["T_K"], t["field_T"], "*", color="#008a17", ms=12, label="C/T peak (TB001X1 HC, 0 T)")
hh, ll = ax.get_legend_handles_labels()
uniq = dict(zip(ll, hh))
ax.legend(uniq.values(), uniq.keys(), fontsize=7)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel(r"$\mu_0H$ (T)")
ax.set_title("(d) H-T phase diagram from all probes")
ax.set_xlim(0, 16)
fig.tight_layout()
save(fig, "fig05_field_dependence_phase_diagram.png")

# ---- Fig 6: cross-technique overlay (normalised units) ------------------------
fig, axes = plt.subplots(1, 2, figsize=(14, 5.4))
ax = axes[0]
ax.fill_between(Thc, 0, CThc, color=REF_GREY, alpha=0.3, lw=0, label=f"C/T, TB001X1 {TB001X1_MASS_MG:g} mg, 0 T (HC)")
for k, lsk in [("TB001X1 Jan25 VSM", "-"), ("TB001X1 Nov26 MPMS3", "--"), ("TB002b 42.7mg", "-"),
               ("TB003X3 4.1mg", "-"), ("TB005-2X1 88.1mg", "-")]:
    col = BATCH_COLOURS[SAMPLE_BY_KEY[k]["batch"]]
    r = best_run(k, LF(k), lo=4.5, prefer=("cool",))
    fr = fisher_cache.get((k, r["file"], r["direction"])) if r else None
    if fr is None:
        continue
    mm = (fr[0] > 2.5) & (fr[0] < 22)
    ax.plot(fr[0], fr[1] / np.nanmax(fr[1][mm]), color=col, ls=lsk, lw=1.4, label=f"d(chiT)/dT {k}")
if not nqr.empty:
    ok = np.isfinite(nqr["inv_T1_per_s"])
    for sset, mk in (("Dec 2025", "o"), ("Nov 2025", "s")):
        q = nqr[ok & (nqr["set"] == sset)]
        ax.errorbar(q["T_K"], q["inv_T1_per_s"] / nqr.loc[ok, "inv_T1_per_s"].max(),
                    yerr=q["inv_T1_err"] / nqr.loc[ok, "inv_T1_per_s"].max(), fmt=mk, color=INK, ms=6, mfc="white",
                    capsize=2, label=f"35Cl NQR 1/T1 ({sset}; sample n.r.)")
ax.set_xlim(2, 28)
ax.set_ylim(-0.3, 1.15)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("each quantity scaled to its maximum")
ax.set_title("(a) All probes on one normalised axis")
ax.legend(fontsize=7)
for T0 in (7.0, 14.0):
    ax.axvline(T0, color=REF_GREY, lw=0.8, ls=":")
ax = axes[1]
if not nqr.empty:
    for sset, mk in (("Dec 2025", "o"), ("Nov 2025", "s")):
        q = nqr[nqr["set"] == sset]
        ax.errorbar(q["T_K"], q["inv_T1_per_s"], yerr=q["inv_T1_err"], fmt=mk, color="#257de0", mfc="white",
                    ms=7, capsize=2, label=f"1/T1 {sset}")
ax.set_xlabel("Temperature (K)")
ax.set_ylabel(r"$1/T_1$ (s$^{-1}$)")
ax.set_title("(b) 35Cl NQR spin-lattice relaxation (fit as in T1_plotting.ipynb)")
ax.axvline(7.0, color=REF_GREY, lw=0.8, ls=":")
ax.legend()
fig.tight_layout()
save(fig, "fig06_cross_technique_overlay.png")

# ---- Fig 7: rotator M(theta) --------------------------------------------------
rot_dir = os.path.join(DATA, "rotator", "TB001X1_MPMS3_Jun2025")
rot_files = sorted(glob.glob(os.path.join(rot_dir, "*14-06-25_ZFCW_*K.dat")))
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
rot_rows = []
rcm = plt.get_cmap("plasma")
rot_data = []
for f in rot_files:
    df, _ = load_magnetometry(f)
    if "angle" not in df or df.empty:
        continue
    Tset = df["T"].iloc[-60:].median()
    d = df[np.abs(df["T"] - Tset) < 0.5]
    if len(d) < 20:
        continue
    rot_data.append((Tset, d))
rot_data.sort(key=lambda x: x[0])
for i, (Tset, d) in enumerate(rot_data):
    c = rcm(i / max(1, len(rot_data) - 1) * 0.9)
    chi = d["M"].values / d["H"].values / nmol_61
    axes[0].plot(d["angle"], chi / np.mean(chi), ".", ms=3, color=c, label=f"{Tset:.1f} K")
    rot_rows.append(dict(T_K=Tset, chi_mean=np.mean(chi), anisotropy_pct=100 * np.ptp(
        pd.Series(chi).rolling(9, center=True, min_periods=3).median()) / np.mean(chi)))
rot = pd.DataFrame(rot_rows)
rot.to_csv(os.path.join(RES, "rotator_anisotropy.csv"), index=False)
axes[0].set_xlabel("Rotation angle (deg)")
axes[0].set_ylabel(r"$\chi(\theta)/\langle\chi\rangle$")
axes[0].set_title("(a) TB001X1 (Jun 2025) rotator, 0.1 T (14-06-25)")
axes[0].legend(fontsize=7)
if not rot.empty:
    axes[1].plot(rot["T_K"], rot["anisotropy_pct"], "o-", color="#257de0")
axes[1].set_xscale("log")
axes[1].set_xlabel("Temperature (K)")
axes[1].set_ylabel("peak-to-peak (smoothed) / mean (%)")
axes[1].set_title("(b) Angular anisotropy of chi vs T")
fig.tight_layout()
save(fig, "fig07_rotator_anisotropy.png")

# ---- Fig 8: transition map ----------------------------------------------------
fig, ax = plt.subplots(figsize=(15, 9))
tr = trans.copy()
tr["row"] = tr["sample"] + "  |  " + tr["technique"].str.replace("magnetometry ", "") + \
            np.where(tr["field_T"].astype(float) > 0.15, "  @" + tr["field_T"].astype(str) + " T", "")
tr = tr[(tr["kind"] != "field-induced") & tr["shown_in_map"]]
order = []
for s in SAMPLES:
    for rw in tr[tr["sample"] == s["key"]].sort_values("field_T")["row"]:
        if rw not in order:
            order.append(rw)
ypos = {rw: i for i, rw in enumerate(order)}
mk = {"magnetic order": "o", "magnetic order (field)": "o", "structural (candidate)": "s", "structural hysteresis": "D",
      "other high-T anomaly (check)": "X"}
for _, t in tr.iterrows():
    b = t["batch"]
    size = 40 + 160 * min(1.0, t["rel_strength"] if t["kind"].startswith("magnetic")
                          else (t["rel_strength"] / 0.05 if t["kind"] == "structural hysteresis" else t["rel_strength"] / 30))
    filled = t["branch"] in ("FCC",) or "cool" in str(t["branch"]) or t["technique"].startswith("heat")
    ax.scatter(t["T_K"], ypos[t["row"]], s=size, marker=mk[t["kind"]], color=BATCH_COLOURS[b],
               facecolors=BATCH_COLOURS[b] if filled else "white", edgecolors=BATCH_COLOURS[b], linewidths=1.5, zorder=3)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order, fontsize=7.5)
ax.invert_yaxis()
ax.set_xscale("log")
ax.set_xlim(2, 300)
ax.set_xlabel("Temperature (K)")
for x0, x1, lab in [(6.5, 7.5, "~7 K zigzag (ABC)"), (13.5, 14.5, "~14 K (stacking faults)"),
                    (150, 170, "~150-170 K structural")]:
    ax.axvspan(x0, x1, color=REF_GREY, alpha=0.15, lw=0)
    ax.text(np.sqrt(x0 * x1), -0.8, lab, ha="center", fontsize=8, color="#555555")
leg = [Line2D([], [], marker="o", ls="", color=INK, mfc=INK, label="magnetic: d(chiT)/dT or C/T peak (filled = cooling/HC)"),
       Line2D([], [], marker="o", ls="", color=INK, mfc="white", label="magnetic, warming sweep"),
       Line2D([], [], marker="s", ls="", color=INK, mfc=INK, label="structural candidate: d(1/chi)/dT or C anomaly"),
       Line2D([], [], marker="D", ls="", color=INK, mfc=INK, label="structural: cool/warm hysteresis closes"),
       Line2D([], [], marker="X", ls="", color=INK, mfc=INK, label="d(1/chi)/dT anomaly outside 115-175 K (check)")]
leg += [Line2D([], [], marker="o", ls="", color=c, label=b) for b, c in BATCH_COLOURS.items()]
ax.legend(handles=leg, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8, frameon=False)
ax.set_title("All detected transitions, all RuCl$_3$ samples and techniques\n(marker size = relative strength; "
             "shown if strong or seen in a second sweep - full list in results/all_transitions.csv)")
fig.tight_layout()
save(fig, "fig08_transition_map.png")

# ---- Fig 9: zoom 7-15 K, common field only --------------------------------------
# Only chi(T) at the common base field (0.1 T) is compared, so a shift between samples is not a field effect.
# Excluded: the TB001X1 Jun 2025 run (0.01 T), the field series (1-7 T) and the 7 T runs.
# The 0 T TB001X1 heat-capacity T_N is drawn as a vertical reference band.
Z_FIELD, Z_LO, Z_HI = 0.1, 7.0, 15.0
tz = trans[trans["kind"].str.startswith("magnetic") & trans["technique"].str.startswith("magnetometry")
           & np.isclose(trans["field_T"].astype(float), Z_FIELD) & trans["T_K"].between(Z_LO, Z_HI)].copy()
z_rows = []
for s_ in SAMPLES:
    rr = [r for r in runs if r["sample"] == s_["key"] and np.isclose(r["H_T"], Z_FIELD, atol=0.02)
          and not r["flag"] and not r["proto"].startswith("FC-init")]
    if rr:
        z_rows.append((s_["key"], s_["batch"], min(r["T"].min() for r in rr)))
Z_SPLIT = 8.0   # left panel 7-8 K (T_N, fine scale), right panel 8-15 K


def _lowest_tn(key):
    """Lowest T_N for a sample: lowest strong-or-confirmed peak in the T_N panel (any sweep)."""
    sub = tz[(tz["sample"] == key) & tz["shown_in_map"] & (tz["T_K"] < Z_SPLIT)]
    if not len(sub):
        return np.inf, None
    t = sub.loc[sub["T_K"].idxmin()]
    return t["T_K"], t


hc_tn = trans[trans["technique"].str.startswith("heat") & (trans["kind"] == "magnetic order")]["T_K"]

def zoom_transition_map(z_rows, scope, fname):
    """7-15 K two-panel transition map for the given rows (key, batch, T_min), ordered by lowest T_N."""
    z_rows = sorted(z_rows, key=lambda r: _lowest_tn(r[0])[0])
    H_in = max(0.6 * len(z_rows) + 1.9, 4.8)
    fig, (axL, axR) = plt.subplots(1, 2, sharey=True, figsize=(13.5, H_in),
                                   gridspec_kw=dict(width_ratios=[1.35, 1.0], wspace=0.04))
    for ax, (x0, x1) in ((axL, (Z_LO, Z_SPLIT)), (axR, (Z_SPLIT, Z_HI))):
        for i, (key, b_, tmin) in enumerate(z_rows):
            col = BATCH_COLOURS[b_]
            ax.axhline(i, color="#eeeeee", lw=0.6, zorder=0)
            sub = tz[(tz["sample"] == key) & tz["T_K"].between(x0 - 1e-9, x1)]
            for _, t in sub.iterrows():
                cool = "C" in t["branch"] and "W" not in t["branch"]
                ax.scatter(t["T_K"], i - 0.13 if cool else i + 0.13, s=30 + 170 * min(1.0, t["rel_strength"]),
                           marker="o", facecolors=col if cool else "white", edgecolors=col, linewidths=1.6,
                           alpha=1.0 if t["shown_in_map"] else 0.35, zorder=3, clip_on=False)
            if ax is axL:   # small value label next to the lowest T_N of this sample
                Tlow, tl = _lowest_tn(key)
                if tl is not None:
                    cool = "C" in tl["branch"] and "W" not in tl["branch"]
                    r_pt = np.sqrt(30 + 170 * min(1.0, tl["rel_strength"])) / 2
                    ax.annotate(f"{Tlow:.2f}", (Tlow, i - 0.13 if cool else i + 0.13), xytext=(r_pt + 3, 0),
                                textcoords="offset points", va="center", ha="left", fontsize=7, color=INK, zorder=4)
        if len(hc_tn):
            ax.axvspan(hc_tn.min() - 0.005, hc_tn.max() + 0.005, color=REF_GREY, alpha=0.35, lw=0, zorder=0)
        ax.set_xlim(x0, x1)
        ax.grid(axis="y", visible=False)
        ax.grid(axis="x", which="major", color="#e3e3e3", lw=0.6)
        ax.set_xlabel("Temperature (K)")
    axL.set_xticks(np.arange(Z_LO, Z_SPLIT - 0.1, 0.2))   # stop at 7.8: 8 is labelled on (b)
    axL.set_xticks(np.arange(Z_LO, Z_SPLIT + 0.001, 0.05), minor=True)
    axR.set_xticks(np.arange(Z_SPLIT, Z_HI + 0.001, 1.0))
    axR.set_xticks(np.arange(Z_SPLIT, Z_HI + 0.001, 0.25), minor=True)
    axL.spines["right"].set_linestyle((0, (3, 3)))
    axR.spines["left"].set_linestyle((0, (3, 3)))
    axR.tick_params(axis="y", left=False, right=False)
    axL.set_title(f"(a) $T_N$ region, {Z_LO:g}-{Z_SPLIT:g} K - rows ordered by lowest $T_N$ (labelled)", fontsize=10)
    axR.set_title(f"(b) {Z_SPLIT:g}-{Z_HI:g} K", fontsize=10)
    if not len(tz[tz["sample"].isin([k for k, _, _ in z_rows]) & (tz["T_K"] >= Z_SPLIT)]):
        axR.text(0.5, 0.5, f"no transition detected\n{Z_SPLIT:g}-{Z_HI:g} K in any sweep", transform=axR.transAxes,
                 ha="center", va="center", fontsize=9, color="#555555")
    # right-hand column: peaks seen in both sweeps or strong
    for i, (key, b_, tmin) in enumerate(z_rows):
        sub = tz[(tz["sample"] == key) & tz["shown_in_map"]]
        parts = []
        for name, is_cool in (("cool", True), ("warm", False)):
            bsub = sub[sub["branch"].apply(lambda x: ("C" in x and "W" not in x) == is_cool)]
            if len(bsub):
                parts.append(f"{name} " + ", ".join(f"{v:.2f}" for v in sorted(bsub["T_K"].round(2).unique())))
        txt = "   ".join(parts) if parts else f"no peak (data from {tmin:.1f} K)"
        axR.text(1.02, i, txt, transform=axR.get_yaxis_transform(), va="center", fontsize=8, color=INK)
    axR.text(1.02, -0.62, "peaks (K)", transform=axR.get_yaxis_transform(), fontsize=8, color="#555555", va="center")
    axL.set_yticks(range(len(z_rows)))
    axL.set_yticklabels([k for k, _, _ in z_rows], fontsize=8.5)
    axL.set_ylim(len(z_rows) - 0.5, -0.5)
    leg = [Line2D([], [], marker="o", ls="", color=INK, mfc=INK, label="cooling (FCC)"),
           Line2D([], [], marker="o", ls="", color=INK, mfc="white", label="warming (FCW / ZFCW)"),
           Line2D([], [], marker="o", ls="", color=INK, mfc="white", alpha=0.35, label="weak, not seen in a 2nd sweep"),
           Patch(color=REF_GREY, alpha=0.35, label=f"C/T peak, TB001X1 0 T ({hc_tn.min():.2f}-{hc_tn.max():.2f} K)")]
    leg += [Line2D([], [], marker="o", ls="", color=c, label=b_) for b_, c in BATCH_COLOURS.items()
            if any(bb == b_ for _, bb, _ in z_rows)]
    fig.legend(handles=leg, loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=4, fontsize=8, frameon=False)
    fig.suptitle(f"Magnetic transitions 7-15 K, {scope} at the same field ({Z_FIELD:g} T), "
                 "peaks of d($\\chi T$)/dT; marker size = relative strength", fontsize=10.5)
    fig.subplots_adjust(left=0.15, right=0.80, top=1 - 0.75 / H_in, bottom=1.25 / H_in)
    save(fig, fname)


zoom_transition_map(z_rows, "all comparable samples", "fig09_transition_map_zoom_7-15K_0p1T.png")
# Large crystals only (> 10 mg): less affected by background, centring and mass error
BIG_MG = 10.0
zoom_transition_map([r for r in z_rows if SAMPLE_BY_KEY[r[0]]["mass"] > BIG_MG],
                    f"crystals > {BIG_MG:g} mg only", "fig10_transition_map_zoom_7-15K_0p1T_over10mg.png")

# ---- Fig 11: TB005-2X1 structural transition (vs TB001X1, same MPMS3, same month) --------
def _sweeps(key):
    c = pick_runs(key, LF(key), Tmin_below=100, Tmax_above=240, directions=("cool",))
    w = pick_runs(key, LF(key), Tmin_below=100, Tmax_above=240, directions=("warm",))
    return (max(c, key=lambda r: len(r["T"])) if c else None, max(w, key=lambda r: len(r["T"])) if w else None)


S_MAIN, S_REF = "TB005-2X1 88.1mg", "TB001X1 Nov26 MPMS3"
fig, axes = plt.subplots(1, 3, figsize=(17, 5.2))
for key, col, lw, lab in ((S_REF, REF_GREY, 1.0, "TB001X1 (Nov 2026, MPMS3)"),
                          (S_MAIN, BATCH_COLOURS["TB005"], 1.8, "TB005-2X1")):
    rc, rw = _sweeps(key)
    for r, dname in ((rc, "cool"), (rw, "warm")):
        if r is None:
            continue
        o = np.argsort(r["T"])
        m = (r["T"][o] > 80) & (r["T"][o] < 230)
        axes[0].plot(r["T"][o][m], r["chi"][o][m] / chi_at(r, 220, 3), LS[dname], color=col, lw=lw,
                     label=f"{lab} {'cooling' if dname == 'cool' else 'warming'}")
        sa = structural_anomaly(r)
        if sa is not None:
            axes[2].plot(sa["Tg"], sa["res"], LS[dname], color=col, lw=lw)
            if key == S_MAIN:
                axes[2].annotate(f"{sa['T']:.1f} K ({dname})", (sa["T"], sa["res"][np.argmin(np.abs(sa["Tg"] - sa["T"]))]),
                                 xytext=(6, 4), textcoords="offset points", fontsize=8, color=INK)
    hy = fisher_cache.get((key, "hyst"))
    if hy is not None:
        axes[1].plot(hy["Tg"], 100 * hy["rel"], color=col, lw=lw, label=lab)
        if key == S_MAIN and np.isfinite(hy["T_close"]):
            axes[1].axvline(hy["T_close"], color=col, lw=0.8, ls=":")
            axes[1].annotate(f"loop closes {hy['T_close']:.1f} K\nmax {100 * abs(hy['amp']):.1f} % at {hy['T']:.0f} K",
                             (hy["T_close"], 100 * hy["amp"] * 0.6), xytext=(6, 0), textcoords="offset points",
                             fontsize=8, color=INK)
axes[0].set_ylabel(r"$\chi/\chi(220\,\mathrm{K})$")
axes[0].set_title("(a) chi(T), 0.1 T (solid cooling, dashed warming)")
axes[0].legend(fontsize=7.5)
axes[1].axhline(0, color=INK, lw=0.6)
axes[1].set_ylabel(r"$(\chi_{warm}-\chi_{cool})/\chi$ (%)")
axes[1].set_title("(b) Thermal hysteresis")
axes[1].legend(fontsize=7.5)
axes[2].axhspan(-5, 5, color=REF_GREY, alpha=0.15, lw=0)
axes[2].set_ylabel(r"$d(1/\chi)/dT$ minus quadratic bkg. (units of noise $\sigma$)")
axes[2].set_title("(c) Anomaly in d(1/chi)/dT (grey band = +-5 sigma)")
for a in axes:
    a.set_xlim(90, 230)
    a.set_xlabel("Temperature (K)")
    a.axvspan(150, 170, color=REF_GREY, alpha=0.10, lw=0)
fig.suptitle("TB005-2X1 (88.1 mg) structural transition, compared with TB001X1 measured on the same MPMS3 in the "
             "same month; shaded 150-170 K = literature stacking-transition range", y=1.01)
fig.tight_layout()
save(fig, "fig11_TB005-2X1_structural_transition.png")

# ===========================================================================
# Console summary
# ===========================================================================
pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 30)
pd.set_option("display.max_rows", 400)
print("\n=== Sample summary (chi at 300 K, Curie-Weiss %g-%g K) ===" % CW_RANGE)
cols = ["sample", "instrument", "mass_mg", "orientation", "chi_300K_emu_per_mol_Oe", "CW_theta", "CW_theta_err",
        "CW_mu_eff", "CW_chi0", "chi_2K_over_chi_20K"]
print(summary[[c for c in cols if c in summary]].round(5).to_string(index=False))

print("\n=== Low-T magnetic transitions, base field (rel_strength = peak prominence / curve range) ===")
mag = trans[trans["kind"].str.startswith("magnetic") & (trans["field_T"] <= 0.15)]
print(mag[["sample", "technique", "branch", "T_K", "rel_strength", "confidence", "confirmed_by_other_sweep"]]
      .to_string(index=False))

print("\n=== Structural-transition indicators ===")
st = trans[trans["kind"].str.startswith("structural") | trans["kind"].str.startswith("other")]
print(st[["sample", "technique", "quantity", "branch", "T_K", "rel_strength", "confidence", "note"]].to_string(index=False))

print("\n=== Field-induced (MvH 1.8 K, TB001X1 (Jun 2025), H||ab) ===")
for B0, prom in mvh_peaks:
    print(f"   dM/dH peak at {B0:.2f} T (rel. prominence {prom:.2f})")
print(f"   max curvature d2M/dH2 at {mvh_onset:.2f} T; dM/dH "
      + ("still rising at the 7 T sweep limit -> critical field >= 7 T" if mvh_rising_at_end else "peaks inside sweep"))
print(f"   M(7 T) = {up['M_muB'].max():.3f} mu_B/Ru")
print("\n=== 7 T chi(T) (TB001X1 Jun25, H||ab) Fisher peaks ===")
for t in transitions:
    if t["sample"] == "TB001X1 Jun25 MPMS3" and t["field_T"] > 1 and t["kind"].startswith("magnetic"):
        print(f"   {t['branch']}: {t['T_K']} K (rel {t['rel_strength']})")
print(f"\n=== TB001X1 (= TB001) single-crystal consistency (all runs at {TB001X1_MASS_MG} +- {TB001X1_MASS_ERR_MG} mg; "
      "ref = TB001X1 Nov 2026) ===")
print(tb001_mass[["sample", "protocol", "field_T", "header_mass_mg", "mass_used_mg", "ratio_spread_pct",
                  "mass_to_match_ref_mg", "verdict"]].to_string(index=False))
print("   recorded masses of TB001X1: 33 mg (PPMS-VSM Jan 2025 + HC header), 34.0 mg (MPMS3 Nov 2026), "
      "61.2 mg (MPMS3 Jun 2025 header, entry error)")
print(f"   all TB001X1 chi and C are normalised to {TB001X1_MASS_MG} +- {TB001X1_MASS_ERR_MG} mg "
      f"(+-{100 * TB001X1_MASS_ERR_MG / TB001X1_MASS_MG:.1f} % systematic on per-mol values)")
print("\n=== Runs flagged and excluded ===")
print(run_quality_table[run_quality_table.flag != "ok"].to_string(index=False))
print("\n=== TB001X1 T_N(H) (Fisher peaks) ===")
print(tnh.to_string(index=False))
print("\n=== NQR 1/T1 ===")
print(nqr[["file", "set", "T_K", "T1_ms", "inv_T1_per_s"]].round(3).to_string(index=False))
print(f"\nTables written to {RES}")
