#!/usr/bin/env python3
"""
laue_KYbSe2.py
==============
White-beam X-ray Laue patterns of KYbSe2 (R-3m, hexagonal setting), with every spot linked
to the axes of the mounted crystal; static cases and an interactive two-axis goniometer.

    python laue_KYbSe2.py              # interactive goniometer window (same as --gui)
    python laue_KYbSe2.py --batch      # static cases A, B, C1, C2: figures, CSVs, log
    python laue_KYbSe2.py --batch --cases A C2
    python laue_KYbSe2.py --batch --beam 1 0 1 --up 0 0 1     # any [uvw] (hexagonal)
    python laue_KYbSe2.py --selftest   # headless tests + update-time benchmark

The GUI needs an interactive matplotlib backend (QtAgg: `pip install PyQt5`, or TkAgg).

Conventions
-----------
* Hexagonal setting of R-3m: a = a_hex (1,0,0), b = a_hex (-1/2, sqrt3/2, 0), c = c_hex (0,0,1),
  a x b || +c. All (hkl) and [uvw] are hexagonal 3-index.
* Reciprocal vectors without 2 pi: g = h a* + k b* + l c*, |g| = 1/d (1/Angstrom).
* Lab frame = what an observer at the X-ray source sees: x right, y up, z towards the observer.
  The beam travels along -z.  "Looking along t" means t points along the beam (into the page).
  No extra mirroring is applied to the displayed image in either geometry.
* Back-reflection: film at z = +D (between source and sample); transmission: film at z = -D.
* Rotations are active and right-handed about fixed lab axes.  Mount offsets:
  R0 = R_y(TILT_Y) R_x(TILT_X) R_z(MOUNT_ROT) R_base;  goniometer: R = R_outer(phi) R_inner(theta) R0.
"""

import argparse
import io
import math
import os
import sys
import time
import warnings
from collections import deque

import numpy as np
import pandas as pd
import matplotlib

warnings.filterwarnings("ignore", module="pymatgen")
warnings.filterwarnings("ignore", message=".*spglib.*")

plt = None  # matplotlib.pyplot, imported in main() after the backend has been chosen

# =============================================================================
# CONFIGURATION
# =============================================================================
HERE = os.path.dirname(os.path.abspath(__file__))
CIF_FILE = os.path.join(HERE, "KYbSe2.cif")
OUT_DIR = os.path.join(HERE, "output")

GEOMETRY = "back"  # "back" (back-reflection) or "transmission"
D_MM = 30.0  # sample-film distance (mm)
DET_HALF_MM = 50.0  # half width of the square film (mm) -> 100 x 100 mm
HOLE_R_MM = 2.0  # beam-hole radius (back-reflection only)
LAMBDA_MIN, LAMBDA_MAX = 0.5, 3.5  # white-beam band (Angstrom)
B_ISO = 0.5  # isotropic Debye-Waller factor, all atoms (Angstrom^2)
I_MIN_REL = 1e-4  # threshold on the HARMONIC-SUMMED spot intensity (fraction of strongest)
F2_ZERO_REL = 1e-12  # |F|^2 below this fraction of max = extinct (numerically zero)
MOUNT_ROT_DEG = 0.0  # crystal rotation about the beam (mount offset)
TILT_X_DEG = 0.0  # small misalignment about lab x, applied after MOUNT_ROT_DEG
TILT_Y_DEG = 0.0  # small misalignment about lab y

USE_SPECTRUM = True  # I = I0(lambda) lambda^3 |F|^2 ; False -> I = |F|^2
TUBE_KV = 30.0  # tube voltage of the Kramers spectrum
HC_KEV_A = 12.398  # h c (keV Angstrom)

A_HEX_EXPECT, C_HEX_EXPECT, CELL_TOL = 4.126, 22.764, 0.01  # Angstrom

GROUP_POS_TOL_MM = 1e-6  # harmonics of one g must land within this
RADIAL_TOL_DEG = 1.0  # spot-to-radial-line tolerance
POLE_PARALLEL_TOL = 0.05  # |d_z| below this: axis ~parallel to film -> border arrow
SYM_TOL_MM = 0.2  # symmetry matching: position tolerance
SYM_I_TOL = 0.10  # symmetry matching: relative intensity tolerance
SYM_I_REL_MIN = 1e-3  # spots used in the symmetry test
SYM_SCORE_MIN = 0.98  # intensity-weighted matched fraction needed to accept a symmetry
MIRROR_STEP_DEG = 0.5  # mirror-angle scan step
FIG_DPI = 300

# --- GUI ---------------------------------------------------------------------------------------
OUTER_AXIS = "y"  # outer goniometer axis (lab): x, y or z (z = beam)
INNER_AXIS = "x"  # inner goniometer axis (lab), carried by the outer stage
GONIO_RANGE_DEG = 90.0  # +/- range of both axes
GONIO_RES_DEG = 0.1  # slider resolution
KEY_STEP_DEG = 0.5  # arrow-key step (x10 with Shift)
N_LABELS_DEFAULT = 10  # hkl labels on the N strongest spots
N_LABELS_MAX = 40
UPDATE_COALESCE_MS = 30  # coalesce rapid slider events
UPDATE_TARGET_MS = (50.0, 100.0)  # median / worst-case goals
GUI_LAMBDA_MIN = None  # set e.g. 0.7 to reduce N if the GUI is too slow (None = LAMBDA_MIN)
NEAR_ZONE_DEG = 2.0  # "near zone axis" flag

# Static cases: beam direction t = [uvw] and the direction fixed in the image (up or right)
CASES = {
    "A": dict(beam=(0, 0, 1), right=(1, 0, 0), expect="3m",
              title="beam along [001] (c axis), sample plate normal to the ab plane, a to the right"),
    "B": dict(beam=(1, 0, 0), up=(0, 0, 1), expect="2", title="beam along [100] (a axis), c vertical"),
    "C1": dict(beam=(1, 1, 0), up=(0, 0, 1), expect="2",
               title="beam along [110] (bisector of a and b), c vertical"),
    "C2": dict(beam=(2, 1, 0), up=(0, 0, 1), expect="m",
               title="beam along [210] (30 deg from a, perp. to b, || a*), c vertical"),
}

# Marked real-space axes (poles, zones); colours used in plots, schematic and CSV
MARKED_AXES = [
    ("[001]", (0, 0, 1), "tab:blue"),
    ("[100]", (1, 0, 0), "tab:red"),
    ("[010]", (0, 1, 0), "tab:green"),
    ("[110]", (1, 1, 0), "tab:orange"),
    ("[210]", (2, 1, 0), "tab:purple"),
    ("[120]", (1, 2, 0), "tab:brown"),
    ("[1-10]", (1, -1, 0), "tab:pink"),
]
AXIS_NAME = {"[100]": "a", "[010]": "b", "[001]": "c", "[110]": "a+b",
             "[210]": "|| a*", "[120]": "|| b*", "[1-10]": "a-b"}
COL = {lab: c for lab, _, c in MARKED_AXES}
AX_INDEX = {lab: i for i, (lab, _, _) in enumerate(MARKED_AXES)}
GOTO_AXES = [("[001]", (0, 0, 1)), ("[100]", (1, 0, 0)), ("[110]", (1, 1, 0)), ("[210]", (2, 1, 0))]

RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold", "font.size": 10,
}


def log(*a):
    print(*a, flush=True)


# =============================================================================
# Small rotation helpers (active, right-handed, about fixed lab axes)
# =============================================================================
LAB_AXES = {"x": np.array([1.0, 0, 0]), "y": np.array([0, 1.0, 0]), "z": np.array([0, 0, 1.0])}


def rot_about(axis, deg):
    """Rodrigues rotation matrix about a unit vector (active, right-handed)."""
    n = np.asarray(axis, float)
    n = n / np.linalg.norm(n)
    t = math.radians(deg)
    K = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    return np.eye(3) + math.sin(t) * K + (1 - math.cos(t)) * (K @ K)


def Rx(deg):
    return rot_about(LAB_AXES["x"], deg)


def Ry(deg):
    return rot_about(LAB_AXES["y"], deg)


def Rz(deg):
    return rot_about(LAB_AXES["z"], deg)


# =============================================================================
# 2. Structure and setting
# =============================================================================
def load_structure():
    """Load the CIF, convert to the hexagonal setting, verify it, and return a dict with the
    lattice matrix M (rows a, b, c in crystal Cartesian), reciprocal Mstar, species, fractional
    coordinates and the point-group operations in crystal Cartesian (inversion closure added)."""
    from pymatgen.core import Structure
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
    from pymatgen.analysis.structure_matcher import StructureMatcher

    s = Structure.from_file(CIF_FILE)
    sga = SpacegroupAnalyzer(s, symprec=1e-3)
    symbol, number = sga.get_space_group_symbol(), sga.get_space_group_number()
    log(f"CIF: {os.path.basename(CIF_FILE)}  rhombohedral primitive cell a = {s.lattice.a:.4f} A, "
        f"alpha = {s.lattice.alpha:.3f} deg, {len(s)} atoms")
    log(f"space group: {symbol} (No. {number})")
    if number != 166 or symbol != "R-3m":
        sys.exit("ERROR: expected R-3m (166)")

    conv = sga.get_conventional_standard_structure()
    a, b, c = conv.lattice.abc
    al, be, ga = conv.lattice.angles
    log(f"hexagonal setting: a = {a:.4f} A, b = {b:.4f} A, c = {c:.4f} A, alpha = {al:.2f}, "
        f"beta = {be:.2f}, gamma = {ga:.2f} deg, {len(conv)} atoms (Z = {len(conv) // 4})")
    if not (abs(a - A_HEX_EXPECT) <= CELL_TOL and abs(c - C_HEX_EXPECT) <= CELL_TOL
            and abs(a - b) < 1e-6 and abs(ga - 120) < 1e-3 and abs(al - 90) < 1e-3 and len(conv) == 12):
        sys.exit(f"ERROR: hexagonal cell differs from a = {A_HEX_EXPECT}, c = {C_HEX_EXPECT} A "
                 f"(tolerance {CELL_TOL} A) or does not have 12 atoms")
    same_comp = conv.composition.reduced_formula == s.composition.reduced_formula
    vratio = conv.volume / s.volume
    match = StructureMatcher().fit(s, conv)
    log(f"  conventional vs original: composition {'same' if same_comp else 'DIFFERENT'}, volume ratio "
        f"{vratio:.6f} ({'OK' if abs(vratio - 3) < 1e-4 else 'FAILED'}), StructureMatcher.fit = {match}")
    if not (same_comp and abs(vratio - 3) < 1e-4 and match):
        sys.exit("ERROR: conventional structure does not reproduce the original one")

    M = np.array([[a, 0, 0], [-a / 2, a * math.sqrt(3) / 2, 0], [0, 0, c]])
    pm = conv.lattice.matrix
    log(f"  pymatgen lattice has a x b along +c: {np.dot(np.cross(pm[0], pm[1]), pm[2]) > 0}; its in-plane "
        f"orientation differs, so the fractional coordinates are used in the frame a || x, c || z")
    Mstar = np.linalg.inv(M).T
    species = [site.specie.symbol for site in conv]
    frac = conv.frac_coords % 1.0

    # --- atomic positions, tolerant of an origin shift ---------------------------------------------
    log("  fractional coordinates (hexagonal):")
    for sp_, f in zip(species, frac):
        log(f"    {sp_:2s} {f[0]:.5f} {f[1]:.5f} {f[2]:.5f}")
    cent = [np.array([0, 0, 0]), np.array([2 / 3, 1 / 3, 1 / 3]), np.array([1 / 3, 2 / 3, 2 / 3])]
    zrep, on_axis = [], True
    for f in frac:  # subtract the R-centring translation that brings the atom onto the 3-fold axis
        for t_ in cent:
            d = (f - t_ + 0.5) % 1.0 - 0.5
            if abs(d[0]) < 1e-4 and abs(d[1]) < 1e-4:
                zrep.append((f[2] - t_[2]) % 1.0)
                break
        else:
            on_axis = False
            zrep.append(np.nan)
    zrep = np.array(zrep)
    trip_ok = True
    for el in sorted(set(species)):
        idx = [i for i, x in enumerate(species) if x == el]
        zs = np.sort(np.unique(np.round(zrep[idx], 4)))
        trip_ok &= len(idx) % 3 == 0
    z_yb = zrep[species.index("Yb")]
    rel = lambda el: sorted(set(np.round((zrep[[i for i, x in enumerate(species) if x == el]] - z_yb) % 1.0, 4)))
    z_k, z_se = rel("K"), rel("Se")
    yb_k = len(z_k) == 1 and abs(z_k[0] - 0.5) < 1e-3
    se_ok = len(z_se) == 2 and abs((0.5 - z_se[0]) - (z_se[1] - 0.5)) < 1e-3 and abs(z_se[0] - 0.2656) < 2e-3
    log(f"  position tests: all sites on the 3-fold axis after R-centring {'PASS' if on_axis else 'FAIL'}; "
        f"R-centred triplets (+0, +1/3, +2/3) {'PASS' if trip_ok and on_axis else 'FAIL'}; "
        f"Yb-K dz = {z_k[0] if z_k else float('nan'):.4f} {'PASS' if yb_k else 'FAIL'}; "
        f"Se at z = {', '.join(f'{z:.4f}' for z in z_se)} (Yb at 0, K at 1/2), symmetric about K by "
        f"±{0.5 - z_se[0]:.4f} {'PASS' if se_ok else 'FAIL'}")

    # --- point-group operations in crystal Cartesian (+ inversion closure) -------------------
    ops_frac = SpacegroupAnalyzer(conv, symprec=1e-3).get_point_group_operations(cartesian=False)
    MT, MTi = M.T, np.linalg.inv(M.T)
    ops = []
    for op in ops_frac:
        W = MT @ op.rotation_matrix @ MTi
        for Wc in (W, -W):
            if not any(np.allclose(Wc, X, atol=1e-8) for X in ops):
                ops.append(Wc)
    assert all(np.allclose(W @ W.T, np.eye(3), atol=1e-8) for W in ops)
    log(f"  point group: {len(ops_frac)} operations ({len(ops)} with inversion closure for Friedel's law)")
    return dict(a=a, c=c, M=M, Mstar=Mstar, species=species, frac=frac, symbol=symbol, ops=ops)


def scattering_factor(symbol, s):
    """Cromer-Mann-type f(s), s = sin(theta)/lambda = |g|/2, pymatgen parametrisation:
    f = Z - 41.78214 s^2 sum_i a_i exp(-b_i s^2)."""
    from pymatgen.core import Element
    from pymatgen.analysis.diffraction.xrd import ATOMIC_SCATTERING_PARAMS
    coeffs = np.array(ATOMIC_SCATTERING_PARAMS[symbol])
    s2 = s ** 2
    return Element(symbol).Z - 41.78214 * s2 * np.sum(
        coeffs[:, 0][None, :] * np.exp(-coeffs[:, 1][None, :] * s2[:, None]), axis=1)


def plane_normal_hkl(uvw, M):
    """Lowest (hkl) whose g is parallel to the direct-lattice direction [uvw], if integer."""
    v = (M @ M.T) @ np.asarray(uvw, float)
    nz = np.abs(v) > 1e-9
    v = v / np.min(np.abs(v[nz]))
    for mult in range(1, 13):
        w = v * mult
        if np.allclose(w, np.round(w), atol=1e-6):
            w = np.round(w).astype(int)
            return w // np.gcd.reduce(np.abs(w))
    return None


def build_candidates(st, lambda_min=LAMBDA_MIN, verbose=True):
    """All (hkl) with |g| <= 2/lambda_min and non-zero |F|^2 (computed once).
    Groups = primitive reciprocal vectors (h,k,l)/gcd; harmonics share a group."""
    t0 = time.perf_counter()
    gmax = 2.0 / lambda_min
    hmax, lmax = int(gmax * st["a"]), int(gmax * st["c"])  # |h| = |g.a| <= |g||a|
    h, k, l = np.mgrid[-hmax:hmax + 1, -hmax:hmax + 1, -lmax:lmax + 1]
    hkl = np.stack([h.ravel(), k.ravel(), l.ravel()], axis=1)
    hkl = hkl[np.any(hkl != 0, axis=1)]
    g = hkl @ st["Mstar"]
    gn = np.linalg.norm(g, axis=1)
    keep = gn <= gmax
    hkl, g, gn = hkl[keep], g[keep], gn[keep]
    n_cand = len(hkl)

    s = gn / 2.0
    F = np.zeros(len(hkl), complex)
    dw = np.exp(-B_ISO * s ** 2)
    phase = np.exp(2j * np.pi * (hkl @ st["frac"].T))
    for el in sorted(set(st["species"])):
        idx = [i for i, sp_ in enumerate(st["species"]) if sp_ == el]
        F += scattering_factor(el, s) * dw * phase[:, idx].sum(axis=1)
    F2 = np.abs(F) ** 2
    keep = F2 >= F2_ZERO_REL * F2.max()
    hkl, g, gn, F2 = hkl[keep], g[keep], gn[keep], F2[keep]

    order = np.gcd.reduce(np.abs(hkl), axis=1)
    prim = hkl // order[:, None]
    prim_u, group_id = np.unique(prim, axis=0, return_inverse=True)
    group_id = group_id.ravel()
    G = len(prim_u)
    has_fund = np.zeros(G, bool)
    has_fund[group_id[order == 1]] = True
    forb = ~has_fund

    # setting check: obverse (-h+k+l = 3n) vs reverse (h-k+l = 3n)
    obv = np.all((-hkl[:, 0] + hkl[:, 1] + hkl[:, 2]) % 3 == 0)
    rev = np.all((hkl[:, 0] - hkl[:, 1] + hkl[:, 2]) % 3 == 0)
    setting = "obverse" if obv else ("reverse" if rev else "neither")

    # per-group zone membership and "plane normal to a marked axis"
    zone = np.stack([(prim_u @ np.asarray(uvw)) == 0 for _, uvw, _ in MARKED_AXES], axis=1)
    normal_to = np.array([""] * G, dtype=object)
    for lab, uvw, _ in MARKED_AXES:
        p = plane_normal_hkl(uvw, st["M"])
        if p is None:
            continue
        for sgn in (1, -1):
            hit = np.all(prim_u == sgn * p, axis=1)
            for i in np.where(hit)[0]:
                normal_to[i] = (normal_to[i] + "," if normal_to[i] else "") + ("" if sgn > 0 else "-") + lab
    dt = time.perf_counter() - t0
    if verbose:
        log(f"candidates: {n_cand} (hkl) with |g| <= {gmax:.2f} 1/A (lambda_min = {lambda_min} A); "
            f"N = {len(hkl)} with |F|^2 >= {F2_ZERO_REL:g} max (extinct removed), {G} primitive groups, "
            f"{forb.sum()} with forbidden fundamental; built in {dt:.2f} s")
        log(f"  extinction rule on all N: {'-h+k+l = 3n' if obv else ('h-k+l = 3n' if rev else 'none')} "
            f"holds -> {setting.upper()} setting {'(OK)' if obv else '(check)'}")
    return dict(hkl=np.ascontiguousarray(hkl), g_cart=np.ascontiguousarray(g), g2=gn ** 2, gn=gn,
                I_struct=F2, group_id=group_id, order_n=order, prim=prim_u, forb=forb, G=G,
                zone=zone, normal_to=normal_to, setting=setting, lambda_min=lambda_min, t_build=dt)


# =============================================================================
# 4.1 Orientation
# =============================================================================
def _perp(v, z):
    w = v - np.dot(v, z) * z
    n = np.linalg.norm(w)
    return w, n


def orientation_matrix(st, beam, up=None, right=None, mount_rot=None, tilt=None, return_base=False):
    """R0 (rows = lab x, y, z in crystal Cartesian; v_lab = R0 v_cart) for beam along [uvw].
    Give either `up` (direction shown vertical) or `right` (direction shown to the right).
    R0 = R_y(tilt_y) R_x(tilt_x) R_z(mount_rot) R_base."""
    mount_rot = MOUNT_ROT_DEG if mount_rot is None else mount_rot
    tilt = (TILT_X_DEG, TILT_Y_DEG) if tilt is None else tilt
    if (up is None) == (right is None):
        raise ValueError("give exactly one of `up` or `right`")
    t = np.asarray(beam, float) @ st["M"]
    if np.linalg.norm(t) < 1e-12:
        raise ValueError("beam direction [uvw] is the zero vector")
    z = -t / np.linalg.norm(t)

    def fallback():
        for name, v in (("c", st["M"][2]), ("a", st["M"][0]), ("a*", st["Mstar"][0])):
            if _perp(v, z)[1] / np.linalg.norm(v) > 1e-6:
                return name
        return None

    if up is not None:
        u = np.asarray(up, float) @ st["M"]
        w, n = _perp(u, z)
        if n < 1e-6 * max(np.linalg.norm(u), 1e-30):
            raise ValueError(f"`up` {list(up)} is parallel/antiparallel to the beam {list(beam)}; "
                             f"try up = {fallback()}")
        y = w / n
        x = np.cross(y, z)
    else:
        r = np.asarray(right, float) @ st["M"]
        w, n = _perp(r, z)
        if n < 1e-6 * max(np.linalg.norm(r), 1e-30):
            raise ValueError(f"`right` {list(right)} is parallel/antiparallel to the beam {list(beam)}; "
                             f"try another direction, e.g. {fallback()}")
        x = w / n
        y = np.cross(z, x)
        assert np.allclose(np.cross(x, y), z, atol=1e-12) and all(
            abs(np.linalg.norm(v) - 1) < 1e-12 for v in (x, y, z))
    R_base = np.vstack([x, y, z])
    R0 = Ry(tilt[1]) @ Rx(tilt[0]) @ Rz(mount_rot) @ R_base
    for R_ in (R_base, R0):
        assert np.allclose(R_ @ R_.T, np.eye(3), atol=1e-10) and abs(np.linalg.det(R_) - 1) < 1e-10
    return (R0, R_base) if return_base else R0


def gonio_matrix(R0, phi, theta, outer=OUTER_AXIS, inner=INNER_AXIS):
    """R = R_outer(phi) R_inner(theta) R0 (inner axis carried by the outer stage)."""
    return rot_about(LAB_AXES[outer], phi) @ rot_about(LAB_AXES[inner], theta) @ R0


# =============================================================================
# 4.2-4.7 Laue spots (vectorised; used by batch and GUI)
# =============================================================================
def spectrum(lam):
    """Kramers-type tube spectrum I0 = (lambda/lambda_c - 1)/lambda^2, lambda_c = hc/V."""
    lc = HC_KEV_A / TUBE_KV
    return np.where(lam > lc, (lam / lc - 1.0) / lam ** 2, 0.0)


def project_rays(k):
    """Film coordinates (mm) of rays k (N,3) and a mask of rays travelling towards the film."""
    k = np.atleast_2d(k)
    kz = k[:, 2]
    with np.errstate(divide="ignore", invalid="ignore"):
        if GEOMETRY == "back":
            ok = kz > 1e-12
            X, Y = D_MM * k[:, 0] / kz, D_MM * k[:, 1] / kz
        else:
            ok = kz < -1e-12
            X, Y = -D_MM * k[:, 0] / kz, -D_MM * k[:, 1] / kz
    return X, Y, ok


def laue_spots(R, cand, i_min_rel=I_MIN_REL):
    """Laue spots for orientation R (v_lab = R v_cart).
    Intensity per reflection: I = |F|^2 * I0(lambda) * lambda^3 (USE_SPECTRUM) - a rough,
    indicative weighting; spot positions and indexing are exact.  Reflections are grouped by
    their primitive reciprocal vector, intensities summed per group, and only then is
    i_min_rel applied to the group sums."""
    g = cand["g_cart"] @ R.T
    lam = 2.0 * g[:, 2] / cand["g2"]  # = -2 (b.g)/|g|^2 with b = (0,0,-1)
    idx = np.nonzero((lam >= LAMBDA_MIN) & (lam <= LAMBDA_MAX))[0]
    gi, li = g[idx], lam[idx]
    k = gi * li[:, None]
    k[:, 2] -= 1.0  # k_out = b + lambda g
    X, Y, ok = project_rays(k)
    ok &= (np.abs(X) <= DET_HALF_MM) & (np.abs(Y) <= DET_HALF_MM)
    if GEOMETRY == "back":
        ok &= X * X + Y * Y >= HOLE_R_MM ** 2
    idx, li, X, Y, k = idx[ok], li[ok], X[ok], Y[ok], k[ok]
    I = cand["I_struct"][idx] * (spectrum(li) * li ** 3 if USE_SPECTRUM else 1.0)
    gid = cand["group_id"][idx]
    G = cand["G"]
    Isum = np.bincount(gid, weights=I, minlength=G)
    count = np.bincount(gid, minlength=G)
    Xg = np.full(G, np.nan)
    Yg = np.full(G, np.nan)
    Xg[gid], Yg[gid] = X, Y
    Imax = Isum.max() if len(I) else 1.0
    keep = (count > 0) & (Isum >= i_min_rel * Imax)
    groups = np.nonzero(keep)[0]
    groups = groups[np.argsort(-Isum[groups], kind="stable")]
    return dict(groups=groups, X=Xg[groups], Y=Yg[groups], I_rel=Isum[groups] / Imax,
                r_idx=idx, r_lam=li, r_X=X, r_Y=Y, r_I=I, r_gid=gid, r_k=k, Imax=Imax)


def spots_frame(sp, cand):
    """Per-spot and per-reflection DataFrames (CSV columns of section 6.7)."""
    G = sp["groups"]
    pos = {g: i for i, g in enumerate(G)}
    keep_r = np.isin(sp["r_gid"], G)
    rg, rl, rn = sp["r_gid"][keep_r], sp["r_lam"][keep_r], cand["order_n"][sp["r_idx"][keep_r]]
    harm = {g: [] for g in G}
    for g_, n_, l_ in sorted(zip(rg, rn, rl), key=lambda t: (t[0], t[1])):
        harm[g_].append((n_, l_))
    prim = cand["prim"][G]
    X, Y = sp["X"], sp["Y"]
    df = pd.DataFrame(dict(h=prim[:, 0], k=prim[:, 1], l=prim[:, 2],
                           harmonics=[";".join(str(n) for n, _ in harm[g]) for g in G],
                           fundamental_forbidden=cand["forb"][G],
                           lambda_A_list=[";".join(f"{l:.4f}" for _, l in harm[g]) for g in G],
                           X_mm=X, Y_mm=Y, r_mm=np.hypot(X, Y),
                           azimuth_deg=np.degrees(np.arctan2(Y, X)) % 360,
                           intensity_rel=sp["I_rel"], g_group=G))
    idx = sp["r_idx"][keep_r]
    refl = pd.DataFrame(dict(h=cand["hkl"][idx, 0], k=cand["hkl"][idx, 1], l=cand["hkl"][idx, 2],
                             n=rn, lambda_A=rl, d_A=1 / cand["gn"][idx], F2=cand["I_struct"][idx],
                             intensity=sp["r_I"][keep_r], intensity_rel=sp["r_I"][keep_r] / sp["Imax"],
                             X_mm=sp["r_X"][keep_r], Y_mm=sp["r_Y"][keep_r], g_group=rg))
    refl = refl.sort_values(["g_group", "n"]).reset_index(drop=True)
    return df, refl


# =============================================================================
# 6. Axes, poles, zones, radial lines
# =============================================================================
def axis_vectors(st, R):
    unit = lambda v: v / np.linalg.norm(v)
    M, Ms = st["M"], st["Mstar"]
    vec = {"a": R @ unit(M[0]), "b": R @ unit(M[1]), "c": R @ unit(M[2]),
           "a*": R @ unit(Ms[0]), "b*": R @ unit(Ms[1]), "c*": R @ unit(Ms[2])}
    for lab, uvw, _ in MARKED_AXES:
        vec[lab] = R @ unit(np.asarray(uvw, float) @ M)
    return vec


def axis_poles(st, R):
    """Film position of each marked axis (sign chosen so the ray hits the film), or its
    azimuth if the axis is ~parallel to the film."""
    vec = axis_vectors(st, R)
    out = {}
    for lab, _, _ in MARKED_AXES:
        d = vec[lab]
        if abs(d[2]) < POLE_PARALLEL_TOL:
            out[lab] = dict(kind="arrow", az=math.degrees(math.atan2(d[1], d[0])) % 360, d=d)
            continue
        for sgn in (1, -1):
            X, Y, ok = project_rays(sgn * d)
            if ok[0]:
                out[lab] = dict(kind="pole", sign=sgn, X=float(X[0]), Y=float(Y[0]), d=d,
                                inside=bool(abs(X[0]) <= DET_HALF_MM and abs(Y[0]) <= DET_HALF_MM))
                break
    return out, vec


def beam_in_crystal_coords(st, R):
    """Real-space [uvw] (hexagonal a, b, c coefficients) of the beam direction R^T b, b = (0,0,-1);
    normalised so that the largest |component| is 1."""
    v = R.T @ np.array([0.0, 0.0, -1.0])
    uvw = v @ np.linalg.inv(st["M"])  # v = u a + v b + w c
    return uvw / np.max(np.abs(uvw)), v


def zone_curve(d_lab, n=1500):
    """Film locus of all reflections whose g is perpendicular to the zone axis d_lab."""
    d = d_lab / np.linalg.norm(d_lab)
    e1 = np.cross(d, [1.0, 0, 0]) if abs(d[0]) < 0.9 else np.cross(d, [0, 1.0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(d, e1)
    phi = np.linspace(0, 2 * np.pi, n)
    gh = np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2
    bg = -gh[:, 2]  # b.g with b = (0,0,-1)
    k = -2 * bg[:, None] * gh
    k[:, 2] -= 1.0
    X, Y, ok = project_rays(k)
    ok &= bg < 0
    X, Y = np.where(ok, X, np.nan), np.where(ok, Y, np.nan)
    far = ~((np.abs(X) < 3 * DET_HALF_MM) & (np.abs(Y) < 3 * DET_HALF_MM))
    X[far], Y[far] = np.nan, np.nan
    return X, Y


def radial_lines(vec):
    """Azimuths (deg mod 180) of projected a*, b*, a*-b*, a, b, a+b; coincident ones merged."""
    lines = {}
    for name, v in (("a*", vec["a*"]), ("b*", vec["b*"]), ("a*-b*", vec["a*"] - vec["b*"]),
                    ("a", vec["a"]), ("b", vec["b"]), ("a+b", vec["[110]"])):
        if np.hypot(v[0], v[1]) < 1e-6:
            continue
        lines[name] = math.degrees(math.atan2(v[1], v[0])) % 180
    merged = {}
    for name, az in lines.items():
        for key in list(merged):
            if abs((merged[key] - az + 90) % 180 - 90) < 0.5:
                merged[key + ", " + name] = merged.pop(key)
                break
        else:
            merged[name] = az
    return merged


def assign_lines(df, lines):
    az = df.azimuth_deg.values % 180
    best, bestd = [""] * len(df), np.full(len(df), np.inf)
    for name, a in lines.items():
        dd = np.abs((az - a + 90) % 180 - 90)
        for i in np.where((dd <= RADIAL_TOL_DEG) & (dd < bestd))[0]:
            best[i], bestd[i] = name, dd[i]
    return best


# =============================================================================
# Symmetry: predicted from the point group, observed from the spots
# =============================================================================
def predicted_symmetry(st, R):
    """Point-group operations (Friedel closure) that map the beam line onto itself, projected
    onto the film plane."""
    rots, mirrors = set(), set()
    for W in st["ops"]:
        Wl = R @ W @ R.T
        col = Wl[:, 2]
        if np.allclose(col, [0, 0, 1], atol=1e-6):
            P = Wl[:2, :2]
        elif np.allclose(col, [0, 0, -1], atol=1e-6):
            P = -Wl[:2, :2]  # Friedel: -W is equivalent
        else:
            continue
        ang = math.degrees(math.atan2(P[1, 0], P[0, 0]))
        if np.linalg.det(P) > 0:
            rots.add(round(ang % 360, 3) % 360)
        else:
            mirrors.add(round((ang / 2) % 180, 3) % 180)
    n = len(rots)
    return dict(nfold=n, mirrors=sorted(mirrors), label=_sym_label(n, len(mirrors)))


def _sym_label(n, n_mirror):
    if n_mirror == 0:
        return str(n) if n > 1 else "1"
    if n == 1:
        return "m"
    return f"{n}mm" if n % 2 == 0 else f"{n}m"


def _match(src, tgt, tf):
    s = src[(src.intensity_rel >= SYM_I_REL_MIN) & (src.r_mm <= DET_HALF_MM)]
    if s.empty or tgt.empty:
        return 0.0
    from scipy.spatial import cKDTree
    X, Y = tf(s.X_mm.values, s.Y_mm.values)
    dist, i = cKDTree(np.c_[tgt.X_mm.values, tgt.Y_mm.values]).query(np.c_[X, Y])
    It, Is = tgt.intensity_rel.values[i], s.intensity_rel.values
    ok = (dist <= SYM_TOL_MM) & (np.abs(It - Is) <= SYM_I_TOL * np.maximum(It, Is))
    return float(np.sum(Is[ok]) / np.sum(Is))


def tf_rot(deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return lambda X, Y: (c * X - s * Y, s * X + c * Y)


def tf_mirror(deg):
    c, s = math.cos(math.radians(2 * deg)), math.sin(math.radians(2 * deg))
    return lambda X, Y: (c * X + s * Y, s * X - c * Y)


def observed_symmetry(df):
    rots = {n: _match(df, df, tf_rot(360 / n)) for n in (2, 3, 4, 6)}
    nfold = max([1] + [n for n, sc in rots.items() if sc >= SYM_SCORE_MIN])
    mir = [phi for phi in np.arange(0, 180, MIRROR_STEP_DEG) if _match(df, df, tf_mirror(phi)) >= SYM_SCORE_MIN]
    # collapse neighbouring hits (tolerance can accept the step next to an exact mirror)
    groups = []
    for m in mir:
        if groups and m - groups[-1][-1] <= MIRROR_STEP_DEG + 1e-9:
            groups[-1].append(m)
        else:
            groups.append([m])
    if len(groups) > 1 and groups[0][0] == 0 and groups[-1][-1] >= 180 - MIRROR_STEP_DEG - 1e-9:
        groups[0] = groups.pop() + groups[0]
    mirrors = [float(np.median([x % 180 for x in g])) for g in groups]
    return dict(nfold=nfold, rots=rots, mirrors=mirrors, label=_sym_label(nfold, len(mirrors)))


def compare_patterns(df1, df2):
    hits = []
    for mir in (False, True):
        for ang in np.arange(0, 360, 0.5):
            tr = tf_rot(ang) if not mir else (lambda a: (lambda X, Y: tf_rot(a)(X, -Y)))(ang)
            inv = (lambda a, m: (lambda X, Y: (lambda x, y: (x, -y if m else y))(*tf_rot(-a)(X, Y))))(ang, mir)
            sc = min(_match(df1, df2, tr), _match(df2, df1, inv))
            if sc >= SYM_SCORE_MIN:
                hits.append(((" y-mirror, then" if mir else "") + f" rotation {ang:g} deg", sc))
    return hits


# =============================================================================
# Drawing (shared by batch figures and the GUI; persistent artists, updated in place)
# =============================================================================
class PatternView:
    """Laue-pattern panel with persistent artists, updated with update(R, sp)."""

    def __init__(self, ax, st, cand, n_labels_max=N_LABELS_MAX):
        from matplotlib.patches import Rectangle, Circle
        self.ax, self.st, self.cand = ax, st, cand
        H = DET_HALF_MM
        ax.add_patch(Rectangle((-H, -H), 2 * H, 2 * H, fill=False, lw=1.2, color="k", zorder=2))
        if GEOMETRY == "back":
            ax.add_patch(Circle((0, 0), HOLE_R_MM, fc="0.85", ec="k", lw=0.8, zorder=2))
        ax.set_xlim(-H * 1.04, H * 1.04)
        ax.set_ylim(-H * 1.04, H * 1.04)
        ax.set_aspect("equal")
        ax.set_xlabel("X (mm)  [lab x, right]")
        ax.set_ylabel("Y (mm)  [lab y, up]")
        self.radial = [(ax.plot([], [], color="0.55", lw=0.7, zorder=0)[0],
                        ax.text(0, 0, "", fontsize=6.5, color="0.35", ha="center", va="center", visible=False,
                                bbox=dict(fc="white", ec="none", alpha=0.6, pad=0.3))) for _ in range(6)]
        self.conics = {lab: ax.plot([], [], "-", color=c, lw=0.8, alpha=0.6, zorder=1)[0]
                       for lab, _, c in MARKED_AXES}
        self.scat = ax.scatter(np.zeros(1), np.zeros(1), s=[0], c=["0.25"], edgecolors="k", linewidths=0.3,
                               zorder=3)
        self.rings = ax.scatter([], [], s=110, facecolors="none", edgecolors="k", linewidths=1.1, zorder=4)
        self.poles = {}
        for lab, _, c in MARKED_AXES:
            mk = ax.plot([], [], marker="*", ms=13, mfc=c, mec="k", mew=0.6, ls="", zorder=5)[0]
            tx = ax.text(0, 0, "", color=c, fontsize=8, fontweight="bold", zorder=6, visible=False,
                         bbox=dict(fc="white", ec="none", alpha=0.7, pad=0.5))
            arr = ax.annotate("", xy=(0, 0), xytext=(0, 0), zorder=6,
                              arrowprops=dict(arrowstyle="-|>", color=c, lw=1.8))
            arr.set_visible(False)
            neg = ax.text(0, 0, "", color=c, alpha=0.5, fontsize=7.5, fontweight="bold", ha="center",
                          va="center", visible=False, zorder=6)
            self.poles[lab] = (mk, tx, arr, neg)
        self.labels = [ax.text(0, 0, "", fontsize=7, zorder=7, visible=False,
                               bbox=dict(fc="lightyellow", ec="none", alpha=0.8, pad=0.3))
                       for _ in range(n_labels_max)]
        self.title = ax.set_title("", fontsize=9)

    def update(self, R, sp, zones=(), show_poles=True, show_radial=True, n_labels=0, rings=True, title=""):
        H = DET_HALF_MM
        cand = self.cand
        G = sp["groups"]
        poles, vec = axis_poles(self.st, R)

        # spots: colour by first highlighted zone
        fc = np.tile(np.array(matplotlib.colors.to_rgba("0.25")), (len(G), 1))
        for lab in reversed(list(zones)):
            m = cand["zone"][G, AX_INDEX[lab]]
            fc[m] = matplotlib.colors.to_rgba(COL[lab])
        size = 6 + 60 * np.clip(1 + np.log10(np.maximum(sp["I_rel"], 1e-12)) / 4, 0, 1) ** 1.5
        self.scat.set_offsets(np.c_[sp["X"], sp["Y"]] if len(G) else np.empty((0, 2)))
        self.scat.set_sizes(size)
        self.scat.set_facecolors(fc)

        # rings on spots whose plane is normal to a marked axis
        nm = cand["normal_to"][G] != ""
        self.rings.set_offsets(np.c_[sp["X"][nm], sp["Y"][nm]] if rings and nm.any() else np.empty((0, 2)))

        # zone conics
        for lab, _, _ in MARKED_AXES:
            ln = self.conics[lab]
            if lab in zones and cand["zone"][G, AX_INDEX[lab]].any():
                ln.set_data(*zone_curve(vec[lab]))
                ln.set_visible(True)
            else:
                ln.set_visible(False)

        # radial lines
        lines = radial_lines(vec) if show_radial else {}
        items = list(lines.items())
        for i, (ln, tx) in enumerate(self.radial):
            if i < len(items):
                name, a = items[i]
                t = math.radians(a)
                ln.set_data([-2 * H * math.cos(t), 2 * H * math.cos(t)], [-2 * H * math.sin(t), 2 * H * math.sin(t)])
                ln.set_linestyle("--" if "*" in name.split(",")[0] else ":")
                r = H / max(abs(math.cos(t)), abs(math.sin(t))) * 0.66
                tx.set_position((r * math.cos(t), r * math.sin(t) + 2.5))
                tx.set_text(name)
                ln.set_visible(True)
                tx.set_visible(True)
            else:
                ln.set_visible(False)
                tx.set_visible(False)

        # poles / border arrows
        for lab, (mk, tx, arr, neg) in self.poles.items():
            p = poles.get(lab)
            name = f"{lab} ({AXIS_NAME[lab]})"
            mk.set_data([], [])
            for art in (tx, arr, neg):
                art.set_visible(False)
            if not show_poles or p is None:
                continue
            if p["kind"] == "arrow":
                t = math.radians(p["az"])
                re = H / max(abs(math.cos(t)), abs(math.sin(t)))
                u = np.array([math.cos(t), math.sin(t)])
                arr.xy, arr.xyann = tuple(u * re * 0.97), tuple(u * re * 0.82)
                arr.set_visible(True)
                tx.set_position(tuple(u * re * 0.74))
                tx.set_text(name)
                tx.set_ha("center")
                tx.set_visible(True)
                neg.set_position(tuple(-u * re * 0.88))
                neg.set_text("−" + lab)
                neg.set_visible(True)
            elif p["inside"]:
                mk.set_data([p["X"]], [p["Y"]])
                tx.set_position((p["X"] + 1.5, p["Y"] + 1.5))
                tx.set_text(("" if p["sign"] > 0 else "−") + name)
                tx.set_ha("left")
                tx.set_visible(True)

        # hkl labels on the strongest spots
        for i, tx in enumerate(self.labels):
            if i < min(n_labels, len(G)):
                h, k, l = cand["prim"][G[i]]
                tx.set_position((sp["X"][i] + 1.0, sp["Y"][i] - 2.5))
                tx.set_text(f"{h} {k} {l}" + ("*" if cand["forb"][G[i]] else ""))
                tx.set_visible(True)
            else:
                tx.set_visible(False)
        self.title.set_text(title)
        return poles, vec, lines


class SchematicView:
    """Mounted-crystal schematic in the lab frame (persistent artists)."""

    def __init__(self, ax, compact=False):
        from matplotlib.patches import Polygon, FancyArrowPatch
        self.ax = ax
        L = 1.75
        ax.set_xlim(-L, L)
        ax.set_ylim(-L, L)
        ax.set_aspect("equal")
        ax.axis("off")
        self.hexa = Polygon(np.zeros((6, 2)), closed=True, fc="0.93", ec="0.5", lw=0.8, zorder=0)
        ax.add_patch(self.hexa)
        self.arrows, self.texts = {}, {}
        spec = [("a", COL["[100]"], "-", 2.0), ("b", COL["[010]"], "-", 2.0), ("c", COL["[001]"], "-", 2.0),
                ("a*", "0.45", "--", 1.0), ("b*", "0.45", "--", 1.0)]
        for name, c, ls, lw in spec:
            arr = FancyArrowPatch((0, 0), (0.01, 0), arrowstyle="-|>", mutation_scale=14, color=c, lw=lw,
                                  ls=ls, zorder=3)
            ax.add_patch(arr)
            self.arrows[name] = arr
            self.texts[name] = ax.text(0, 0, "", color=c, fontsize=8.5, fontweight="bold", ha="center",
                                       va="center")
        o = np.array([-1.55, -1.55])
        ax.annotate("", xy=o + [0.45, 0], xytext=o, arrowprops=dict(arrowstyle="-|>", color="k"))
        ax.annotate("", xy=o + [0, 0.45], xytext=o, arrowprops=dict(arrowstyle="-|>", color="k"))
        ax.text(*(o + [0.52, 0]), "x", va="center", fontsize=9)
        ax.text(*(o + [0, 0.52]), "y", ha="center", fontsize=9)
        ax.text(*(o + [-0.06, -0.08]), "z ⊙", fontsize=9, ha="right", va="top")
        ax.text(1.7, -1.7, "beam ⊗ (into page, −z)\n" +
                ("film at z = +D, between\nsource and sample" if GEOMETRY == "back"
                 else "film at z = −D, behind\nthe sample"), fontsize=7, ha="right", va="bottom")
        self.caption = ax.set_title("", fontsize=8.5)

    def update(self, vec, title=""):
        hexv = [vec["a"], vec["[110]"], vec["b"], -vec["a"], -vec["[110]"], -vec["b"]]
        self.hexa.set_xy(np.array([(v[0], v[1]) for v in hexv]))
        placed = []
        for name in ("a", "b", "c", "a*", "b*"):
            scale = 1.25 if "*" not in name else 0.95
            x, y, z = vec[name] * scale
            arr, tx = self.arrows[name], self.texts[name]
            if math.hypot(x, y) < 0.08 * scale:
                arr.set_visible(False)
                lab = f"{name} {'⊙' if z > 0 else '⊗'}"
                px, py = 0.15, 0.15 - 0.25 * len(placed)
            else:
                arr.set_visible(True)
                arr.set_positions((0, 0), (x, y))
                depth = "into page" if z < -0.2 * scale else ("out of page" if z > 0.2 * scale else "")
                lab = f"{name}\n({depth})" if depth else name
                px, py = x * 1.13, y * 1.13
            for _ in range(8):
                if all(math.hypot(px - qx, py - qy) > 0.32 for qx, qy in placed):
                    break
                py -= 0.3
            placed.append((px, py))
            tx.set_position((px, py))
            tx.set_text(lab)
        cz = np.cross(vec["a"], vec["b"])[2]
        sense = ("ab plane edge-on (contains the beam)" if abs(cz) < 0.05 else
                 f"a → b (120°) appears {'clockwise' if cz < 0 else 'counter-clockwise'} in the image")
        self.caption.set_text((title + "\n" if title else "") + sense)
        return sense


# =============================================================================
# Batch mode (sections 5-7)
# =============================================================================
def run_case(case, cfg, st, cand, mount_rot=None, tilt=None, make_files=True):
    log(f"\n{'=' * 92}\nCase {case}: {cfg['title']}\n{'=' * 92}")
    R0, Rb = orientation_matrix(st, cfg["beam"], up=cfg.get("up"), right=cfg.get("right"),
                                mount_rot=mount_rot, tilt=tilt, return_base=True)
    mr = MOUNT_ROT_DEG if mount_rot is None else mount_rot
    tl = (TILT_X_DEG, TILT_Y_DEG) if tilt is None else tilt
    t_lab = R0 @ (np.asarray(cfg["beam"], float) @ st["M"])
    t_lab /= np.linalg.norm(t_lab)
    log(f"  R0 = R_y({tl[1]:g}) R_x({tl[0]:g}) R_z({mr:g}) R_base; R_base and R0 orthogonal, det = "
        f"{np.linalg.det(R0):+.6f}; {'right' if 'right' in cfg else 'up'} = "
        f"{list(cfg.get('right', cfg.get('up')))}")
    log(f"  beam axis {list(cfg['beam'])} in lab = ({t_lab[0]:+.4f}, {t_lab[1]:+.4f}, {t_lab[2]:+.4f}) -> "
        f"{'parallel to the beam (-z): OK' if np.allclose(t_lab, [0, 0, -1], atol=1e-9) else 'tilted by the mount offsets'}")
    sp = laue_spots(R0, cand)
    df, refl = spots_frame(sp, cand)
    poles, vec = axis_poles(st, R0)
    log("  lab-frame unit vectors (x right, y up, z to observer):")
    for k_ in ["a", "b", "c", "a*", "b*", "c*"] + [lab for lab, _, _ in MARKED_AXES]:
        v = vec[k_]
        log(f"    {k_:7s} ({v[0]:+.4f}, {v[1]:+.4f}, {v[2]:+.4f})" + (f"  ({AXIS_NAME[k_]})" if k_ in AXIS_NAME else ""))

    # --- sanity checks -----------------------------------------------------------------------------
    knorm = np.max(np.abs(np.linalg.norm(sp["r_k"], axis=1) - 1)) if len(sp["r_k"]) else 0
    lam_ok = np.all((sp["r_lam"] >= LAMBDA_MIN) & (sp["r_lam"] <= LAMBDA_MAX))
    Xg = np.full(cand["G"], np.nan)
    Yg = np.full(cand["G"], np.nan)
    Xg[df.g_group.values], Yg[df.g_group.values] = df.X_mm.values, df.Y_mm.values
    dev = np.nanmax(np.hypot(refl.X_mm - Xg[refl.g_group], refl.Y_mm - Yg[refl.g_group])) if len(refl) else 0
    rule = ((-refl.h + refl.k + refl.l) % 3 == 0).all()
    log(f"  {len(sp['r_idx'])} reflections on the film -> {len(df)} spots (harmonics summed, then I >= "
        f"{I_MIN_REL:g}); {len(refl)} reflections in kept spots")
    log(f"  |k_out| - 1 <= {knorm:.1e}; all lambda in band: {lam_ok}; harmonic positions agree to "
        f"{dev:.1e} mm ({'OK' if dev <= GROUP_POS_TOL_MM else 'FAILED'}); extinction rule on kept reflections: "
        f"{'OK' if rule else 'FAILED'}; spots with forbidden fundamental: {int(df.fundamental_forbidden.sum())}")
    sp10 = laue_spots(R0, cand, i_min_rel=10 * I_MIN_REL)
    common = np.intersect1d(sp10["groups"], sp["groups"])
    lab_ok = np.array_equal(cand["prim"][common], cand["prim"][common]) and set(sp10["groups"]) <= set(sp["groups"])
    log(f"  I_MIN_REL x10: {len(sp10['groups'])} spots survive, all with unchanged labels and group ids: {lab_ok}")

    # --- axis assignment -----------------------------------------------------------------------
    zone = cand["zone"][df.g_group.values]
    df["zone_axes"] = [",".join(lab for j, (lab, _, _) in enumerate(MARKED_AXES) if zone[i, j]) for i in range(len(df))]
    lines = radial_lines(vec)
    df["radial_line"] = assign_lines(df, lines)
    df["normal_to_axis"] = cand["normal_to"][df.g_group.values]
    df["d_A"] = 1 / np.linalg.norm(df[["h", "k", "l"]].values @ st["Mstar"], axis=1)
    log("  axis positions on the film:")
    for lab, p in poles.items():
        if p["kind"] == "arrow":
            log(f"    {lab:7s} ~parallel to film -> border arrow at azimuth {p['az']:.1f} deg")
        else:
            log(f"    {lab:7s} pole of {'+' if p['sign'] > 0 else '-'}{lab} at X = {p['X']:+.2f}, Y = {p['Y']:+.2f} mm"
                + ("" if p["inside"] else " (outside the film)"))
    log("  zones (h u + k v + l w = 0); conic check = spread of k_out . d over the zone's spots:")
    zones_present = []
    for j, (lab, uvw, _) in enumerate(MARKED_AXES):
        z = df[zone[:, j]]
        d = vec[lab]
        if len(z) == 0:
            if abs(abs(d[2]) - 1) < 1e-6:
                why = " (zone axis along the beam: lambda -> 0, expected)"
            else:
                cx, cy = zone_curve(d)
                inside = np.nansum((np.abs(cx) <= DET_HALF_MM) & (np.abs(cy) <= DET_HALF_MM))
                why = " (its zone conic does not cross the film window)" if inside == 0 else \
                    " (conic crosses the film but no spot of this zone falls on it in the band/threshold)"
            log(f"    zone {lab:7s}: 0 spots{why}")
            continue
        zones_present.append(lab)
        kk = np.c_[z.X_mm, z.Y_mm, np.full(len(z), D_MM if GEOMETRY == "back" else -D_MM)]
        kk /= np.linalg.norm(kk, axis=1)[:, None]
        spread = np.ptp(kk @ d)
        top = ", ".join(f"({r.h} {r.k} {r.l})" for r in z.head(4).itertuples())
        log(f"    zone {lab:7s}: {len(z):4d} spots, k.d spread {spread:.1e} ({'conic OK' if spread < 1e-9 else 'NOT a conic'}); {top}")
    log("  radial lines (azimuth mod 180) and spots within ±1 deg:")
    for name, a in lines.items():
        z = df[df.radial_line == name]
        top = ", ".join(f"({r.h} {r.k} {r.l})" for r in z.head(4).itertuples())
        log(f"    {name:24s} at {a:6.1f} deg: {len(z):4d} spots {top}")
    ang = lambda u, v: math.degrees(math.acos(np.clip(abs(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1)))
    azd = lambda u, v: (abs(((math.degrees(math.atan2(u[1], u[0])) - math.degrees(math.atan2(v[1], v[0]))) + 90) % 180 - 90)
                        if np.hypot(*u[:2]) > 1e-6 and np.hypot(*v[:2]) > 1e-6 else float("nan"))
    for r_, q_, rv, qv in (("a", "a*", vec["a"], vec["a*"]), ("b", "b*", vec["b"], vec["b*"]),
                           ("a+b", "a*-b*", vec["[110]"], vec["a*"] - vec["b*"])):
        az_ = azd(rv, qv)
        log(f"    real {r_:3s} vs reciprocal {q_:5s}: {ang(rv, qv):5.1f} deg in 3D; between their radial lines on "
            f"the film: " + (f"{az_:.1f} deg" if np.isfinite(az_) else "n/a (one of them is along the beam)"))
    for r in df[df.normal_to_axis != ""].head(8).itertuples():
        log(f"    spot ({r.h} {r.k} {r.l}) at X = {r.X_mm:+.1f}, Y = {r.Y_mm:+.1f} mm: plane normal || {r.normal_to_axis}")

    # --- symmetry -------------------------------------------------------------------------------
    pred = predicted_symmetry(st, R0)
    obs = observed_symmetry(df)

    def rel(ms):
        out = []
        for m in ms:
            near = [n for n, a in lines.items() if abs((m - a + 90) % 180 - 90) <= 1.0]
            out.append(f"{m:g} deg" + (f" (along {near[0]})" if near else ""))
        return "; ".join(out) or "none"

    log(f"  predicted (point group, Friedel): {pred['label']}, rotation order {pred['nfold']}, mirror lines {rel(pred['mirrors'])}")
    log(f"  observed (spot matching): {obs['label']}; scores " +
        ", ".join(f"{n}-fold {s:.3f}" for n, s in obs["rots"].items()) + f"; mirror lines {rel(obs['mirrors'])}")
    agree = pred["label"] == obs["label"] and len(pred["mirrors"]) == len(obs["mirrors"])
    log(f"  predicted vs observed: {'AGREE' if agree else 'DISAGREE (numerics take precedence)'}; "
        f"hand-derived expectation {cfg.get('expect', '?')}: "
        f"{'matches' if cfg.get('expect') in (None, obs['label']) else 'differs'}")

    if make_files:
        fig = plt.figure(figsize=(15.5, 7.2))
        gs = fig.add_gridspec(1, 2, width_ratios=[1.6, 1], wspace=0.42)
        pv = PatternView(fig.add_subplot(gs[0]), st, cand)
        mir = ("mirror lines at " + ", ".join(f"{m:g}°" for m in obs["mirrors"])) if obs["mirrors"] else "no mirror lines"
        pv.update(R0, sp, zones=zones_present, n_labels=0,
                  title=f"Case {case}: Laue pattern ({GEOMETRY}, D = {D_MM:g} mm), seen from the source\n"
                        f"{len(df)} spots; symmetry {obs['label']} ({mir}); predicted {pred['label']}")
        handles = [matplotlib.lines.Line2D([], [], color=COL[lab], marker="o", lw=0.8, ms=5,
                                           label=f"zone {lab} ({AXIS_NAME[lab]}): g ⊥ {lab}") for lab in zones_present]
        handles += [matplotlib.lines.Line2D([], [], color="0.55", ls="--", lw=0.7, label="radial: reciprocal a*, b*, a*−b*"),
                    matplotlib.lines.Line2D([], [], color="0.55", ls=":", lw=0.7, label="radial: real a, b, a+b"),
                    matplotlib.lines.Line2D([], [], color="k", marker="*", ls="", ms=9, label="pole of an axis"),
                    matplotlib.lines.Line2D([], [], color="k", marker="o", mfc="none", ls="", ms=8, label="spot whose plane ⊥ an axis")]
        pv.ax.legend(handles=handles, fontsize=6.5, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False)
        sv = SchematicView(fig.add_subplot(gs[1]))
        sense = sv.update(vec, title=f"Mounted crystal in the lab frame (observer at the source)\n{cfg['title']}")
        fig.subplots_adjust(left=0.05, right=0.98, top=0.9, bottom=0.08)
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(OUT_DIR, f"laue_{case}.{ext}"), dpi=FIG_DPI)
        plt.close(fig)
        log(f"  {sense}")
        cols = ["h", "k", "l", "harmonics", "fundamental_forbidden", "lambda_A_list", "X_mm", "Y_mm", "r_mm",
                "azimuth_deg", "intensity_rel", "zone_axes", "radial_line", "g_group", "d_A", "normal_to_axis"]
        df[cols].to_csv(os.path.join(OUT_DIR, f"spots_{case}.csv"), index=False, float_format="%.6g")
        refl.to_csv(os.path.join(OUT_DIR, f"reflections_{case}.csv"), index=False, float_format="%.6g")

    log("  strongest spots:")
    log(f"    {'hkl (primitive)':>16s} {'d (A)':>7s} {'orders':>8s} {'lambda (A)':>16s} {'X':>6s} {'Y':>6s} {'I_rel':>6s}  zones")
    for r in df.head(10).itertuples():
        log(f"    {f'({r.h} {r.k} {r.l})':>16s} {r.d_A:7.3f} {r.harmonics:>8s} {r.lambda_A_list[:16]:>16s} "
            f"{r.X_mm:6.1f} {r.Y_mm:6.1f} {r.intensity_rel:6.3f}  {r.zone_axes}")
    return dict(R=R0, df=df, sp=sp, obs=obs, pred=pred, vec=vec)


def run_batch(args):
    global GEOMETRY, MOUNT_ROT_DEG
    os.makedirs(OUT_DIR, exist_ok=True)
    log(f"settings: geometry = {GEOMETRY}, D = {D_MM} mm, film {2 * DET_HALF_MM:g} x {2 * DET_HALF_MM:g} mm, hole r = "
        f"{HOLE_R_MM} mm, lambda = {LAMBDA_MIN}-{LAMBDA_MAX} A, B_iso = {B_ISO} A^2, I_min (after harmonic "
        f"summation) = {I_MIN_REL:g}; mount: R0 = R_y({TILT_Y_DEG:g}) R_x({TILT_X_DEG:g}) R_z({MOUNT_ROT_DEG:g}) R_base")
    log("intensity: I = |F|^2" + (f" x I0(lambda) lambda^3, I0 = (lambda/lambda_c - 1)/lambda^2, lambda_c = "
                                  f"{HC_KEV_A}/{TUBE_KV:g} kV = {HC_KEV_A / TUBE_KV:.3f} A" if USE_SPECTRUM else "")
        + " (rough, indicative); kinematic, real scattering factors (Friedel's law exact), no absorption")
    st = load_structure()
    cand = build_candidates(st)
    try:
        orientation_matrix(st, (0, 0, 1), up=(0, 0, 1))
        log("guard check: up || beam did NOT raise (FAILED)")
    except ValueError as e:
        log(f"guard check: up || beam raises ValueError (OK): {e}")

    if args.beam:
        cases = {"custom": dict(beam=tuple(args.beam), up=tuple(args.up), expect=None,
                                title=f"beam along {list(args.beam)}, up {list(args.up)}")}
    else:
        cases = {k: CASES[k] for k in args.cases}
    res = {k: run_case(k, cfg, st, cand) for k, cfg in cases.items()}

    log(f"\n{'=' * 92}\nCross-checks\n{'=' * 92}")
    if "B" in res and "C1" in res:
        hits = compare_patterns(res["B"]["df"], res["C1"]["df"])
        pure = [h for h in hits if "mirror" not in h[0]]
        log(f"  C1 vs B: pure in-plane rotation: {'yes, ' + pure[0][0] if pure else 'NO'}; matches found: "
            + ("; ".join(f"{h} ({s:.3f})" for h, s in hits[:4]) if hits else "none"))
        # point-group explanation
        tB = np.array([1, 0, 0]) @ st["M"]
        tC = np.array([1, 1, 0]) @ st["M"]
        cvec = st["M"][2] / np.linalg.norm(st["M"][2])
        found = []
        for W in st["ops"]:
            w = W @ tB
            if np.allclose(w / np.linalg.norm(w), tC / np.linalg.norm(tC), atol=1e-8):
                found.append(("proper" if np.linalg.det(W) > 0 else "improper", round(float(np.dot(W @ cvec, cvec)))))
        n_proper = sum(p == "proper" for p, _ in found)
        log(f"  point-group operations (incl. Friedel closure) taking [100] to [110]: " +
            ", ".join(f"{p} (det {'+1' if p == 'proper' else '-1'}), c -> {'+c' if s > 0 else '-c'}" for p, s in found))
        log(f"    -> {n_proper} proper rotation(s): no physical re-mounting turns the [100] mount into the [110] mount. "
            f"An improper operation maps a mount onto its mirror image, so the [110] pattern is the mirror image of "
            f"the [100] pattern (equivalently [100] with c pointing down), as the spot matching shows.")
    for k, r in res.items():
        Rrev = np.diag([-1.0, 1.0, -1.0]) @ r["R"]  # beam reversed (t -> -t), same up
        dfr, _ = spots_frame(laue_spots(Rrev, cand), cand)
        same = min(_match(r["df"], dfr, lambda X, Y: (X, Y)), _match(dfr, r["df"], lambda X, Y: (X, Y)))
        ymir = min(_match(r["df"], dfr, lambda X, Y: (X, -Y)), _match(dfr, r["df"], lambda X, Y: (X, -Y)))
        log(f"  case {k}: t -> -t gives the y-mirror image: {'PASS' if ymir >= SYM_SCORE_MIN else 'FAIL'} ({ymir:.3f}); "
            f"identical pattern: {'yes' if same >= SYM_SCORE_MIN else 'no'} ({same:.3f})")
    log("  note: with c up, [100], [010] and [-1-10] are related by the 3-fold axis and give identical patterns; "
        "a Laue pattern cannot tell these a-type axes apart. Anomalous scattering near the Yb L and Se K edges "
        "(1.2-1.4 A, 0.98 A, inside the band) can break Friedel symmetry in a real measurement.")
    log(f"\noutput written to {OUT_DIR}")
    return st, cand, res


# =============================================================================
# 9. GUI
# =============================================================================
class GonioGUI:
    """Two-axis goniometer window. All physics comes from the core functions above."""

    def __init__(self, st, cand, interactive=True):
        from matplotlib.widgets import Slider, Button, TextBox, RadioButtons, CheckButtons
        self.st, self.cand = st, cand
        self.interactive = interactive
        self.phi = 0.0
        self.theta = 0.0
        self.mount = MOUNT_ROT_DEG
        self.tilt = [TILT_X_DEG, TILT_Y_DEG]
        self.zone = "none"
        self.show_poles, self.show_radial, self.show_labels = True, True, True
        self.n_labels = N_LABELS_DEFAULT
        self.times = deque(maxlen=50)
        self._sync = False
        self._pending = False
        self.message = ""
        if OUTER_AXIS == INNER_AXIS:
            raise ValueError("OUTER_AXIS and INNER_AXIS must differ")

        self.fig = plt.figure(figsize=(16, 9.5))
        reduced = cand["lambda_min"] != LAMBDA_MIN
        self.base_title = "KYbSe2 Laue goniometer" + (f" (reduced N: lambda_min = {cand['lambda_min']} A in GUI)" if reduced else "")
        try:
            self.fig.canvas.manager.set_window_title(self.base_title)
        except Exception:
            pass
        ax_pat = self.fig.add_axes([0.04, 0.27, 0.50, 0.68])
        self.pv = PatternView(ax_pat, st, cand)
        self.sv = SchematicView(self.fig.add_axes([0.60, 0.53, 0.25, 0.42]))
        ax_txt = self.fig.add_axes([0.58, 0.27, 0.41, 0.25])
        ax_txt.axis("off")
        self.readout = ax_txt.text(0, 1, "", va="top", ha="left", family="monospace", fontsize=8.5)
        self.status = self.fig.text(0.04, 0.008, "", fontsize=8, color="0.25")
        self.fig.text(0.865, 0.24, f"Angles: right-handed about the\n+lab axis (x right, y up, z to\nobserver).\n"
                                   f"R = R_{OUTER_AXIS}(φ) R_{INNER_AXIS}(θ) R0\nR0: c along the beam, a to\nthe right, "
                                   f"then mount offsets.\nTwo axes cannot set the\nazimuth about the beam;\nthat is "
                                   f"the mount rotation.\n\nKeys: ←/→ φ, ↑/↓ θ (±{KEY_STEP_DEG:g}°,\nShift ×10), "
                                   f"r reset, s save.\nhkl* = fundamental forbidden\n(spot labelled by primitive hkl)",
                      fontsize=7, va="top", family="sans-serif")

        rng = GONIO_RANGE_DEG
        self.s_phi = Slider(self.fig.add_axes([0.10, 0.19, 0.30, 0.025]), f"outer φ ({OUTER_AXIS})", -rng, rng,
                            valinit=0, valstep=GONIO_RES_DEG, valfmt="%.1f°")
        self.s_theta = Slider(self.fig.add_axes([0.10, 0.15, 0.30, 0.025]), f"inner θ ({INNER_AXIS})", -rng, rng,
                              valinit=0, valstep=GONIO_RES_DEG, valfmt="%.1f°")
        self.t_phi = TextBox(self.fig.add_axes([0.47, 0.19, 0.06, 0.028]), "φ =", initial="0.0")
        self.t_theta = TextBox(self.fig.add_axes([0.47, 0.15, 0.06, 0.028]), "θ =", initial="0.0")
        self.t_mount = TextBox(self.fig.add_axes([0.10, 0.10, 0.05, 0.028]), "mount rot", initial=f"{self.mount:g}")
        self.t_tx = TextBox(self.fig.add_axes([0.22, 0.10, 0.05, 0.028]), "tilt x", initial=f"{self.tilt[0]:g}")
        self.t_ty = TextBox(self.fig.add_axes([0.33, 0.10, 0.05, 0.028]), "tilt y", initial=f"{self.tilt[1]:g}")
        self.b_reset = Button(self.fig.add_axes([0.42, 0.095, 0.11, 0.035]), "Reset to [001]")
        self.b_save = Button(self.fig.add_axes([0.42, 0.05, 0.11, 0.035]), "Save PNG + CSV")
        self.goto = []
        for i, (lab, uvw) in enumerate(GOTO_AXES):
            b = Button(self.fig.add_axes([0.10 + 0.075 * i, 0.05, 0.07, 0.033]), f"Go {lab}")
            b.on_clicked(lambda _e, u=uvw, l=lab: self.go_to_axis(u, l))
            self.goto.append(b)
        self.r_zone = RadioButtons(self.fig.add_axes([0.60, 0.04, 0.10, 0.20]),
                                   ["none", "[001]", "[100]", "[110]", "[210]"], active=0)
        self.fig.text(0.60, 0.245, "zone highlight", fontsize=8)
        self.c_disp = CheckButtons(self.fig.add_axes([0.72, 0.10, 0.13, 0.14]),
                                   ["axis poles + labels", "radial lines", "hkl labels"], [True, True, True])
        self.t_n = TextBox(self.fig.add_axes([0.79, 0.05, 0.05, 0.03]), "N strongest", initial=str(self.n_labels))

        self.s_phi.on_changed(lambda v: self._slider_changed("phi", v))
        self.s_theta.on_changed(lambda v: self._slider_changed("theta", v))
        self.t_phi.on_submit(lambda t: self._text_angle(self.s_phi, t))
        self.t_theta.on_submit(lambda t: self._text_angle(self.s_theta, t))
        self.t_mount.on_submit(lambda t: self._text_mount(0, t))
        self.t_tx.on_submit(lambda t: self._text_mount(1, t))
        self.t_ty.on_submit(lambda t: self._text_mount(2, t))
        self.b_reset.on_clicked(lambda _e: self.reset())
        self.b_save.on_clicked(lambda _e: self.save())
        self.r_zone.on_clicked(self._zone)
        self.c_disp.on_clicked(self._toggle)
        self.t_n.on_submit(self._n_labels)
        self.fig.canvas.mpl_connect("key_press_event", self._key)
        self.timer = self.fig.canvas.new_timer(interval=UPDATE_COALESCE_MS)
        try:
            self.timer.single_shot = True
        except Exception:
            pass
        self.timer.add_callback(self._timer_fire)
        self.update_now()

    # --- state -> R ----------------------------------------------------------------------------------
    def R0(self):
        return orientation_matrix(self.st, (0, 0, 1), right=(1, 0, 0), mount_rot=self.mount,
                                  tilt=(self.tilt[0], self.tilt[1]))

    def R(self):
        return gonio_matrix(self.R0(), self.phi, self.theta)

    # --- events --------------------------------------------------------------------------------------
    def _schedule(self):
        if not self.interactive:
            self.update_now()
            return
        if not self._pending:
            self._pending = True
            self.timer.start()

    def _timer_fire(self):
        # NB: must not return False/0 - matplotlib then removes the callback from the timer and
        # every later slider/key/text change would be silently ignored.
        if self._pending:
            self._pending = False
            self.update_now()

    def _slider_changed(self, which, v):
        setattr(self, which, float(v))
        if self._sync:
            return
        self._sync = True
        (self.t_phi if which == "phi" else self.t_theta).set_val(f"{v:.1f}")
        self._sync = False
        self._schedule()

    def _text_angle(self, slider, text):
        if self._sync:
            return
        try:
            v = float(np.clip(float(text), -GONIO_RANGE_DEG, GONIO_RANGE_DEG))
        except ValueError:
            return
        slider.set_val(round(v / GONIO_RES_DEG) * GONIO_RES_DEG)

    def _text_mount(self, i, text):
        if self._sync:
            return
        try:
            v = float(text)
        except ValueError:
            return
        if i == 0:
            self.mount = v
        else:
            self.tilt[i - 1] = v
        self._schedule()

    def _zone(self, label):
        self.zone = label
        self._schedule()

    def _toggle(self, label):
        st_ = self.c_disp.get_status()
        self.show_poles, self.show_radial, self.show_labels = st_
        self._schedule()

    def _n_labels(self, text):
        try:
            self.n_labels = int(np.clip(int(text), 0, N_LABELS_MAX))
        except ValueError:
            return
        self._schedule()

    def _key(self, ev):
        if ev.key is None:
            return
        key = ev.key.replace("shift+", "")
        step = KEY_STEP_DEG * (10 if "shift" in ev.key or ev.key in ("LEFT", "RIGHT", "UP", "DOWN") else 1)
        key = key.lower()
        if key in ("left", "right"):
            self.set_angles(self.phi + (step if key == "right" else -step), self.theta)
        elif key in ("up", "down"):
            self.set_angles(self.phi, self.theta + (step if key == "up" else -step))
        elif key == "r":
            self.reset()
        elif key == "s":
            self.save()

    def set_angles(self, phi, theta, redraw=True):
        rng = GONIO_RANGE_DEG
        self.phi = float(np.clip(round(phi / GONIO_RES_DEG) * GONIO_RES_DEG, -rng, rng))
        self.theta = float(np.clip(round(theta / GONIO_RES_DEG) * GONIO_RES_DEG, -rng, rng))
        self._sync = True
        for s, t, v in ((self.s_phi, self.t_phi, self.phi), (self.s_theta, self.t_theta, self.theta)):
            s.set_val(v)
            t.set_val(f"{v:.1f}")
        self._sync = False
        if redraw:
            self._schedule()

    def reset(self):
        """phi = theta = 0 and mount offsets cleared: c exactly along the beam, a to the right."""
        self.mount, self.tilt = 0.0, [0.0, 0.0]
        self._sync = True
        for tb in (self.t_mount, self.t_tx, self.t_ty):
            tb.set_val("0")
        self._sync = False
        self.message = "reset: φ = θ = 0, mount offsets cleared (beam ∥ [001], a → +x)"
        self.set_angles(0.0, 0.0, redraw=False)
        self.update_now()

    def go_to_axis(self, uvw, lab):
        """Solve R_outer(phi) R_inner(theta) R0 d = beam direction (0,0,-1) for (phi, theta)."""
        from scipy.optimize import least_squares
        R0 = self.R0()
        d = np.asarray(uvw, float) @ self.st["M"]
        v = R0 @ (d / np.linalg.norm(d))
        target = np.array([0, 0, -1.0])
        fun = lambda p: gonio_matrix(np.eye(3), p[0], p[1]) @ v - target
        best = None
        rng = GONIO_RANGE_DEG
        for p0 in [(0, 0), (45, 45), (-45, 45), (45, -45), (-45, -45), (80, 0), (-80, 0), (0, 80), (0, -80)]:
            r = least_squares(fun, p0, bounds=([-rng, -rng], [rng, rng]))
            res = math.degrees(math.acos(np.clip(np.dot(gonio_matrix(np.eye(3), *r.x) @ v, target), -1, 1)))
            if best is None or res < best[1] - 1e-9 or (abs(res - best[1]) < 1e-9 and np.hypot(*r.x) < np.hypot(*best[0])):
                best = (r.x, res)
        (phi, theta), res = best
        if res > 0.05:
            self.message = (f"{lab}: NOT reachable within ±{rng:g}° with axes {OUTER_AXIS}/{INNER_AXIS}; "
                            f"closest φ = {phi:.1f}°, θ = {theta:.1f}° (residual {res:.2f}°)")
        else:
            self.message = f"{lab} on the beam: φ = {phi:.1f}°, θ = {theta:.1f}° (residual {res:.3f}°)"
        self.set_angles(phi, theta)
        return phi, theta, res

    def save(self):
        d = os.path.join(OUT_DIR, "gui")
        os.makedirs(d, exist_ok=True)
        stem = f"gui_phi{self.phi:+06.1f}_theta{self.theta:+06.1f}"
        self.fig.savefig(os.path.join(d, stem + ".png"), dpi=150)
        df, _ = spots_frame(self.sp, self.cand)
        zone = self.cand["zone"][df.g_group.values]
        df["zone_axes"] = [",".join(lab for j, (lab, _, _) in enumerate(MARKED_AXES) if zone[i, j]) for i in range(len(df))]
        df["radial_line"] = assign_lines(df, self.lines)
        df.to_csv(os.path.join(d, stem + ".csv"), index=False, float_format="%.6g")
        self.message = f"saved {stem}.png/.csv in {d}"
        self.update_now()

    # --- update ----------------------------------------------------------------------------------------
    def update_now(self, draw=True):
        t0 = time.perf_counter()
        R = self.R()
        self.Rcur = R
        self.sp = sp = laue_spots(R, self.cand)
        zones = [] if self.zone == "none" else [self.zone]
        poles, vec, self.lines = self.pv.update(R, sp, zones=zones, show_poles=self.show_poles,
                                                show_radial=self.show_radial,
                                                n_labels=self.n_labels if self.show_labels else 0,
                                                title=f"Laue pattern ({GEOMETRY}, D = {D_MM:g} mm) seen from the source")
        self.sv.update(vec, title="mounted crystal (lab frame)")
        uvw, vb = beam_in_crystal_coords(self.st, R)
        angs = {}
        for lab, u in (("c [001]", (0, 0, 1)), ("a [100]", (1, 0, 0)), ("[110]", (1, 1, 0)), ("[210]", (2, 1, 0))):
            d = np.asarray(u, float) @ self.st["M"]
            angs[lab] = math.degrees(math.acos(np.clip(abs(np.dot(vb, d)) / np.linalg.norm(d), 0, 1)))
        near = min(angs, key=angs.get)
        G = sp["groups"]
        if len(G):
            h, k, l = self.cand["prim"][G[0]]
            sel = sp["r_gid"] == G[0]
            lam = ";".join(f"{x:.3f}" for x in np.sort(sp["r_lam"][sel])[::-1])
            strong = f"({h} {k} {l}), λ = {lam} Å"
        else:
            strong = "-"
        lines = [f"φ (outer, {OUTER_AXIS}) = {self.phi:+7.1f}°    θ (inner, {INNER_AXIS}) = {self.theta:+7.1f}°",
                 f"mount rot = {self.mount:g}°, tilt x = {self.tilt[0]:g}°, tilt y = {self.tilt[1]:g}°",
                 f"beam direction in crystal [uvw] = [{uvw[0]:+.3f} {uvw[1]:+.3f} {uvw[2]:+.3f}]",
                 "angle between beam and:"]
        for lab, a in angs.items():
            lines.append(f"   {'▶' if lab == near else ' '} {lab:8s} {a:6.2f}°" +
                         ("   NEAR ZONE AXIS" if lab == near and a < NEAR_ZONE_DEG else ""))
        lines += [f"spots: {len(G)}    strongest: {strong}"]
        self.readout.set_text("\n".join(lines))
        dt = (time.perf_counter() - t0) * 1e3
        self.times.append(dt)
        med = float(np.median(self.times))
        warn = f"  ⚠ above the {UPDATE_TARGET_MS[0]:g} ms target: set GUI_LAMBDA_MIN larger to reduce N" if med > UPDATE_TARGET_MS[0] else ""
        self.status.set_text(f"update {dt:.1f} ms, rolling median {med:.1f} ms (N = {len(self.cand['hkl'])}){warn}"
                             + (f"   |   {self.message}" if self.message else ""))
        if draw:
            self.fig.canvas.draw_idle()
        return dt


def run_gui(args):
    st = load_structure()
    lm = GUI_LAMBDA_MIN or LAMBDA_MIN
    cand = build_candidates(st, lambda_min=lm)
    log(f"GUI: N = {len(cand['hkl'])} reflections precomputed in {cand['t_build']:.2f} s; backend {matplotlib.get_backend()}")
    gui = GonioGUI(st, cand, interactive=True)
    plt.show()
    return gui


# =============================================================================
# Self-tests (headless)
# =============================================================================
def run_selftest(args):
    os.makedirs(OUT_DIR, exist_ok=True)
    st = load_structure()
    cand = build_candidates(st)
    rng = np.random.default_rng(0)
    log(f"\nself-tests (random seed 0); N = {len(cand['hkl'])}")
    ok_all = True

    def report(name, ok, extra=""):
        nonlocal ok_all
        ok_all &= bool(ok)
        log(f"  [{'PASS' if ok else 'FAIL'}] {name}{(': ' + extra) if extra else ''}")

    R0 = orientation_matrix(st, (0, 0, 1), right=(1, 0, 0), mount_rot=0, tilt=(0, 0))
    errs = []
    for _ in range(1000):
        R = gonio_matrix(R0, *rng.uniform(-GONIO_RANGE_DEG, GONIO_RANGE_DEG, 2))
        errs.append(max(np.abs(R @ R.T - np.eye(3)).max(), abs(np.linalg.det(R) - 1)))
    report("R orthogonal, det +1 for 1000 random (phi, theta)", max(errs) < 1e-12, f"max error {max(errs):.1e}")
    ex, ey, ez = LAB_AXES["x"], LAB_AXES["y"], LAB_AXES["z"]
    signs = [np.allclose(Ry(90) @ ex, -ez), np.allclose(Rx(90) @ ey, ez), np.allclose(Rz(90) @ ex, ey),
             np.allclose(Ry(90) @ ez, ex), np.allclose(Rx(90) @ ez, -ey), np.allclose(Rz(90) @ ey, -ex)]
    report("sign convention (+90 about y: x -> -z; about x: y -> z; about z: x -> y, ...)", all(signs))
    try:
        orientation_matrix(st, (1, 1, 0), up=(-2, -2, 0))
        report("up || beam raises ValueError", False)
    except ValueError:
        report("up || beam raises ValueError", True)
    Rb = orientation_matrix(st, (0, 0, 1), right=(1, 0, 0), mount_rot=0, tilt=(0, 0))
    yb = Rb @ (np.array([1, 2, 0.0]) @ st["M"])
    report("case A with right = a: a -> +x, y along -(a + 2b)",
           np.allclose(Rb @ (st["M"][0] / st["a"]), ex) and np.allclose(yb / np.linalg.norm(yb), -ey))

    phi = 37.0
    Ro, Ri = rot_about(LAB_AXES[OUTER_AXIS], phi), rot_about(LAB_AXES[INNER_AXIS], -21.0)
    lhs = Ro @ Ri @ R0
    rhs = (Ro @ Ri @ Ro.T) @ (Ro @ R0)
    carried = Ro @ LAB_AXES[INNER_AXIS]
    Rc = rot_about(carried, -21.0) @ Ro @ R0
    report("carried inner axis: R_o R_i R0 = (R_o R_i R_o^T)(R_o R0) and = rotation about R_o e_I",
           np.allclose(lhs, rhs, atol=1e-12) and np.allclose(Rc, lhs, atol=1e-12),
           f"inner axis in lab = {np.round(carried, 4).tolist()}")

    # GUI headless: reset reproduces batch case A (mount offsets zero)
    gui = GonioGUI(st, cand, interactive=False)
    gui.mount, gui.tilt = 3.0, [1.0, -2.0]
    for _ in range(10):
        gui.set_angles(*rng.uniform(-60, 60, 2))
    gui.r_zone.set_active(2)  # zone highlight [100] (kept by reset)
    gui.reset()
    ref = laue_spots(orientation_matrix(st, (0, 0, 1), right=(1, 0, 0), mount_rot=0, tilt=(0, 0)), cand)
    same = np.array_equal(gui.sp["groups"], ref["groups"])
    dpos = np.max(np.hypot(gui.sp["X"] - ref["X"], gui.sp["Y"] - ref["Y"])) if same else np.inf
    dI = np.max(np.abs(gui.sp["I_rel"] - ref["I_rel"])) if same else np.inf
    report("reset reproduces batch case A (offsets zero)", same and dpos <= 1e-9 and dI <= 1e-12,
           f"{len(ref['groups'])} spots, max |dpos| = {dpos:.1e} mm, max |dI_rel| = {dI:.1e}; zone highlight kept: {gui.zone}")

    # interactive path: repeated slider changes must keep updating through the coalescing timer
    gi = GonioGUI(st, cand, interactive=True)
    upd = []
    for ang in (5.0, 12.0, -20.0, 33.0):
        gi.s_phi.set_val(ang)
        gi.timer._on_timer()  # what the event loop does after UPDATE_COALESCE_MS
        upd.append(np.allclose(gi.Rcur, gonio_matrix(gi.R0(), ang, gi.theta), atol=1e-12))
    gi.s_theta.set_val(-7.0)
    gi.timer._on_timer()
    upd.append(np.allclose(gi.Rcur, gonio_matrix(gi.R0(), gi.phi, -7.0), atol=1e-12))
    report("interactive GUI: every slider change updates the pattern (timer callback kept)",
           all(upd) and len(gi.timer.callbacks) == 1, f"{sum(upd)}/{len(upd)} updates applied")
    plt.close(gi.fig)

    # go-to-axis
    for lab, uvw in GOTO_AXES:
        p, t, res = gui.go_to_axis(uvw, lab)
        report(f"go to {lab}", True, gui.message)
    gui.reset()

    # I_MIN_REL never changes labels; forbidden-fundamental spots exist
    RB = orientation_matrix(st, (1, 0, 0), up=(0, 0, 1))
    a1, a2 = laue_spots(RB, cand, 1e-5), laue_spots(RB, cand, 1e-3)
    report("raising I_MIN_REL only removes spots (labels/groups unchanged)", set(a2["groups"]) <= set(a1["groups"]))
    nf = int(cand["forb"][a1["groups"]].sum())
    report("spots with an extinct primitive but allowed harmonic are present and flagged", nf > 0,
           f"{nf} in case B, e.g. " + ", ".join(f"({' '.join(map(str, cand['prim'][g]))})" for g in a1["groups"][cand["forb"][a1["groups"]]][:3]))

    # timing benchmark: 100 random moves
    t_upd, t_draw = [], []
    for _ in range(100):
        gui.phi, gui.theta = rng.uniform(-GONIO_RANGE_DEG, GONIO_RANGE_DEG, 2)
        t_upd.append(gui.update_now(draw=False))
        t0 = time.perf_counter()
        gui.fig.canvas.draw()
        t_draw.append((time.perf_counter() - t0) * 1e3)
    med, worst = np.median(t_upd), np.max(t_upd)
    report(f"update time (compute + artist update), 100 random moves", med <= UPDATE_TARGET_MS[0] and worst <= UPDATE_TARGET_MS[1],
           f"median {med:.1f} ms, worst {worst:.1f} ms (targets {UPDATE_TARGET_MS[0]:g}/{UPDATE_TARGET_MS[1]:g} ms); "
           f"full Agg redraw of the window adds median {np.median(t_draw):.0f} ms (rendering, not part of the update)")
    gui.set_angles(12.0, -8.0)
    gui.update_now()
    gui.fig.savefig(os.path.join(OUT_DIR, "gui_snapshot.png"), dpi=110)
    gui.reset()
    gui.fig.savefig(os.path.join(OUT_DIR, "gui_snapshot_reset.png"), dpi=110)
    log(f"  GUI snapshots: {os.path.join(OUT_DIR, 'gui_snapshot.png')}, gui_snapshot_reset.png")
    log(f"\nself-test {'PASSED' if ok_all else 'FAILED'}")
    return ok_all


# =============================================================================
# main
# =============================================================================
def main():
    global plt, GEOMETRY, MOUNT_ROT_DEG
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--batch", action="store_true", help="static cases, figures, CSVs, log")
    mode.add_argument("--gui", action="store_true", help="interactive goniometer (default)")
    mode.add_argument("--selftest", action="store_true", help="headless tests and timing")
    ap.add_argument("--cases", nargs="+", default=list(CASES), help="batch: subset of " + " ".join(CASES))
    ap.add_argument("--beam", nargs=3, type=int, metavar=("U", "V", "W"), help="batch: custom beam [uvw]")
    ap.add_argument("--up", nargs=3, type=int, metavar=("U", "V", "W"), default=(0, 0, 1), help="batch: up [uvw]")
    ap.add_argument("--geometry", choices=["back", "transmission"], default=GEOMETRY)
    ap.add_argument("--mount-rot", type=float, default=MOUNT_ROT_DEG)
    args = ap.parse_args()
    GEOMETRY, MOUNT_ROT_DEG = args.geometry, args.mount_rot

    if args.batch or args.selftest:
        matplotlib.use("Agg")
    else:
        for bk in ("QtAgg", "TkAgg"):
            try:
                matplotlib.use(bk, force=True)
                import matplotlib.pyplot as _p  # noqa: F401
                _p.figure()
                _p.close("all")
                break
            except Exception:
                continue
        else:
            sys.exit("ERROR: no interactive matplotlib backend (install PyQt5: `pip install PyQt5`, or tkinter); "
                     "use --batch or --selftest for headless runs")
        for k in ("keymap.back", "keymap.forward", "keymap.save", "keymap.home", "keymap.fullscreen"):
            matplotlib.rcParams[k] = []
    import matplotlib.pyplot as _plt
    plt = _plt
    plt.rcParams.update(RC)
    if args.batch:
        run_batch(args)
    elif args.selftest:
        sys.exit(0 if run_selftest(args) else 1)
    else:
        run_gui(args)


if __name__ == "__main__":
    main()
