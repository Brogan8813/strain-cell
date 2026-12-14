"""The one configuration file (config.toml next to the scripts): loading, defaults, path resolution."""
from __future__ import annotations

import copy
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_PATH = ROOT / "config.toml"

DEFAULTS = {
    "data": {"dir": ".", "pattern": "*_{run:04d}.root", "csv": "results/fits.csv", "plots": "results",
             "field_range_T": [], "other_config": ""},
    "detectors": {"use": [], "t0": {}, "t0_shift_bins": 0.0, "fit_start_ns": 10.0, "fit_end_ns": 8000.0,
                  "bkg_first_bin": 500, "bkg_gap_bins": 1000},
    "rrf": {"freq_MHz": "auto", "offset_ppm": 0.0, "pack_ns": 1.0},
    "phases": {"fallback": "self", "match_tol_T": 0.05},
    "fft": {"apodization": "medium", "pad_pow2": 17, "range_mT": [-60.0, 60.0], "grid_step_ppm": 0.0,
            "grid_range_pct": [-3.0, 3.0]},
    "fit": {"minos": False, "ag_search_mT": 2.0, "peak_search_ppm": 30000.0, "two_stage": True},
    "model": {"reference": "Ag", "A": 0.25, "phi": "auto", "nu_ref": "auto", "component": []},
}


def _merge(base: dict, new: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in new.items():
        out[k] = _merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


def load_config(path=None) -> dict:
    """Config dict with defaults filled in; data/csv/plot paths made absolute relative to the config file."""
    path = Path(path) if path else DEFAULT_PATH
    with open(path, "rb") as f:
        cfg = _merge(DEFAULTS, tomllib.load(f))
    base = path.resolve().parent
    for k in ("dir", "csv", "plots"):
        p = Path(cfg["data"][k])
        cfg["data"][k] = str(p if p.is_absolute() else (base / p).resolve())
    cfg["_path"] = str(path.resolve())
    if not cfg["model"]["component"]:
        raise ValueError(f"{path}: [[model.component]] list is empty")
    return cfg


def phases_for_field(cfg: dict, B0: float):
    """(phases {det: deg}, key) for the stored field closest to B0 within match_tol_T, else (None, None)."""
    best = None
    for key, table in cfg["phases"].items():
        if not isinstance(table, dict):
            continue                                  # 'fallback', 'match_tol_T'
        try:
            dB = abs(float(key) - B0)
        except ValueError:
            continue
        if dB <= cfg["phases"]["match_tol_T"] and (best is None or dB < best[0]):
            best = (dB, key, table)
    return (dict(best[2]), best[1]) if best else (None, None)


def write_phases(cfg_path, key: str, phases: dict, comment: str = ""):
    """Insert or replace the [phases."<key>"] table in the TOML file (line based; keeps everything else)."""
    lines = Path(cfg_path).read_text(encoding="utf-8").splitlines()
    header = f'[phases."{key}"]'
    out, skip = [], False
    for ln in lines:
        s = ln.strip()
        if s == header:
            skip = True
            continue
        if skip and s.startswith("["):
            skip = False
        if not skip:
            out.append(ln)
    while out and not out[-1].strip():
        out.pop()
    out += ["", header] + ([f"# {comment}"] if comment else [])
    out += [f"{name} = {val:.2f}" for name, val in phases.items()]
    Path(cfg_path).write_text("\n".join(out) + "\n", encoding="utf-8")
