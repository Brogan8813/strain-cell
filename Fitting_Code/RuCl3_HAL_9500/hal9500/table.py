"""One CSV row per run: run, T, B, nu, K, lambda/sigma, fractions (all with errors), chi2. Upsert by run number."""
from __future__ import annotations

import csv
import os
from pathlib import Path

from .fit import FitResult
from .model import TFModel
from .reduce import RRFData


def make_row(data: RRFData, result: FitResult, model: TFModel) -> dict:
    r = result
    row = {"run": data.run, "file": Path(data.path).name, "T_K": data.T, "T_err_K": data.T_err, "B0_T": data.B0,
           "title": data.title, "nu_rrf_MHz": f"{data.nu_rrf:.6f}", "phases": data.phase_source}
    for n in ("A", "phi"):
        row[n], row[n + "_err"] = r.values[n], r.errors[n]
    for c in model.comp_names():
        row[f"nu_{c}"], row[f"nu_{c}_err"] = r.derived[f"nu_{c}"]
        row[f"B_{c}"], row[f"B_{c}_err"] = r.derived[f"B_{c}"]
        if c != model.ref:
            row[f"K_{c}"], row[f"K_{c}_err"] = r.values[f"K_{c}"], r.errors[f"K_{c}"]
        rn = model.rate_name(c)
        row[rn], row[rn + "_err"] = r.values[rn], r.errors[rn]
        row[f"f_{c}"], row[f"f_{c}_err"] = r.derived[f"f_{c}"]
        dn = f"dphi_{c}"
        if dn not in r.fixed:
            row[dn], row[dn + "_err"] = r.values[dn], r.errors[dn]
    row.update(chi2=f"{r.chi2:.2f}", ndf=f"{r.ndf:.1f}", chi2_red=f"{r.chi2_red:.4f}", valid=r.valid,
               at_limit=" ".join(sorted(r.at_limit)),
               shared=" ".join(sorted(r.shared)), fit_s=f"{r.seconds:.2f}",
               file_mtime=f"{os.path.getmtime(data.path):.0f}" if os.path.exists(data.path) else "")
    if r.global_chi2:
        row["global_chi2_red"] = f"{r.global_chi2[0] / r.global_chi2[1]:.4f}"
    return {k: (f"{v:.8g}" if isinstance(v, float) else v) for k, v in row.items()}


def read_rows(csv_path):
    if not os.path.exists(csv_path):
        return [], None
    with open(csv_path, newline="") as f:
        rd = csv.DictReader(f)
        return list(rd), rd.fieldnames


def upsert(csv_path, row: dict):
    """Insert or replace the row with this run number; rows kept sorted by run."""
    rows, fields = read_rows(csv_path)
    if fields is not None and list(fields) != list(row):
        raise ValueError(f"{csv_path} has different columns (model changed?). Use another --csv file.")
    rows = [r for r in rows if int(r["run"]) != int(row["run"])] + [row]
    rows.sort(key=lambda r: int(r["run"]))
    Path(csv_path).parent.mkdir(parents=True, exist_ok=True)
    tmp = str(csv_path) + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(row))
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, csv_path)


def fitted(csv_path) -> dict:
    """{run: file mtime recorded at fit time}"""
    rows, _ = read_rows(csv_path)
    return {int(r["run"]): float(r["file_mtime"] or 0) for r in rows}
