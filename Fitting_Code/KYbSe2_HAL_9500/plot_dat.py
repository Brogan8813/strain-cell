#!/usr/bin/env python3
"""
Generic plotter for ASCII .dat files (musrfit / musrview exports, msr2data tables, plain tables).
Detects header lines, column names and delimiter automatically.

    python plot_dat.py file.dat --list                 # show header + columns, then exit
    python plot_dat.py file.dat                        # col 0 vs all other columns
    python plot_dat.py file.dat --x 0 --y 1 --yerr 2   # by index
    python plot_dat.py file.dat --x time --y asym --yerr err   # by (partial) name
Run with no arguments (VS Code Run button / Interactive Window) -> uses CONFIG below.
"""
import argparse, re, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent)) if "__file__" in globals() else None

if "ipykernel" in sys.modules:          # Interactive Window: separate zoomable window
    try:
        get_ipython().run_line_magic("matplotlib", "tk")   # noqa: F821
    except Exception:
        pass

# ---- CONFIG: used when run with no arguments. Edit here.
NORM_FIELD = "none"   # x axis: "none" = Field (G) | "ratio" = B/B0 | "shift" = (B-B0)/B0 in %
                        # B0 = applied field from the matching .root header; use when overlaying different fields
DATA = r"C:\Users\TBrogan\strain-cell\Fitting_Code\KYbSe2_HAL_9500"
RUNS = [1766, 1767, 1768, 1769]
INTERACTIVE_ARGS = [rf"{DATA}\{r}.dat" for r in RUNS] + [
    "--exclude", "theo|fit|model|calc",   # columns to ignore (regex on column name)
    # "--xlim", "64000", "66000",          # Gauss
    "--xunit", "auto",               # x converted to Gauss: auto | MHz | G | T | mT
    "--norm-field", NORM_FIELD,
    # "--list",
    # "--x", "0", "--y", "1", "--yerr", "2",
]

NUMLINE = re.compile(r"^\s*[-+]?(\d|\.\d|nan|inf)", re.I)


def resolve(fname):
    """Exact path, else unique file in the same folder whose name contains the stem (e.g. 1766)."""
    p = Path(fname)
    if p.exists():
        return p
    folder = p.parent if p.parent.exists() else Path(".")
    hits = sorted(q for q in folder.iterdir() if q.is_file() and p.stem in q.name
                    and q.suffix.lower() in (".dat", ".txt", ".csv", ".asc"))
    if len(hits) == 1:
        print(f"{p.name} not found, using {hits[0].name}")
        return hits[0]
    dats = sorted(q.name for q in folder.iterdir() if q.suffix.lower() in (".dat", ".txt", ".csv"))
    raise SystemExit(f"{p} not found. Candidates with '{p.stem}': {[h.name for h in hits]}\n"
                        f"Data files in {folder}: {dats}")


def read_dat(fname):
    fname = resolve(fname)
    lines = Path(fname).read_text(errors="replace").splitlines()
    header, body = [], []
    for ln in lines:
        if not ln.strip():
            continue
        (body if NUMLINE.match(ln) else header).append(ln)
    if not body:
        raise SystemExit(f"{fname}: no numeric lines found")
    delim = "," if body[0].count(",") >= 1 else (";" if ";" in body[0] else None)
    rows = []
    for ln in body:
        parts = [p for p in (ln.split(delim) if delim else ln.split()) if p.strip() != ""]
        try:
            rows.append([float(p) for p in parts])
        except ValueError:
            continue
    ncol = max(map(len, rows))                       # keep every row, pad short ones with NaN
    data = np.full((len(rows), ncol), np.nan)
    for i, r in enumerate(rows):
        data[i, :len(r)] = r
    names = None
    for h in reversed(header):                       # last header line with ncol tokens
        toks = [t for t in re.split(r"[,;\t]|\s{1,}", h.lstrip("#%! ").strip()) if t]
        if len(toks) == ncol:
            names = toks
            break
    names = names or [f"col{i}" for i in range(ncol)]
    return data, names, header


GAMMA_G = 135.538817e-4   # MHz/G


def msr_fourier_units(fname):
    """'units' from the FOURIER block of the matching <run>*.msr file (musrview exports in these units)."""
    m = re.search(r"\d{3,}", Path(fname).stem)
    if not m:
        return None
    for msr in sorted(Path(fname).parent.glob(f"{m.group(0)}*.msr")):
        u = re.search(r"^FOURIER\b.*?^units\s+(\S+)", msr.read_text(errors="replace"), re.M | re.S)
        if u:
            return {"gauss": "G", "tesla": "T", "mhz": "MHz", "mc/s": "MHz"}.get(u.group(1).lower())
    return None


def to_gauss(x, name, unit, fname=None):
    if unit == "auto":
        n = name.lower()
        unit = ("mT" if "(mt)" in n else
                "G" if ("(g)" in n or "gauss" in n or "[g]" in n) else
                "T" if ("(t)" in n or "[t]" in n or "tesla" in n) else
                "MHz" if "mhz" in n else None)
        # musrview names the column 'freq' whatever the units, so trust the .msr FOURIER units over the name
        unit = unit or (fname and msr_fourier_units(fname))
        if unit is None:     # no unit / msr: muSR freqs are < ~1400 MHz (10 T), fields in G are larger
            unit = "G" if np.nanmedian(np.abs(x)) > 2000 else "MHz"
            print(f"  WARNING: x unit not in column name or .msr, guessing {unit} from magnitude; set --xunit")
    return {"MHz": x / GAMMA_G, "G": x, "T": x * 1e4, "mT": x * 10}[unit], unit


def is_xcol(c, name):
    v = c[np.isfinite(c)]
    return len(v) > 3 and (np.all(np.diff(v) > 0) or re.search(r"freq|field|time|mhz|gauss", name, re.I))


def run_label(fname, no_temp=False):
    """('T = 5 K (run 1766)', B0 in G) using the matching deltat_*_<run>.root header if available."""
    m = re.search(r"\d{3,}", Path(fname).stem)
    run = m.group(0) if m else Path(fname).stem
    if no_temp or not m:
        return f"run {run}", None
    try:
        import plot_musr, uproot
        folder = Path(fname).parent
        roots = sorted(folder.glob(f"*_{run}.root"))
        if roots:
            h = plot_musr.parse_header(plot_musr.header_strings(uproot.open(roots[0])))
            B0 = plot_musr.applied_field_gauss(h)
            if "T" in h:
                return f"T = {h['T']:g} {h['Tunit']} (run {run})", B0
            return f"run {run}", B0
    except Exception as e:
        print(f"  (no temperature for run {run}: {e})")
    return f"run {run}", None


def col(spec, names):
    if spec is None:
        return None
    if re.fullmatch(r"\d+", spec):
        return int(spec)
    hits = [i for i, n in enumerate(names) if spec.lower() == n.lower()] or \
            [i for i, n in enumerate(names) if spec.lower() in n.lower()]
    if not hits:
        raise SystemExit(f"column '{spec}' not found in {names}")
    return hits[0]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("files", nargs="+")
    p.add_argument("--x", default="0", help="x column (index or name)")
    p.add_argument("--y", nargs="+", help="y column(s); default: all except x and error columns")
    p.add_argument("--yerr", nargs="+", help="error column(s), one per y")
    p.add_argument("--xlim", type=float, nargs=2, help="in Gauss")
    p.add_argument("--xunit", default="auto", choices=["auto", "MHz", "G", "T", "mT"],
                    help="unit of x in the file (converted to Gauss)")
    p.add_argument("--logy", action="store_true")
    p.add_argument("--list", action="store_true")
    p.add_argument("--exclude", default="theo|fit|model|calc", help="regex: ignore matching columns")
    p.add_argument("--no-temp", action="store_true", help="don't look up T in the matching .root file")
    p.add_argument("--norm-field", choices=["none", "ratio", "shift"], default="none",
                    help="x axis: Field (G), B/B0, or (B-B0)/B0 in %% (B0 = applied field from .root header)")
    p.add_argument("-o", "--out", default="dat_plot.png")
    a = p.parse_args(INTERACTIVE_ARGS if ("ipykernel" in sys.modules or len(sys.argv) == 1) else None)

    fig, ax = plt.subplots(figsize=(8, 4.8))
    colors = plt.cm.plasma(np.linspace(0, 0.85, len(a.files)))
    styles = ["-", "--", ":", "-."]
    for k, fname in enumerate(a.files):
        data, names, header = read_dat(fname)
        if a.list:
            print(f"=== {fname}: {data.shape[0]} rows x {data.shape[1]} columns")
            print("header:"); [print("   ", h) for h in header[:30]]
            for i, n in enumerate(names):
                c = data[:, i]
                print(f"  [{i}] {n:20s} min={np.nanmin(c):.6g} max={np.nanmax(c):.6g}")
            continue
        ix = col(a.x, names)
        xcols = sorted({ix} | {i for i in range(len(names)) if is_xcol(data[:, i], names[i])})
        if a.y:
            iy = [col(s, names) for s in a.y]
        else:
            iy = [i for i, n in enumerate(names)
                    if i not in xcols and not re.search(r"err|sigma|^d", n, re.I)
                    and not (a.exclude and re.search(a.exclude, n, re.I))]
            skipped = [n for n in names if a.exclude and re.search(a.exclude, n, re.I)]
            if skipped:
                print(f"{Path(fname).name}: ignoring {skipped}")
            elif re.fullmatch(r"col\d+", names[0]):
                print(f"{Path(fname).name}: no column names in header -> cannot identify theory "
                        f"columns automatically; use --y to choose (run --list)")
        ie = [col(s, names) for s in a.yerr] if a.yerr else [None] * len(iy)
        base, B0 = run_label(fname, a.no_temp and a.norm_field == "none")
        if a.norm_field != "none" and not B0:
            raise SystemExit(f"{fname}: --norm-field needs the applied field from a matching *_<run>.root file")
        for n_, (j, e) in enumerate(zip(iy, ie)):
            jx = max([c for c in xcols if c < j] or [ix])      # x column belonging to this y
            m = np.isfinite(data[:, jx]) & np.isfinite(data[:, j])
            x, unit = to_gauss(data[m, jx], names[jx], a.xunit, fname)
            print(f"{Path(fname).name}: y='{names[j]}' vs x='{names[jx]}' ({unit} -> G), "
                    f"{m.sum()} points, {x.min():.6g}-{x.max():.6g} G")
            if a.xlim:                                         # --xlim is in Gauss
                m[m] &= (x >= a.xlim[0]) & (x <= a.xlim[1])
                x, _ = to_gauss(data[m, jx], names[jx], unit)
            if a.norm_field == "ratio":
                x = x / B0
            elif a.norm_field == "shift":
                x = (x - B0) / B0 * 100
            lab = base if len(iy) == 1 else f"{base}: {names[j]}"
            if e is not None:
                ax.errorbar(x, data[m, j], data[m, e], fmt="o", ms=2.5, lw=0.8, color=colors[k], label=lab)
            else:
                ax.plot(x, data[m, j], styles[n_ % 4], lw=1, color=colors[k], label=lab)
        ax.set_ylabel(", ".join(dict.fromkeys(names[j] for j in iy)))
    if a.list:
        return
    ax.set_xlabel({"none": "Field (G)", "ratio": r"$B/B_0$", "shift": r"$(B-B_0)/B_0$ (%)"}[a.norm_field])
    if a.norm_field == "none":         # frequency axis only meaningful for an absolute field axis
        sec = ax.secondary_xaxis("top", functions=(lambda B: B * GAMMA_G, lambda f: f / GAMMA_G))
        sec.set_xlabel("Frequency (MHz)", fontsize=8)
        if a.xlim:
            ax.set_xlim(*a.xlim)
    if a.logy:
        ax.set_yscale("log")
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(a.out, dpi=200)
    print("saved", a.out)
    plt.show()


if __name__ == "__main__":
    main()