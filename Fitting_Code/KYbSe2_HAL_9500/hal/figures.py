"""Figures. Line positions, widths, fractions and phases are the time-domain fit's; spectra are pictures of the
data, with the fit processed identically. Shifts are B - B_ref, B_ref = the fitted Ag line (SHIFT_REF "Ag") or
the header field ("nominal"); K = (B_i - B_ref) / B_ref.
Colours: sample line 1, 2, 3, 4 = blue, orange, red, cyan in every figure (checked for colour-blind separation;
the old orange/green pair was indistinguishable for protanopes); Ag / background in greys; maps in magma (lightness
rises monotonically with the value), grey = not measured. Maps draw only measured fields / temperatures."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullFormatter, NullLocator

from . import AG_ZONE, GAMMA_G, by_field, spectra

LINE_COLORS = ["#1f77b4", "#ff7f0e", "#d62728", "#17becf", "#9467bd", "#8c564b"]
SHADE = {"Ag": "0.45", "bkg": "0.72"}
KIND = {"re": "phase-corrected Re FFT", "mag": "|FFT|", "power": "power spectrum |FFT|²"}
YLAB = {"re": "Re FFT, phase corrected", "mag": "|FFT|", "power": "power |FFT|²"}
MARKS = "osDphP*"    # one per field; no triangles: open triangles mark the one-fewer / one-more models
PEAK_MARKS = "osDp"  # peak 1, 2, ... read from the spectra (lowest field first)
AG_MARK = "h"        # the Ag peak read from the spectra
FIELD_COLORS = ["#0072b2", "#e69f00", "#009e73", "#d55e00", "#000000"]   # one per field, lowest first (Okabe-Ito;
                     # passes the colour-blind separation check as a set, the closest pairs are not neighbours;
                     # a sixth field would reuse the first colour)
ALT_MATCH = 0.3      # %: a line of the one-fewer / one-more model matches a chosen line if K agrees this well
CMAP = "magma"
NODATA = "0.86"


def bref(run, fit, ref):
    return fit["B"][0] if ref == "Ag" else run["B0"]


def shift_label(ref):
    return (r"$B - B_{\rm Ag}$" if ref == "Ag" else r"$B - B_0$") + " (mT)"


def ratio_label(ref):
    return r"$B / B_{\rm Ag}$" if ref == "Ag" else r"$B / B_0$"


def sample(fit):
    return [i for i, role in enumerate(fit["role"]) if role.startswith("line")]


def color(k):
    return LINE_COLORS[k % len(LINE_COLORS)]


def hwhm_mT(lam):
    """Half width of a Lorentzian line with rate lam (1/us), in mT."""
    return lam / (2 * np.pi * GAMMA_G) / 10.0


def field_range(group, fits, ref, fixed=None):
    """Shift range (mT) for one field: to 3 half widths beyond the outermost fitted sample line."""
    if fixed:
        return tuple(fixed)
    hi = max([(fits[r["run"]]["B"][i] - bref(r, fits[r["run"]], ref)) / 10 + 3 * hwhm_mT(fits[r["run"]]["lam"][i])
              for r in group for i in sample(fits[r["run"]])] or [0.03 * group[0]["B0"] / 10])
    return -0.2 * hi, hi


def scaled(x, xs, S, fit, run, ref):
    """S(xs) on the grid x (mT), divided by its maximum away from the Ag line."""
    v = np.interp(x, xs, S)
    away = np.abs(x - (fit["B"][0] - bref(run, fit, ref)) / 10) > AG_ZONE * run["B0"] / 10
    top = v[away].max() if away.any() else v.max()
    return v / top if top > 0 else v


def win_text(win):
    return f"FFT {win['tmin']:g}-{win['tmax']:g} µs, {win['apod']} apodisation, zero padding x{win['pad']:g}"


def save(fig, path):
    fig.savefig(path, dpi=150)
    print("saved", path)


# ------------------------------------------------------------------------------------------------------------- maps
def plot_maps(runs, fits, spec, kind, cfg, win, path):
    """Left: base temperature, x = B0, y = B - B_ref, one column per measured field.
    Right: one map per field, x = B - B_ref, y = T (log), one row per measured temperature.
    Every column / row is scaled to its own maximum away from Ag; dots = fitted line centres."""
    ref = cfg["SHIFT_REF"]
    groups = by_field(runs)
    nf = len(groups)
    ncol = 2 if nf > 1 else 1
    nrow = max(int(np.ceil(nf / ncol)), 2)
    fig = plt.figure(figsize=(5.5 + 4.6 * ncol, 0.8 + 3.3 * nrow), layout="constrained")
    gs = fig.add_gridspec(nrow, 1 + ncol, width_ratios=[1.2] + [1] * ncol)
    kw = dict(cmap=CMAP, vmin=0, vmax=1, shading="flat", rasterized=True)
    ranges = {B0: field_range(g, fits, ref, cfg["SHIFT_RANGE"]) for B0, g in groups}

    ax = fig.add_subplot(gs[:, 0])
    y0, y1 = min(r[0] for r in ranges.values()), max(r[1] for r in ranges.values())
    ye = np.linspace(y0, y1, 701)
    yc = 0.5 * (ye[1:] + ye[:-1])
    B0s = np.array([B0 for B0, _ in groups]) / 1e4
    half = 0.4 * (np.diff(B0s).min() if nf > 1 else 1.0)
    tracks = {}
    for B0, group in groups:
        run = group[0]                                         # lowest temperature at this field
        fit, sp = fits[run["run"]], spec[run["run"]]
        Br = bref(run, fit, ref)
        col = scaled(yc, (sp["B"] - Br) / 10, sp["data"], fit, run, ref)
        ax.pcolormesh([B0 / 1e4 - half, B0 / 1e4 + half], ye, col[:, None], **kw)
        ax.annotate(f"{run['T'] * 1e3:.0f} mK", (B0 / 1e4, y1), xytext=(0, 2), textcoords="offset points",
                    ha="center", va="bottom", fontsize=7)
        for k, i in enumerate(sample(fit)):
            tracks.setdefault(k, []).append((B0 / 1e4, (fit["B"][i] - Br) / 10))
    for k, pts in sorted(tracks.items()):
        ax.plot(*zip(*pts), "--", color=color(k), lw=1.0, zorder=3)
        ax.plot(*zip(*pts), "o", ms=6, mfc="w", mec=color(k), mew=1.8, zorder=4, label=f"line {k + 1}, fitted centre")
    ax.set(xlim=(B0s.min() - 2.2 * half, B0s.max() + 2.2 * half), ylim=(y0, y1), xlabel=r"$B_0$ (T)",
           ylabel=shift_label(ref))
    ax.set_title("base temperature", pad=14)
    ax.set_xticks(B0s, [f"{b:g}" for b in B0s])
    ax.set_facecolor(NODATA)
    ax.legend(fontsize=7, loc="upper left", framealpha=0.85)

    for g, (B0, group) in enumerate(groups):
        ax = fig.add_subplot(gs[g // ncol, 1 + g % ncol])
        x0, x1 = ranges[B0]
        xe = np.linspace(x0, x1, 801)
        xc = 0.5 * (xe[1:] + xe[:-1])
        lT = np.log10([r["T"] for r in group])
        gaps = np.diff(lT)
        gaps = gaps[gaps > 0]
        h = min(0.12, 0.45 * gaps.min()) if len(gaps) else 0.12
        for run, lt in zip(group, lT):
            fit, sp = fits[run["run"]], spec[run["run"]]
            Br = bref(run, fit, ref)
            row = scaled(xc, (sp["B"] - Br) / 10, sp["data"], fit, run, ref)
            ax.pcolormesh(xe, [10 ** (lt - h), 10 ** (lt + h)], row[None, :], **kw)
            for k, i in enumerate(sample(fit)):
                ax.plot((fit["B"][i] - Br) / 10, run["T"], "o", ms=6, mfc="w", mec=color(k), mew=1.8, zorder=4)
        ax.set_yscale("log")
        ax.set_ylim(10 ** (lT.min() - 2.2 * h), 10 ** (lT.max() + 2.2 * h))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_yticks([r["T"] for r in group], [f"{r['T']:g}" for r in group])
        ax.set(xlim=(x0, x1), xlabel=shift_label(ref), ylabel="T (K)", title=f"$B_0$ = {B0 / 1e4:g} T")
        ax.set_facecolor(NODATA)
    fig.colorbar(ScalarMappable(Normalize(0, 1), CMAP), ax=fig.axes, shrink=0.75, pad=0.01,
                 label="spectrum / its maximum away from Ag")
    sub = "fitted Ag and background subtracted" if cfg["SUBTRACT_AG"] else "Ag line saturates"
    fig.suptitle(f"{KIND[kind]}: {win_text(win)}; {sub}; each column / row scaled to its maximum; "
                 f"grey = not measured", fontsize=9)
    save(fig, path)


# --------------------------------------------------------------------------------------------------------- overlays
def t_label(T):
    return f"{1e3 * T:.3g} mK" if T < 0.1 else f"{T:g} K"


def t_colors(n):
    """Colours for n temperatures, coldest first: plasma from dark blue to orange (lightness rises with T, so the
    order survives colour blindness and greyscale; the pale yellow end is left out)."""
    cm = plt.get_cmap("plasma")
    return [cm(v) for v in (np.linspace(0.0, 0.78, n) if n > 1 else [0.0])]


def plot_overlays(runs, fits, spec, kind, cfg, win, path):
    """One panel per field: the spectra of all temperatures overlaid on the absolute field axis, nothing subtracted
    and nothing normalised (one vertical scale for all T): data (thick, pale) and the fit processed identically
    (dashed), one colour per temperature. The vertical scale is set by the sample lines; the taller Ag peak runs
    off the top (its height relative to the axis is written there)."""
    ref = cfg["SHIFT_REF"]
    groups = by_field(runs)
    ncol = 2 if len(groups) > 1 else 1
    nrow = int(np.ceil(len(groups) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(7.0 * ncol, 0.9 + 4.4 * nrow), squeeze=False, layout="constrained")
    for ax, (B0, group) in zip(axs.flat, groups):
        x0, x1 = field_range(group, fits, ref, cfg["SHIFT_RANGE"])
        Br = bref(group[0], fits[group[0]["run"]], ref)
        lo, hi = (Br + 10 * x0) / 1e4, (Br + 10 * x1) / 1e4                      # T
        B_ag = fits[group[0]["run"]]["B"][0]                                      # G
        d_ag = spectra.ag_halfwidth(B0, win)                                      # G: Ag peak incl. window broadening
        cols = t_colors(len(group))
        top, bot, ag = 0.0, 0.0, 0.0
        for run, c in zip(group, cols):
            sp = spec[run["run"]]
            B = sp["B"] / 1e4
            m = (B >= lo) & (B <= hi)
            ax.plot(B[m], sp["data"][m], color=c, lw=2.6, alpha=0.5, solid_capstyle="round")
            ax.plot(B[m], sp["model"][m], color=c, lw=1.2, ls=(0, (5, 2)))
            away = m & (sp["B"] - B_ag > d_ag)
            top = max(top, sp["data"][away].max(), sp["model"][away].max())
            bot = min(bot, sp["data"][m].min(), sp["model"][m].min())
            ag = max(ag, sp["data"][m & (np.abs(sp["B"] - B_ag) <= d_ag)].max())
        top *= 1.4                                                                # room for the legend
        bot = 0.0 if kind != "re" else max(1.15 * bot, -0.6 * top)
        ax.set(xlim=(lo, hi), ylim=(bot, top), xlabel=r"$B$ (T)")
        ax.set_title(f"$B_0$ = {B0 / 1e4:g} T" + (f"   (Ag peak at {B_ag / 1e4:.4f} T: {ag / top:.1f}x the axis height)"
                                                   if ag > top else ""), fontsize=10)
        handles = [Line2D([], [], color=c, lw=2.0, label=f"{t_label(r['T'])} (run {r['run']})")
                   for r, c in zip(group, cols)]
        handles += [Line2D([], [], color="0.3", lw=2.6, alpha=0.5, label="data (raw)"),
                    Line2D([], [], color="0.3", lw=1.2, ls=(0, (5, 2)), label="fit, same processing")]
        ax.legend(handles=handles, fontsize=7.5, frameon=False, loc="upper right")
        ax.grid(alpha=0.2, lw=0.5)
    for ax in axs[:, 0]:
        ax.set_ylabel(YLAB[kind] + " (arb. units)")
    for ax in axs.flat[len(groups):]:
        ax.set_visible(False)
    fig.suptitle(f"{KIND[kind]} by temperature, raw data (nothing subtracted or normalised) and the fit: "
                 f"{win_text(win)}", fontsize=9)
    save(fig, path)


def base_spectra(runs, fits, spec, win, lo, hi):
    """The coldest run at each field (lowest field first), x = B - B_appl (G, B_appl = header field B0) cut to
    [lo, hi], data and fit divided by the maximum of the run's own Ag (silver) peak in the data.
    'away': points above the Ag peak (the sample lines), for the vertical scale."""
    out = []
    for g, (B0, group) in enumerate(by_field(runs)):
        run = group[0]
        fit, sp = fits[run["run"]], spec[run["run"]]
        ag = np.abs(sp["B"] - fit["B"][0]) <= spectra.ag_halfwidth(B0, win)   # G: Ag peak incl. window broadening
        norm = sp["data"][ag].max()
        x = sp["B"] - run["B0"]
        m = (x >= lo) & (x <= hi)
        out.append(dict(B0=B0, run=run, x=x[m], data=sp["data"][m] / norm, model=sp["model"][m] / norm,
                        away=~ag[m] & (x[m] > fit["B"][0] - run["B0"]), color=FIELD_COLORS[g % len(FIELD_COLORS)],
                        label=f"{B0 / 1e4:g} T: {t_label(run['T'])} (run {run['run']})"))
    return out


def plot_base_fields(runs, fits, spec, kind, cfg, win, path):
    """Field evolution at base temperature: the coldest run at each field, overlaid against B - B_appl (G, B_appl =
    header field B0), raw (nothing subtracted), each spectrum divided by the maximum of its own Ag (silver) peak.
    Data (thick, pale) and the fit processed identically (dashed, same factor), one colour per field.
    Top: full scale (Ag peak = 1). Bottom: the same curves, vertical scale set by the sample lines."""
    lo, hi = cfg["BASE_RANGE"]
    fig, (axf, axz) = plt.subplots(2, 1, figsize=(11, 9.5), sharex=True, layout="constrained",
                                   gridspec_kw={"height_ratios": [1, 1.3]})
    zmin, zmax, ymin, handles = 0.0, 0.0, 0.0, []
    for b in base_spectra(runs, fits, spec, win, lo, hi):
        x, data, model, c = b["x"], b["data"], b["model"], b["color"]
        for ax in (axf, axz):
            ax.plot(x, data, color=c, lw=2.4, alpha=0.5, solid_capstyle="round")
            ax.plot(x, model, color=c, lw=1.1, ls=(0, (5, 2)))
        if b["away"].any():
            zmax = max(zmax, data[b["away"]].max(), model[b["away"]].max())
            zmin = min(zmin, data[b["away"]].min(), model[b["away"]].min())
        ymin = min(ymin, data.min(), model.min())
        handles.append(Line2D([], [], color=c, lw=2.0, label=b["label"]))
    handles += [Line2D([], [], color="0.3", lw=2.4, alpha=0.5, label="data (raw FFT)"),
                Line2D([], [], color="0.3", lw=1.1, ls=(0, (5, 2)), label="fit, same processing")]
    ylab = YLAB[kind] + " / Ag peak maximum"
    axf.set(xlim=(lo, hi), ylim=(0.0 if kind != "re" else 1.1 * ymin, 1.05), ylabel=ylab)
    axf.set_title("full scale: each spectrum divided by the maximum of its Ag (silver) peak", fontsize=9)
    axz.set(ylim=(0.0 if kind != "re" else 1.2 * zmin, 1.3 * zmax or 1.0), ylabel=ylab,
            xlabel=r"$B - B_{\rm appl}$ (G)")
    axz.set_title("same curves, vertical scale set by the sample lines (Ag peak runs off the top)", fontsize=9)
    axf.legend(handles=handles, fontsize=8.5, frameon=False, loc="upper right")
    for ax in (axf, axz):
        ax.axvline(0, color="0.6", lw=0.6, zorder=0)
        ax.grid(alpha=0.2, lw=0.5)
    fig.suptitle(f"Field evolution of the {KIND[kind]} at base temperature; raw, nothing subtracted "
                 f"({win_text(win)})", fontsize=9)
    save(fig, path)


def plot_base_waterfall(runs, fits, spec, kind, cfg, win, path):
    """The same spectra as plot_base_fields (coldest run at each field, B - B_appl, each divided by its own Ag peak
    maximum) as a waterfall zoomed on the sample lines: x range cfg["WATERFALL_RANGE"] (G), one trace per field,
    lowest field at the bottom, offset by cfg["BASE_STEP"] (None: 1.15 x the tallest sample peak). The Ag peak is cut
    where it would reach the trace above. Data (thick, pale) and the fit processed identically (dashed); dotted
    line = each trace's zero."""
    lo, hi = cfg["WATERFALL_RANGE"]
    base = base_spectra(runs, fits, spec, win, lo, hi)
    top = max(max(b["data"][b["away"]].max(), b["model"][b["away"]].max()) for b in base if b["away"].any())
    step = cfg["BASE_STEP"] or 1.15 * top
    cap = 0.95 * step                                                    # Ag peak cut here (normalised units)
    fig, ax = plt.subplots(figsize=(9, 1.5 + 1.9 * len(base)), layout="constrained")
    for k, b in enumerate(base):
        y0, c = k * step, b["color"]
        ax.axhline(y0, color=c, lw=0.6, ls=":", zorder=0)
        ax.plot(b["x"], y0 + np.where(b["data"] > cap, np.nan, b["data"]), color=c, lw=2.4, alpha=0.5,
                solid_capstyle="round")
        ax.plot(b["x"], y0 + np.where(b["model"] > cap, np.nan, b["model"]), color=c, lw=1.1, ls=(0, (5, 2)))
        ax.text(hi - 0.02 * (hi - lo), y0 + 0.6 * step, b["label"], color=c, ha="right", va="bottom", fontsize=9)
    ymin = min(0.0, min(min(b["data"].min(), b["model"].min()) for b in base))
    ax.set(xlim=(lo, hi), ylim=(1.1 * ymin - 0.03 * step, len(base) * step),
           xlabel=r"$B - B_{\rm appl}$ (G)", ylabel=YLAB[kind] + " / Ag peak maximum (offset by field)")
    ax.set_yticks([k * step for k in range(len(base))], ["0"] * len(base))
    fig.legend(handles=[Line2D([], [], color="0.3", lw=2.4, alpha=0.5, label="data (raw FFT)"),
                        Line2D([], [], color="0.3", lw=1.1, ls=(0, (5, 2)), label="fit, same processing")],
               loc="outside lower center", ncol=2, fontsize=8.5, frameon=False)
    ax.set_title(f"Field evolution of the {KIND[kind]} at base temperature, lowest field at the bottom\n"
                 f"each spectrum divided by its Ag peak maximum, offset {step:.3g}; Ag peak (0 G) cut off\n"
                 f"raw, nothing subtracted ({win_text(win)})", fontsize=9)
    save(fig, path)


def plot_scaled(runs, fits, spec, kind, cfg, win, path):
    """All runs on one axis against B / B_ref (B_ref = fitted Ag line or header B0, SHIFT_REF): nothing subtracted,
    so the Ag peak at 1 is kept, and the data FFT with the fit processed identically. Colour = field (temperatures
    of a field share it: shades of one hue are too close to tell apart; the per-field overlays separate them).
    Spectra are per unit of each run's total fitted signal (detector weights), so fields compare directly.
    Top: full scale, Ag peak included. Bottom: the same curves, vertical scale set by the sample lines."""
    ref = cfg["SHIFT_REF"]
    groups = by_field(runs)
    lo, hi = np.inf, -np.inf
    for B0, group in groups:
        x0, x1 = field_range(group, fits, ref, cfg["SHIFT_RANGE"])
        Br = bref(group[0], fits[group[0]["run"]], ref)
        lo, hi = min(lo, 1 + 10 * x0 / Br), max(hi, 1 + 10 * x1 / Br)
    fig, (axf, axz) = plt.subplots(2, 1, figsize=(13, 11), sharex=True, layout="constrained",
                                   gridspec_kw={"height_ratios": [1, 1.3]})
    ymin, ymax, zmin, zmax, handles = 0.0, 0.0, 0.0, 0.0, []
    for g, (B0, group) in enumerate(groups):
        c = FIELD_COLORS[g % len(FIELD_COLORS)]
        for run in group:
            fit, sp = fits[run["run"]], spec[run["run"]]
            Br = bref(run, fit, ref)
            x = sp["B"] / Br
            m = (x >= lo) & (x <= hi)
            for ax in (axf, axz):
                ax.plot(x[m], sp["data"][m], color=c, lw=2.4, alpha=0.45, solid_capstyle="round")
                ax.plot(x[m], sp["model"][m], color=c, lw=1.1, ls=(0, (5, 2)))
            d_ag = spectra.ag_halfwidth(run["B0"], win)                        # G: Ag peak
            away = m & (sp["B"] - fit["B"][0] > d_ag)
            ymin = min(ymin, sp["data"][m].min(), sp["model"][m].min())
            ymax = max(ymax, sp["data"][m].max(), sp["model"][m].max())
            zmin = min(zmin, sp["data"][away].min(), sp["model"][away].min())
            zmax = max(zmax, sp["data"][away].max(), sp["model"][away].max())
        handles.append(Line2D([], [], color=c, lw=2.0,
                              label=f"{B0 / 1e4:g} T: " + ", ".join(t_label(r["T"]) for r in group)))
    handles += [Line2D([], [], color="0.45", lw=2.4, alpha=0.45, label="data (raw FFT), every run"),
                Line2D([], [], color="0.45", lw=1.1, ls=(0, (5, 2)), label="fit, same processing")]
    ylab = YLAB[kind] + (" (per unit of total signal, squared)" if kind == "power" else " (per unit of total signal)")
    axf.set(xlim=(lo, hi), ylim=(0.0 if kind != "re" else 1.1 * ymin, 1.04 * ymax), ylabel=ylab)
    axf.set_title("full scale: Ag (silver) peak at 1", fontsize=9)
    axz.set(ylim=(0.0 if kind != "re" else 1.2 * zmin, 1.3 * zmax), ylabel=ylab, xlabel=ratio_label(ref))
    axz.set_title("same curves, vertical scale set by the sample lines (Ag peak runs off the top)", fontsize=9)
    axf.legend(handles=handles, fontsize=8.5, frameon=False, loc="upper right")
    for ax in (axf, axz):
        ax.grid(alpha=0.2, lw=0.5)
    fig.suptitle(f"{KIND[kind]} of every run, field scaled; Ag peak and raw data kept, nothing subtracted "
                 f"({win_text(win)})", fontsize=9)
    save(fig, path)


# ----------------------------------------------------------------------------------------------------------- stacks
def plot_stacks(runs, fits, spec, kind, cfg, win, path):
    """One panel per field: spectra offset by temperature (lowest at the bottom), data (black) and the fit processed
    identically (grey dashed); coloured ticks at the fitted line centres. Absolute scale within a field."""
    ref = cfg["SHIFT_REF"]
    groups = by_field(runs)
    ncol = 2 if len(groups) > 1 else 1
    nrow = int(np.ceil(len(groups) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(6.6 * ncol, 0.8 + 3.4 * nrow), squeeze=False, layout="constrained")
    for ax, (B0, group) in zip(axs.flat, groups):
        x0, x1 = field_range(group, fits, ref, cfg["SHIFT_RANGE"])
        curves = []
        for run in group:
            fit, sp = fits[run["run"]], spec[run["run"]]
            Br = bref(run, fit, ref)
            x = (sp["B"] - Br) / 10
            m = (x >= x0) & (x <= x1)
            curves.append((run, fit, x[m], sp["data"][m], sp["model"][m], Br))
        step = 0.95 * max(c[3].max() for c in curves)
        for k, (run, fit, x, d, mo, Br) in enumerate(curves):
            off = k * step
            ax.axhline(off, color="0.85", lw=0.6, zorder=0)
            ax.plot(x, d + off, color="k", lw=1.1, label="data" if k == 0 else None)
            ax.plot(x, mo + off, color="0.5", lw=1.0, ls="--", label="fit, same processing" if k == 0 else None)
            ax.annotate(f"{run['T']:g} K", (x1, off), xytext=(-3, 3), textcoords="offset points", ha="right",
                        va="bottom", fontsize=8)
            for j, i in enumerate(sample(fit)):
                xi = (fit["B"][i] - Br) / 10
                ax.plot([xi, xi], [off, np.interp(xi, x, mo) + off], color=color(j), lw=1.6,
                        label=f"line {j + 1}, fitted centre" if k == 0 else None)
        ax.set(xlim=(x0, x1), xlabel=shift_label(ref), title=f"$B_0$ = {B0 / 1e4:g} T")
        ax.set_yticks([])
        ax.legend(fontsize=7, frameon=False, loc="upper left")
    for ax in axs.flat[len(groups):]:
        ax.set_visible(False)
    fig.suptitle(f"{KIND[kind]} by temperature: {win_text(win)}"
                 + ("; fitted Ag and background subtracted" if cfg["SUBTRACT_AG"] else ""), fontsize=9)
    save(fig, path)


# ------------------------------------------------------------------------------------------------------- components
def plot_components(runs, fits, spec_full, cfg, win, path):
    """Every run: phase-corrected Re FFT of the data (dots), the fit (black) and its components (shaded), which add
    up to the fit (as KV3Sb5 Ext. Data Fig. 9). Shows where the model misses."""
    ref = cfg["SHIFT_REF"]
    n = len(runs)
    ncol = min(3, n)
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(5.3 * ncol, 0.8 + 3.0 * nrow), squeeze=False, layout="constrained")
    ranges = {B0: field_range(g, fits, ref, cfg["SHIFT_RANGE"]) for B0, g in by_field(runs)}
    for ax, run in zip(axs.flat, runs):
        fit, sp = fits[run["run"]], spec_full[run["run"]]
        Br = bref(run, fit, ref)
        x = (sp["B"] - Br) / 10
        x0, x1 = ranges[round(run["B0"])]
        m = (x >= x0) & (x <= x1)
        away = m & (np.abs(x - (fit["B"][0] - Br) / 10) > AG_ZONE * run["B0"] / 10)
        top = 1.25 * max(sp["model"][away].max(), sp["data"][away].max())
        lines = sample(fit)
        for j, i in enumerate(sp["keep"]):
            role = fit["role"][i]
            c = SHADE.get(role) or color(lines.index(i))
            ax.fill_between(x[m], 0, sp["comps"][j][m], color=c, alpha=0.45, lw=0, label=role)
            ax.axvline((fit["B"][i] - Br) / 10, color=c, lw=1.0, ls="--")
        ax.plot(x[m][::3], sp["data"][m][::3], ".", ms=2.5, color="0.2", label="data")
        ax.plot(x[m], sp["model"][m], color="k", lw=1.1, label="fit (sum)")
        ax.set(xlim=(x0, x1), ylim=(-0.2 * top, top))
        ax.set_title(f"{run['B0'] / 1e4:g} T, {run['T']:g} K (run {run['run']}), "
                     f"$\\chi^2$/ndf = {fit['chi2'] / fit['ndf']:.3f}", fontsize=9)
        ax.tick_params(labelsize=7)
        ax.legend(fontsize=6, frameon=False, loc="upper right")
    for ax in axs[-1]:
        ax.set_xlabel(shift_label(ref))
    for ax in axs[:, 0]:
        ax.set_ylabel("Re FFT, phase corrected")
    for ax in axs.flat[n:]:
        ax.set_visible(False)
    fig.suptitle(f"Fit and its components ({win_text(win)}): the Ag peak is off scale; dashed = fitted centres; "
                 "lines with a phase offset from Ag are skewed to low field", fontsize=9)
    save(fig, path)


# ------------------------------------------------------------------------------------------------------------ trends
def plot_trends(runs, fits, cfg, path):
    """K, lambda, fraction and phase offset of every sample line against T; marker = field, colour = line.
    Open triangles: the same line in the (acceptable) model with one component fewer / more: does the trend survive?
    Fraction panel: Ag + background together (black); a drop in the sample fraction = wipe-out."""
    ref = cfg["SHIFT_REF"]
    fig, axs = plt.subplots(2, 2, figsize=(13, 9.0), layout="constrained")
    axK, axL, axF, axP = axs.flat
    groups = by_field(runs)
    nlines, alts = 0, set()
    for g, (B0, group) in enumerate(groups):
        mk = MARKS[g % len(MARKS)]
        F = [fits[r["run"]] for r in group]
        for k in range(max(len(sample(f)) for f in F)):
            nlines = max(nlines, k + 1)
            pts = [(r, f, sample(f)[k]) for r, f in zip(group, F) if len(sample(f)) > k]
            T = np.array([r["T"] for r, _, _ in pts])
            Br = np.array([bref(r, f, ref) for r, f, _ in pts])
            B, dB = np.array([f["B"][i] for _, f, i in pts]), np.array([f["dB"][i] for _, f, i in pts])
            kw = dict(fmt=mk + "-", color=color(k), ms=6, capsize=3, lw=1.2)
            axK.errorbar(T, 100 * (B / Br - 1), 100 * dB / Br, **kw)
            axL.errorbar(T, [f["lam"][i] for _, f, i in pts], [f["dlam"][i] for _, f, i in pts], **kw)
            axF.errorbar(T, [f["frac"][i] for _, f, i in pts], [f["dfrac"][i] for _, f, i in pts], **kw)
            axP.errorbar(T, [np.degrees(f["psi"][i]) for _, f, i in pts],
                         [np.degrees(f["dpsi"][i]) for _, f, i in pts], **kw)
        axF.plot([r["T"] for r in group],
                 [sum(f["frac"][i] for i, role in enumerate(f["role"]) if role in ("Ag", "bkg")) for f in F],
                 mk + "-", color="k", ms=6, lw=1.2)
        for r, f in zip(group, F):
            Br = bref(r, f, ref)
            for ns, alt in f.get("alt", {}).items():
                Ka = np.array([100 * (alt["B"][i] / Br - 1) for i in sample(alt)])
                for k, i in enumerate(sample(f)):
                    K = 100 * (f["B"][i] / Br - 1)
                    if not len(Ka) or np.min(np.abs(Ka - K)) > ALT_MATCH:
                        continue
                    ia = sample(alt)[int(np.argmin(np.abs(Ka - K)))]
                    up = int(ns) > f["lines"]
                    alts.add(up)
                    kw = dict(marker="^" if up else "v", mfc="none", mec=color(k), alpha=0.7, ms=7, ls="none")
                    axK.plot(r["T"], 100 * (alt["B"][ia] / Br - 1), **kw)
                    axL.plot(r["T"], alt["lam"][ia], **kw)
                    axF.plot(r["T"], alt["frac"][ia], **kw)
                    axP.plot(r["T"], np.degrees(alt["psi"][ia]), **kw)
    # one legend for the figure: colour = line, marker shape = field (grey), open triangles = +-1 models
    handles = [Line2D([], [], color=color(k), lw=1.6, label=f"line {k + 1}") for k in range(nlines)]
    handles.append(Line2D([], [], color="k", lw=1.6, label="Ag + background (fraction panel)"))
    handles += [Line2D([], [], marker=MARKS[g % len(MARKS)], color="0.35", ls="none", ms=6, label=f"{B0 / 1e4:g} T")
                for g, (B0, _) in enumerate(groups)]
    handles += [Line2D([], [], marker="^" if up else "v", mfc="none", mec="0.35", ls="none", ms=7,
                       label="same line, model with one component " + ("more" if up else "fewer"))
                for up in sorted(alts)]
    fig.legend(handles=handles, loc="outside lower center", ncol=len(handles), frameon=False, fontsize=8)
    axK.set(ylabel=(r"$K = (B_i - B_{\rm Ag})/B_{\rm Ag}$" if ref == "Ag" else r"$(B_i - B_0)/B_0$") + " (%)",
            title="shift")
    axL.set(ylabel=r"$\lambda$ (µs$^{-1}$)", title="relaxation rate (line width)")
    axF.set(ylabel="fraction of the signal", title="fraction (a drop in the sample lines = wipe-out)")
    axP.set(ylabel=r"phase offset from Ag, $\psi$ (deg)", title="line phase relative to Ag")
    Ts = [r["T"] for r in runs]
    for ax in axs.flat:
        ax.set_xlabel("T (K)")
        if min(Ts) > 0 and max(Ts) / min(Ts) > 10:
            ax.set_xscale("log")
        ax.grid(alpha=0.25, lw=0.5)
    fig.suptitle(f"Time-domain fits ({fits[runs[0]['run']]['phase']} phase model)"
                 + ("; Ag and narrow background fixed across T at each field" if cfg["FIX_AG"] else ""),
                 fontsize=9)
    save(fig, path)


# ------------------------------------------------------------------------------------------------- field dependence
def t_groups(runs, base_max):
    """Temperatures measured at more than one field: [(label, [runs])], base first. Base = every run below base_max
    (K), whatever its exact temperature; the others by their nominal temperature (rounded to 1 mK)."""
    base = [r for r in runs if r["T"] < base_max]
    rest = {}
    for r in runs:
        if r["T"] >= base_max:
            rest.setdefault(round(r["T"], 3), []).append(r)
    out = [("base temperature", base)] if len({round(r["B0"]) for r in base}) > 1 else []
    out += [(t_label(T), g) for T, g in sorted(rest.items()) if len({round(r["B0"]) for r in g}) > 1]
    return out


def plot_lambda_field(runs, fits, cfg, path):
    """Fitted relaxation rate lambda of every sample line against the applied field B0: one panel per temperature
    measured at more than one field (base temperature first), one colour per line, shared y axis. Where a field
    has several runs at one temperature (repeats), the coldest is filled and joined by the line, the others open."""
    groups = t_groups(runs, cfg["BASE_T_MAX"])
    if not groups:
        print("lambda: no temperature measured at more than one field")
        return
    fig, axs = plt.subplots(1, len(groups), figsize=(1.0 + 5.2 * len(groups), 4.8), sharey=True, squeeze=False,
                            layout="constrained")
    B0max = max(r["B0"] for r in runs) / 1e4
    nlines, repeats = 0, False
    for ax, (label, group) in zip(axs[0], groups):
        main = {}                                              # B0 -> coldest run at that field
        for r in sorted(group, key=lambda r: r["T"]):
            main.setdefault(round(r["B0"]), r)
        for k in range(max(len(sample(fits[r["run"]])) for r in group)):
            nlines = max(nlines, k + 1)
            pts = sorted([(r, fits[r["run"]], sample(fits[r["run"]])[k]) for r in main.values()
                          if len(sample(fits[r["run"]])) > k], key=lambda p: p[0]["B0"])
            ax.errorbar([r["B0"] / 1e4 for r, _, _ in pts], [f["lam"][i] for _, f, i in pts],
                        [f["dlam"][i] for _, f, i in pts], fmt="o-", color=color(k), ms=7, capsize=3, lw=1.4)
            rep = [(r, fits[r["run"]], sample(fits[r["run"]])[k]) for r in group
                   if r is not main[round(r["B0"])] and len(sample(fits[r["run"]])) > k]
            if rep:
                repeats = True
                ax.errorbar([r["B0"] / 1e4 for r, _, _ in rep], [f["lam"][i] for _, f, i in rep],
                            [f["dlam"][i] for _, f, i in rep], fmt="o", mfc="w", mec=color(k), ecolor=color(k),
                            ms=7, capsize=3, mew=1.4)
        lines = [f"{B / 1e4:g} T: {t_label(r['T'])} (run {r['run']})" for B, r in sorted(main.items())]
        ax.text(0.03, 0.97, "\n".join(lines), transform=ax.transAxes, va="top", fontsize=7.5, family="monospace")
        ax.set(title=label, xlabel=r"$B_0$ (T)", xlim=(0, 1.05 * B0max))
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.25, lw=0.5)
    axs[0, 0].set_ylabel(r"$\lambda$ (µs$^{-1}$)")
    handles = [Line2D([], [], color=color(k), marker="o", lw=1.4, label=f"line {k + 1}") for k in range(nlines)]
    if repeats:
        handles.append(Line2D([], [], color="0.35", marker="o", mfc="w", ls="none", ms=7,
                              label="repeat run at the same field and temperature"))
    fig.legend(handles=handles, loc="outside lower center", ncol=len(handles), frameon=False, fontsize=8.5)
    fig.suptitle("Fitted relaxation rate of each sample line against field (time-domain fits; "
                 r"line half width in field = $\lambda / \gamma_\mu$)", fontsize=9)
    save(fig, path)


def plot_field(runs, fits, cfg, path):
    """Base temperature against B0: shift B_i - B_ref (mT), K, lambda, fraction and phase offset of every line."""
    ref = cfg["SHIFT_REF"]
    base = [group[0] for _, group in by_field(runs)]
    fig, axs = plt.subplots(2, 3, figsize=(15, 8.2), layout="constrained")
    axD, axK, axL, axF, axP, axN = axs.flat
    axN.axis("off")
    for k in range(max(len(sample(fits[r["run"]])) for r in base)):
        pts = [(r, fits[r["run"]], sample(fits[r["run"]])[k]) for r in base if len(sample(fits[r["run"]])) > k]
        x = np.array([r["B0"] / 1e4 for r, _, _ in pts])
        Br = np.array([bref(r, f, ref) for r, f, _ in pts])
        B, dB = np.array([f["B"][i] for _, f, i in pts]), np.array([f["dB"][i] for _, f, i in pts])
        kw = dict(fmt="o-", color=color(k), ms=7, capsize=3, lw=1.4, label=f"line {k + 1}")
        axD.errorbar(x, (B - Br) / 10, dB / 10, **kw)
        axK.errorbar(x, 100 * (B / Br - 1), 100 * dB / Br, **kw)
        axL.errorbar(x, [f["lam"][i] for _, f, i in pts], [f["dlam"][i] for _, f, i in pts], **kw)
        axF.errorbar(x, [f["frac"][i] for _, f, i in pts], [f["dfrac"][i] for _, f, i in pts], **kw)
        axP.errorbar(x, [np.degrees(f["psi"][i]) for _, f, i in pts], [np.degrees(f["dpsi"][i]) for _, f, i in pts],
                     **kw)
    axF.plot([r["B0"] / 1e4 for r in base],
             [sum(fits[r["run"]]["frac"][i] for i, role in enumerate(fits[r["run"]]["role"]) if role in ("Ag", "bkg"))
              for r in base], "s-", color="k", ms=6, lw=1.2, label="Ag + background")
    axD.set(ylabel=(r"$B_i - B_{\rm Ag}$" if ref == "Ag" else r"$B_i - B_0$") + " (mT)", title="shift")
    axK.set(ylabel=(r"$K = (B_i - B_{\rm Ag})/B_{\rm Ag}$" if ref == "Ag" else r"$(B_i - B_0)/B_0$") + " (%)",
            title="relative shift")
    axL.set(ylabel=r"$\lambda$ (µs$^{-1}$)", title="relaxation rate (line width)")
    axF.set(ylabel="fraction of the signal", title="fraction")
    axP.set(ylabel=r"phase offset from Ag, $\psi$ (deg)", title="line phase relative to Ag")
    for ax in (axD, axK, axL, axF, axP):
        ax.set_xlabel(r"$B_0$ (T)")
        ax.grid(alpha=0.25, lw=0.5)
    axD.legend(fontsize=8, frameon=False)
    axF.legend(fontsize=8, frameon=False)
    axN.text(0, 0.9, "base temperatures:\n" + "\n".join(f"  {r['B0'] / 1e4:g} T: {r['T'] * 1e3:.1f} mK (run {r['run']})"
                                                      for r in base), va="top", fontsize=9, family="monospace")
    fig.suptitle("Field dependence at base temperature (time-domain fits)", fontsize=10)
    save(fig, path)


# ------------------------------------------------------------------------------------------------------------ peaks
def _marks(ax, x, y_fit, y_model, y_data, dy, mk, c):
    """One peak of one run: dash = fitted centre, open = the fit's spectrum read, filled + error bar = the data read."""
    ax.plot(x, y_fit, "_", ms=11, mew=2.0, color=c, zorder=2)
    ax.plot(x, y_model, mk, ms=8.5, mfc="w", mec=c, mew=1.5, zorder=3)
    ax.errorbar(x, y_data, dy, fmt=mk, ms=6, color=c, mec="0.15", mew=0.5, elinewidth=1.2, capsize=2.5, zorder=4)


def plot_peaks(runs, fits, peaks, cfg, win, path):
    """Peaks read from the power spectra against B0, every run: colour = temperature, runs at one field side by side
    (coldest left). Top: the sample peaks' shift from B/B_ref = 1, marker shape = peak (lowest field first); shaded =
    FWHM (half the peak's maximum power); grey = the Ag peak's FWHM, i.e. the FFT resolution, part of every FWHM.
    Middle: each sample peak's shift divided by its value at the lowest field (lowest temperature there), so both
    peaks start at 1 and their field dependence compares directly; each mark divided by its own reference value;
    lines join the lowest temperature at each field.
    Bottom (zoomed, log scale when every value is positive): the Ag peak's shift from the header field B0, labelled
    with the offset in mT. All: filled = read from the data, error bar = spread of the same reading over simulations
    of the fit with the data's noise; open = the fit's spectrum read the same way; dash = fitted centre. Readings and
    centres differ where lines overlap: in |FFT| and its square, overlapping lines interfere and pull the maxima."""
    ref = cfg["SHIFT_REF"]
    groups = by_field(runs)
    cmap = ListedColormap(plt.get_cmap("plasma")(np.linspace(0.0, 0.78, 256)))     # as the overlays: no pale end
    norm = Normalize(0.0, max(r["T"] for r in runs))
    B0s = [B0 / 1e4 for B0, _ in groups]
    dodge = 0.025 * ((max(B0s) - min(B0s)) or 1.0)                                  # T between runs at one field
    fig, (axL, axR, axA) = plt.subplots(3, 1, figsize=(10.5, 13.5), sharex=True, layout="constrained",
                                        gridspec_kw={"height_ratios": [2.3, 1.5, 1]})
    pct = lambda B, Br: 100 * (B / Br - 1)                                          # noqa: E731
    r0 = groups[0][1][0]                          # reference: lowest field, lowest temperature
    f0, p0 = fits[r0["run"]], peaks[r0["run"]]
    Br0 = bref(r0, f0, ref)
    e0 = np.nanstd(p0["sim"][:, :, 0], axis=0)
    K0 = [(pct(p0["data"][k + 1, 0], Br0), 100 * e0[k + 1] / Br0, pct(p0["model"][k + 1, 0], Br0), pct(f0["B"][i], Br0))
          for k, i in enumerate(p0["lines"])]                                       # data, its error, model, fit
    npk, nsim, ys, ags, rs, joins = 0, 0, [], {}, [], {}
    for B0, group in groups:
        for j, run in enumerate(group):
            fit, pk = fits[run["run"]], peaks[run["run"]]
            Br = bref(run, fit, ref)
            x = B0 / 1e4 + (j - (len(group) - 1) / 2) * dodge
            band = [x - 0.42 * dodge, x + 0.42 * dodge]
            c = cmap(norm(run["T"]))
            err = np.nanstd(pk["sim"][:, :, 0], axis=0)
            ag = pk["data"][0]
            axL.fill_between(band, pct(ag[1], Br), pct(ag[2], Br), color="0.5", alpha=0.3, lw=0, zorder=1)
            ys += [pct(ag[1], Br), pct(ag[2], Br)]
            for k, i in enumerate(pk["lines"]):
                p = pk["data"][k + 1]
                axL.fill_between(band, pct(p[1], Br), pct(p[2], Br), color=c, alpha=0.22, lw=0, zorder=1)
                _marks(axL, x, pct(fit["B"][i], Br), pct(pk["model"][k + 1, 0], Br), pct(p[0], Br),
                       100 * err[k + 1] / Br, PEAK_MARKS[k % len(PEAK_MARKS)], c)
                ys += [pct(p[1], Br), pct(p[2], Br)]
                if k < len(K0):                   # relative to the reference run's value of the same mark
                    Kd, dK = pct(p[0], Br), 100 * err[k + 1] / Br
                    r = Kd / K0[k][0]
                    dr = 0.0 if run is r0 else abs(r) * np.hypot(dK / Kd, K0[k][1] / K0[k][0])
                    rm, rf = pct(pk["model"][k + 1, 0], Br) / K0[k][2], pct(fit["B"][i], Br) / K0[k][3]
                    _marks(axR, x, rf, rm, r, dr, PEAK_MARKS[k % len(PEAK_MARKS)], c)
                    rs += [r - dr, r + dr, rm, rf]
                    if j == 0:
                        joins.setdefault(k, []).append((x, r))
            ya = (pct(fit["B"][0], run["B0"]), pct(pk["model"][0, 0], run["B0"]), pct(ag[0], run["B0"]),
                  100 * err[0] / run["B0"])
            _marks(axA, x, *ya, AG_MARK, c)
            ags.setdefault(B0, []).append((min(ya[0], ya[1], ya[2] - ya[3]), max(ya[0], ya[1], ya[2] + ya[3]),
                                           (ag[0] - run["B0"]) / 10, (fit["B"][0] - run["B0"]) / 10))
            npk, nsim = max(npk, len(pk["lines"])), len(pk["sim"])
    grey = "0.35"
    names = {0: " (lower field)", 1: " (higher field)"} if npk == 2 else {}
    handles = [Line2D([], [], marker=PEAK_MARKS[k % len(PEAK_MARKS)], color=grey, ls="none", ms=6,
                      label=f"peak {k + 1}{names.get(k, '')}") for k in range(npk)]
    handles += [Line2D([], [], marker=AG_MARK, color=grey, ls="none", ms=6, label="Ag peak (bottom panel)"),
                Line2D([], [], marker="o", color=grey, mec="0.15", mew=0.5, ls="none", ms=6,
                       label=f"filled: read from the data (error bar: spread over {nsim} noise simulations)"),
                Line2D([], [], marker="o", mfc="w", mec=grey, mew=1.5, ls="none", ms=8.5,
                       label="open: the fit's spectrum, read the same way"),
                Line2D([], [], marker="_", color=grey, ls="none", ms=11, mew=2.0, label="dash: fitted centre"),
                Patch(color=cmap(0.5), alpha=0.22, lw=0, label="shaded: FWHM (half the peak's maximum power)"),
                Patch(color="0.5", alpha=0.3, lw=0, label="grey: FWHM of the Ag peak = the FFT resolution")]
    axL.legend(handles=handles, fontsize=8, frameon=False, loc="upper right")
    fig.colorbar(ScalarMappable(norm, cmap), ax=[axL, axR, axA], pad=0.01, shrink=0.9, label="T (K)")
    styles = ["-", "--", ":", "-."]
    for k, pts in joins.items():
        axR.plot(*zip(*pts), ls=styles[k % len(styles)], color="0.5", lw=1.0, zorder=1)
    axR.axhline(1.0, color="0.6", lw=0.8, zorder=0)
    axR.set_ylim(np.nanmin(rs) - 0.05, max(np.nanmax(rs), 1.0) + 0.08)
    B1 = f"{groups[0][0] / 1e4:g} T"
    axR.set(ylabel=f"shift / shift at {B1}")
    axR.set_title(f"sample peaks: shift relative to its {B1} value ({t_label(r0['T'])}, run {r0['run']}); each mark "
                  f"divided by its own {B1} value", fontsize=9.5)
    axR.legend(handles=[Line2D([], [], ls=styles[k % len(styles)], color="0.5", lw=1.0,
                               label=f"peak {k + 1}, lowest temperature at each field") for k in sorted(joins)],
               fontsize=8, frameon=False, loc="upper right")
    axL.set_xticks(B0s, [f"{b:g}" for b in B0s])
    rlab = r"B/B_{\rm Ag}" if ref == "Ag" else r"B/B_0"
    axL.set(xlim=(min(B0s) - 0.6, max(B0s) + 0.6), ylim=(min(ys) - 0.3, 1.04 * max(ys)), ylabel=f"${rlab} - 1$ (%)")
    axL.set_title(f"sample peaks: shift from ${rlab} = 1$ and FWHM", fontsize=9.5)
    lo_a, hi_a = min(p[0] for pts in ags.values() for p in pts), max(p[1] for pts in ags.values() for p in pts)
    log = lo_a > 0
    if log:                                       # the offsets span a decade: log scale shows them all
        axA.set_yscale("log")
        axA.set_ylim(lo_a / 1.6, hi_a * 3.0)
        ticks = [v for v in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0)
                 if axA.get_ylim()[0] <= v <= axA.get_ylim()[1]]
        axA.set_yticks(ticks, [f"{v:g}" for v in ticks])
        axA.yaxis.set_minor_formatter(NullFormatter())
    else:
        axA.axhline(0.0, color="0.6", lw=0.8)
        span = hi_a - min(lo_a, 0.0)
        axA.set_ylim(min(lo_a, 0.0) - 0.1 * span, hi_a + 0.45 * span)
    for B0, pts in ags.items():                   # offset in mT at the lowest temperature: read (fitted centre)
        axA.annotate(f"{pts[0][2]:+.2f} mT\n(fit {pts[0][3]:+.2f})", (B0 / 1e4, max(p[1] for p in pts)),
                     xytext=(0, 7), textcoords="offset points", ha="center", va="bottom", fontsize=8, color="0.25")
    axA.set(ylabel=r"$B_{\rm Ag}/B_0 - 1$ (%)", xlabel=r"$B_0$ (T)")
    axA.set_title(r"Ag peak: shift from the applied (header) field $B_0$, zoomed" + (", log scale" if log else "")
                  + "; labels: offset $B_{\\rm Ag} - B_0$ read from the spectrum (fitted centre)", fontsize=9.5)
    for ax in (axL, axR, axA):
        ax.grid(alpha=0.25, lw=0.5)
    fig.suptitle("Peaks read from the power spectra (raw data, nothing subtracted) against field: every run, "
                 f"side by side in temperature order\n{win_text(win)}", fontsize=9)
    save(fig, path)


# --------------------------------------------------------------------------------------------------------- shift fit
def plot_shift_fit(runs, lin, cfg, path):
    """Read shift of each sample peak against the true field (the fitted Ag line), every run at its own field (the
    temperatures of one field on top of each other), colour = temperature, marker = peak; one straight line per peak
    through all its points (all temperatures alike, equal weights; lin from analyse.shift_lines). Bottom: residuals,
    shift - line. Error bars: spread of the reading over simulations of the fit with the data's noise."""
    ref = cfg["SHIFT_REF"]
    cmap = ListedColormap(plt.get_cmap("plasma")(np.linspace(0.0, 0.78, 256)))     # as plot_peaks
    norm = Normalize(0.0, max(r["T"] for r in runs))
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(10, 8), sharex=True, layout="constrained",
                                  gridspec_kw={"height_ratios": [2.6, 1]})
    lo, hi = min(L["B"].min() for L in lin), max(L["B"].max() for L in lin)
    xs = np.linspace(lo - 0.4, hi + 0.4, 50)
    styles = ["-", "--", ":", "-."]
    handles = []
    for k, L in enumerate(lin):
        mk, ls = PEAK_MARKS[k % len(PEAK_MARKS)], styles[k % len(styles)]
        for n in np.argsort(L["T"])[::-1]:        # warmest first: the lowest temperature ends on top
            c = cmap(norm(L["T"][n]))
            for a_, y in ((ax, L["K"][n]), (axr, L["res"][n])):
                a_.errorbar(L["B"][n], y, L["dK"][n], fmt=mk, ms=7, color=c, mec="0.15", mew=0.6, elinewidth=1.2,
                            capsize=2.5, zorder=3)
        ax.plot(xs, L["a"] + L["b"] * xs, ls=ls, color="0.15", lw=1.4, zorder=2)
        sign = "-" if L["b"] < 0 else "+"
        handles.append(Line2D([], [], marker=mk, ls=ls, color="0.15", mfc="0.5", mec="0.15", ms=7, lw=1.4,
                              label=f"peak {k + 1}: shift = ({L['a']:.2f} ± {L['da']:.2f})% {sign} "
                                    f"({abs(L['b']):.3f} ± {L['db']:.3f})%/T × B;   rms deviation {L['rms']:.2f}%"))
    ax.legend(handles=handles, fontsize=8.5, frameon=False, loc="upper right")
    fig.colorbar(ScalarMappable(norm, cmap), ax=[ax, axr], pad=0.01, shrink=0.9, label="T (K)")
    rlab = r"B/B_{\rm Ag}" if ref == "Ag" else r"B/B_0"
    ax.set(xlim=(lo - 0.6, hi + 0.6), ylim=(0.0, 1.12 * max(np.max(L["K"] + L["dK"]) for L in lin)),
           ylabel=f"${rlab} - 1$ (%)")
    ax.set_title("shift of each peak read from the power spectra, every temperature at its own field (colour = T)\n"
                 "each line fitted to all temperatures with equal weights; error bars: noise spread of the reading",
                 fontsize=9.5)
    axr.axhline(0.0, color="0.4", lw=0.9, zorder=1)
    axr.set(ylabel="shift - line (%)", xlabel=r"$B$ (T): the true field at the sample (fitted Ag line)")
    axr.set_title("residuals", fontsize=9.5)
    for a_ in (ax, axr):
        a_.grid(alpha=0.25, lw=0.5)
    fig.suptitle("Peak shift against the true field: one straight-line fit per peak", fontsize=10.5)
    save(fig, path)


# ------------------------------------------------------------------------------------------------------------ widths
def plot_widths(runs, fits, peaks, cfg, win, path, per_B0=False):
    """Width change: FWHM of every sample peak read from the power spectra (half the peak's maximum power) against
    B0, every run: colour = temperature, runs at one field side by side (coldest left); marker shape = peak.
    Top: FWHM in mT; grey hexagons = the Ag peak's FWHM, i.e. the FFT resolution, which broadens every peak.
    Bottom: each FWHM divided by its value at the lowest field (lowest temperature there); lines join the lowest
    temperature at each field. Filled = measured on the data, error bar = spread over simulations of the fit with the
    data's noise; open = the fit's spectrum measured the same way; dash = the fitted line width lambda / (pi gamma)
    (Lorentzian, without the FFT broadening).
    per_B0: every width (and its error) divided by the applied field B0 of its run, in G/T; the bottom panel is
    then (FWHM / B0) / (FWHM / B0 at the lowest field) = (FWHM / FWHM at the lowest field) x lowest field / B0."""
    groups = by_field(runs)
    cmap = ListedColormap(plt.get_cmap("plasma")(np.linspace(0.0, 0.78, 256)))     # as plot_peaks
    norm = Normalize(0.0, max(r["T"] for r in runs))
    B0s = [B0 / 1e4 for B0, _ in groups]
    dodge = 0.025 * ((max(B0s) - min(B0s)) or 1.0)
    fig, (axW, axR) = plt.subplots(2, 1, figsize=(10.5, 10), sharex=True, layout="constrained",
                                   gridspec_kw={"height_ratios": [1.6, 1]})
    fw = lambda row: (row[2] - row[1]) / 10                                         # noqa: E731  FWHM, mT
    spread = lambda pk: np.nanstd(pk["sim"][:, :, 2] - pk["sim"][:, :, 1], axis=0) / 10   # noqa: E731
    scale = lambda run: 1e5 / run["B0"] if per_B0 else 1.0     # noqa: E731  mT -> G per T of B0 (B0 in G), or 1
    r0 = groups[0][1][0]                          # reference: lowest field, lowest temperature
    f0, p0, q0 = fits[r0["run"]], peaks[r0["run"]], scale(r0)
    s0 = q0 * spread(p0)
    W0 = [(q0 * fw(p0["data"][k + 1]), s0[k + 1], q0 * fw(p0["model"][k + 1]), q0 * 2 * hwhm_mT(f0["lam"][i]))
          for k, i in enumerate(p0["lines"])]                                       # data, its error, model, fit
    npk, nsim, ys, rs, joins = 0, 0, [], [], {}
    for B0, group in groups:
        for j, run in enumerate(group):
            fit, pk, q = fits[run["run"]], peaks[run["run"]], scale(run)
            x = B0 / 1e4 + (j - (len(group) - 1) / 2) * dodge
            c = cmap(norm(run["T"]))
            sw = q * spread(pk)
            wag = q * fw(pk["data"][0])
            axW.errorbar(x, wag, sw[0], fmt=AG_MARK, ms=6, color="0.55", mec="0.3", mew=0.5,
                         elinewidth=1.0, capsize=2, zorder=3)
            ys.append(wag)
            for k, i in enumerate(pk["lines"]):
                mk = PEAK_MARKS[k % len(PEAK_MARKS)]
                w, dw = q * fw(pk["data"][k + 1]), sw[k + 1]
                wm, wf = q * fw(pk["model"][k + 1]), q * 2 * hwhm_mT(fit["lam"][i])
                _marks(axW, x, wf, wm, w, dw, mk, c)
                ys += [w + dw, wm, wf]
                if k < len(W0):                   # relative to the reference run's value of the same mark
                    r = w / W0[k][0]
                    dr = 0.0 if run is r0 else abs(r) * np.hypot(dw / w, W0[k][1] / W0[k][0])
                    rm, rf = wm / W0[k][2], wf / W0[k][3]
                    _marks(axR, x, rf, rm, r, dr, mk, c)
                    rs += [r - dr, r + dr, rm, rf]
                    if j == 0:
                        joins.setdefault(k, []).append((x, r))
            npk, nsim = max(npk, len(pk["lines"])), len(pk["sim"])
    grey = "0.35"
    names = {0: " (lower field)", 1: " (higher field)"} if npk == 2 else {}
    handles = [Line2D([], [], marker=PEAK_MARKS[k % len(PEAK_MARKS)], color=grey, ls="none", ms=6,
                      label=f"peak {k + 1}{names.get(k, '')}") for k in range(npk)]
    handles += [Line2D([], [], marker=AG_MARK, color="0.55", mec="0.3", mew=0.5, ls="none", ms=6,
                       label="Ag peak FWHM = the FFT resolution (top panel)"),
                Line2D([], [], marker="o", color=grey, mec="0.15", mew=0.5, ls="none", ms=6,
                       label=f"filled: measured on the data (error bar: spread over {nsim} noise simulations)"),
                Line2D([], [], marker="o", mfc="w", mec=grey, mew=1.5, ls="none", ms=8.5,
                       label="open: the fit's spectrum, measured the same way"),
                Line2D([], [], marker="_", color=grey, ls="none", ms=11, mew=2.0,
                       label=r"dash: fitted line width $\lambda/\pi\gamma_\mu$ (Lorentzian, no FFT broadening)")]
    fig.legend(handles=handles, loc="outside lower center", ncol=3, frameon=False, fontsize=8)
    fig.colorbar(ScalarMappable(norm, cmap), ax=[axW, axR], pad=0.01, shrink=0.9, label="T (K)")
    axW.set_xticks(B0s, [f"{b:g}" for b in B0s])
    axW.set(xlim=(min(B0s) - 0.6, max(B0s) + 0.6), ylim=(0.0, 1.08 * np.nanmax(ys)),
            ylabel=r"FWHM / $B_0$ (G/T)" if per_B0 else "FWHM (mT)")
    axW.set_title("FWHM of each peak (half its maximum power)"
                  + (r", divided by the applied field $B_0$ of its run" if per_B0 else ""), fontsize=9.5)
    styles = ["-", "--", ":", "-."]
    for k, pts in joins.items():
        axR.plot(*zip(*pts), ls=styles[k % len(styles)], color="0.5", lw=1.0, zorder=1)
    axR.axhline(1.0, color="0.6", lw=0.8, zorder=0)
    B1 = f"{groups[0][0] / 1e4:g} T"
    ref = f"({t_label(r0['T'])}, run {r0['run']})"
    if per_B0:
        axR.set_ylim(0.0, max(np.nanmax(rs), 1.0) * 1.08)
        axR.set(ylabel=f"(FWHM/$B_0$) / (FWHM/$B_0$ at {B1})", xlabel=r"$B_0$ (T)")
        axR.set_title(f"FWHM/$B_0$ relative to its {B1} value {ref}, i.e. (FWHM / FWHM at {B1}) × {B1} / $B_0$; "
                      f"each mark divided by its own {B1} value", fontsize=9.5)
    else:
        axR.set_ylim(min(np.nanmin(rs), 1.0) - 0.15, np.nanmax(rs) * 1.08)
        axR.set(ylabel=f"FWHM / FWHM at {B1}", xlabel=r"$B_0$ (T)")
        axR.set_title(f"FWHM relative to its {B1} value {ref}; each mark divided by its own {B1} value", fontsize=9.5)
    axR.legend(handles=[Line2D([], [], ls=styles[k % len(styles)], color="0.5", lw=1.0,
                               label=f"peak {k + 1}, lowest temperature at each field") for k in sorted(joins)],
               fontsize=8, frameon=False, loc="upper right" if per_B0 else "upper left")
    for ax in (axW, axR):
        ax.grid(alpha=0.25, lw=0.5)
    if per_B0:
        title = ("Width change scaled by $B_0$: FWHM / $B_0$ of the peaks read from the power spectra (raw data, "
                 f"nothing subtracted)\nagainst field, every run side by side in temperature order;  {win_text(win)}")
    else:
        title = ("Width change: FWHM of the peaks read from the power spectra (raw data, nothing subtracted) against "
                 f"field, every run side by side in temperature order\n{win_text(win)}")
    fig.suptitle(title, fontsize=9)
    save(fig, path)
