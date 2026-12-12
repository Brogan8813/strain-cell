"""Quick-look figure (RRF asymmetry, FFT vs B - B0, residuals, fit table) and trend plots K(T), rate(T), f(T)."""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
FIT = SERIES[0]
FIELD_RAMP = ["#84b9f3", "#519ced", "#2370cd", "#1757ac", "#0e3d7e"]     # sequential blue, light -> dark

plt.rcParams.update({
    "font.family": ["Segoe UI", "DejaVu Sans", "sans-serif"], "font.size": 9,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK, "axes.titlesize": 10,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "lines.linewidth": 1.5,
})


def _rebin(t, y, s, n):
    """Average n consecutive points (display only)."""
    m = len(t) // n * n
    if n <= 1:
        return t[:m], y[:m], s[:m]
    return (t[:m].reshape(-1, n).mean(1), y[:m].reshape(-1, n).mean(1),
            np.sqrt((s[:m].reshape(-1, n) ** 2).sum(1)) / n)


def comp_color(i):
    return SERIES[i % len(SERIES)]


def quicklook_figure(an, out_png, fft_cfg, t_zoom_us=0.3, display_ns=(2.0, 20.0)):
    """One PNG: RRF Re/Im early and full range, FFT (Re, phase corrected) vs B - B0, residuals, parameters."""
    d, r, model = an.data, an.result, an.model
    p = [r.values[n] for n in model.names]
    t_fine = np.linspace(d.t[0], d.t[-1], 4000)
    img_fine = None if d.image is None else np.interp(t_fine, d.t, d.image.real) + 1j * np.interp(t_fine, d.t, d.image.imag)
    zf = model(p, t_fine, d.nu_rrf, d.n_pack, d.bin_us, img_fine)
    zm = model(p, d.t, d.nu_rrf, d.n_pack, d.bin_us, d.image)
    rot = np.exp(-1j * np.deg2rad(r.values["phi"]))          # show the signal with the fitted phase removed

    fig = plt.figure(figsize=(13, 8.2), layout="constrained")
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 0.55], width_ratios=[1, 1, 0.62])
    ax_e = fig.add_subplot(gs[0, 0])
    ax_l = fig.add_subplot(gs[1, 0])
    ax_f = fig.add_subplot(gs[0:2, 1])
    ax_r = fig.add_subplot(gs[2, 0:2])
    ax_t = fig.add_subplot(gs[:, 2])

    for ax, tmax, bin_ns in ((ax_e, t_zoom_us, display_ns[0]), (ax_l, d.t[-1], display_ns[1])):
        nb = max(1, int(round(bin_ns / (d.pack_us * 1e3))))
        sel_f = t_fine <= tmax
        for part, off, lab in ((np.real, 0.0, "Re"), (np.imag, 0.0, "Im")):
            s = d.s_re if part is np.real else d.s_im
            tt, yy, ss = _rebin(d.t, part(d.z * rot), s, nb)
            k = tt <= tmax
            mk = "o" if part is np.real else "s"
            ax.errorbar(tt[k], yy[k], ss[k], fmt=mk, ms=2.2, lw=0.6, color=INK if part is np.real else INK2,
                        mfc="none" if part is np.imag else INK, label=f"{lab} data")
            ax.plot(t_fine[sel_f], part(zf * rot)[sel_f], color=FIT if part is np.real else SERIES[1],
                    lw=1.3, label=f"{lab} fit")
        ax.set_xlim(0, tmax)
        ax.set_ylabel("RRF asymmetry")
        ax.set_title(f"RRF {d.nu_rrf:.4f} MHz, 0-{tmax:.2f} us, shown {nb * d.pack_us * 1e3:.0f} ns bins",
                     loc="left")
    ax_l.set_xlabel("t (us)")
    ax_e.legend(ncol=4, fontsize=8, loc="upper right")

    # FFT
    sp, sf = an.spec, an.spec_fit
    lo, hi = sorted(fft_cfg["range_mT"])
    k = (sp.dB_mT >= lo) & (sp.dB_mT <= hi)
    ax_f.plot(sp.dB_mT[k], sp.re[k], color=INK, lw=1.0, label="data, Re (phase corrected)")
    ax_f.plot(sf.dB_mT[k], sf.re[k], color=FIT, lw=1.5, label="fit, same transform")
    ax_f.plot(sp.dB_mT[k], sp.mag[k], color=INK2, lw=0.8, ls=":", label="data |F|")
    ytop = max(sp.re[k].max(), sp.mag[k].max())
    for i, n in enumerate(model.comp_names()):
        x = r.derived[f"dB_{n}"][0]
        if lo <= x <= hi:
            ax_f.axvline(x, color=comp_color(i + 1) if n != model.ref else INK, lw=1.2,
                         ls="--" if n == model.ref else "-", zorder=0)
            lab = f"{n}  {x:+.2f} mT" + ("" if n == model.ref else f"\nK = {r.values[f'K_{n}']:+.0f} ppm")
            ax_f.annotate(lab, (x, ytop), xytext=(3, -2 - 26 * i), textcoords="offset points", fontsize=8,
                          color=INK, va="top")
    ax_f.axhline(0, color=AXIS, lw=0.8)
    ax_f.set_xlim(lo, hi)
    ax_f.set_xlabel(f"B - B0 (mT),  B0 = {d.B0:.4f} T (header)")
    ax_f.set_ylabel("Fourier amplitude")
    ax_f.set_title(f"FFT, apodization {fft_cfg['apodization']}, Ag dashed", loc="left")
    ax_f.legend(loc="center right", fontsize=8)

    # residuals
    nb = max(1, int(round(display_ns[1] / (d.pack_us * 1e3))))
    for part, s, col, lab in ((np.real, d.s_re, INK, "Re"), (np.imag, d.s_im, INK2, "Im")):
        tt, rr, ss = _rebin(d.t, part((d.z - zm) * rot), s, nb)
        ax_r.plot(tt, rr / ss, ".", ms=2.5, color=col, label=lab)
    ax_r.axhline(0, color=AXIS, lw=0.8)
    ax_r.set_xlabel("t (us)")
    ax_r.set_ylabel("residual / sigma")
    ax_r.set_xlim(0, d.t[-1])
    ax_r.legend(ncol=2, fontsize=8, loc="upper right")

    # parameter table
    ax_t.axis("off")
    lines = [f"run {d.run}", d.title, f"T = {fmt_T(d.T)}   B0 = {d.B0:.4f} T", "",
             f"phases: {d.phase_source}", f"chi2/ndf = {r.chi2:.0f}/{r.ndf:.0f} = {r.chi2_red:.3f}",
             f"fit valid: {r.valid}   ({r.seconds:.1f} s)", ""]
    for n in model.names:
        v, e = r.values[n], r.errors[n]
        tag = "  (fixed)" if n in r.fixed else ("  AT LIMIT" if n in r.at_limit else "")
        if n.startswith("dphi_") and n in r.fixed and v == 0:
            continue
        lines.append(f"{n:12s} {fmt_ve(v, e)}{tag}")
    lines.append("")
    for n in model.comp_names():
        nu, nue = r.derived[f"nu_{n}"]
        lines.append(f"nu_{n:9s} {fmt_ve(nu, nue)} MHz")
        lines.append(f"B_{n:10s} {fmt_ve(r.derived[f'B_{n}'][0], r.derived[f'B_{n}'][1])} T")
        lines.append(f"f_{n:10s} {fmt_ve(*r.derived[f'f_{n}'])}")
    ax_t.text(0, 1, "\n".join(lines), va="top", ha="left", family="monospace", fontsize=8, color=INK,
              transform=ax_t.transAxes)
    fig.suptitle(f"HAL-9500 run {d.run}: {d.title}", x=0.01, ha="left", color=INK, fontsize=12)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=110)
    plt.close(fig)
    return out_png


def fmt_T(T):
    if T is None:
        return "?"
    return f"{T * 1e3:.1f} mK" if T < 0.1 else f"{T:.3f} K"


def fmt_ve(v, e):
    """value +- error with the error to 2 significant digits."""
    if not np.isfinite(e) or e <= 0:
        return f"{v:.6g}"
    dig = max(0, 1 - int(np.floor(np.log10(e))))
    return f"{v:.{dig}f} +- {e:.{dig}f}"


# ------------------------------------------------------------------------------------------- trends
def trend_plots(csv_path, out_png, ref="Ag"):
    """K(T), rate(T), fraction(T) per component, one colour per field (sequential: field is ordered)."""
    with open(csv_path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return None
    cols = rows[0].keys()
    comps = [c[2:] for c in cols if c.startswith("f_") and not c.endswith("_err")]
    sample = [c for c in comps if c != ref]
    rate_col = {c: next(k for k in cols if k in (f"lambda_{c}", f"sigma_{c}")) for c in comps}
    by_field = defaultdict(list)
    for r in rows:
        by_field[round(float(r["B0_T"]), 2)].append(r)
    fields = sorted(by_field)
    ramp = FIELD_RAMP if len(fields) > 1 else [FIELD_RAMP[2]]
    colors = {B: ramp[int(round(i * (len(ramp) - 1) / max(1, len(fields) - 1)))] for i, B in enumerate(fields)}

    panels = [(f"K_{c}", f"K {c} (ppm)") for c in sample]
    panels += [(rate_col[c], f"{rate_col[c].split('_')[0]} {c} (us$^{{-1}}$)") for c in comps]
    panels += [(f"f_{c}", f"fraction {c}") for c in comps]
    ncol = max(len(sample), len(comps))
    nrow = 3
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.0 * nrow), squeeze=False, layout="constrained")
    for ax in axes.flat:
        ax.set_visible(False)
    grid_pos = [(0, i) for i in range(len(sample))] + [(1, i) for i in range(len(comps))] + \
               [(2, i) for i in range(len(comps))]
    for (col, label), (i, j) in zip(panels, grid_pos):
        ax = axes[i, j]
        ax.set_visible(True)
        for B in fields:
            rs = sorted(by_field[B], key=lambda r: float(r["T_K"]))
            T = np.array([float(r["T_K"]) for r in rs])
            y = np.array([float(r[col]) for r in rs])
            e = np.array([float(r.get(col + "_err") or 0) for r in rs])
            ax.errorbar(T, y, e, fmt="-o", ms=5, lw=1.5, capsize=0, color=colors[B], mec="white", mew=1,
                        label=f"{B:g} T")
        ax.set_xscale("log")
        ax.set_xlabel("T (K)")
        ax.set_ylabel(label)
        if len(fields) > 1:
            ax.legend(fontsize=8, title="B0", title_fontsize=8)
    one = f", B0 = {fields[0]:g} T" if len(fields) == 1 else ""
    fig.suptitle(f"{Path(csv_path).name}: {len(rows)} runs{one}", x=0.01, ha="left", color=INK)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=110)
    plt.close(fig)
    return out_png
