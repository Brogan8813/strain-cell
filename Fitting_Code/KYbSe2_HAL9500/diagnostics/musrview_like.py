"""Scratch: reproduce musrview's averaged single-histo Fourier recipe from the .msr settings."""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, r"C:\Users\TBrogan\strain-cell\Fitting_Code"); import plot_musr as pm
D = r"C:\Users\TBrogan\strain-cell\Fitting_Code"
MEDIUM = [1.0, -1.831292, 0.983734]          # musrfit polynomial apodisation in (i/N)^(2j)
def spectrum(h, t0, res, pack, tmin, tmax, apod):
    t, a, ok = pm.single_hist(h, t0, res, pack, True, tmin, tmax)
    m = (t >= tmin) & (t <= tmax); y = a[m] - a[m].mean()          # dc-corrected
    if apod: x = np.arange(len(y)) / len(y); y = y * sum(c * x**(2*j) for j, c in enumerate(apod))
    dt = t[1] - t[0]; F = np.fft.rfft(y, 2**16) * dt               # fourier_power 16
    return np.fft.rfftfreq(2**16, dt) / pm.GAMMA_G, np.abs(F)**2    # POWER
fig, axs = plt.subplots(1, 2, figsize=(13, 4.5))
for ax, (apod, title) in zip(axs, [(MEDIUM, "musrview recipe: 0.001-0.5 us, pack 2, MEDIUM, power avg"),
                                   (None, "same, no apodisation")]):
    for r, c in zip([1766, 1767, 1768, 1769], plt.cm.plasma(np.linspace(0, .85, 4))):
        hists, h, _ = pm.load_run(rf"{D}\deltat_tdc_hifi_2026_{r}.root", r"hDecay(\d+)$")
        P = [spectrum(hists[d], h["t0"][d], h["res"], 2, 0.001, 0.5, apod) for d in range(2, 10)]
        B = P[0][0]; avg = np.mean([p[1] for p in P], 0); w = (B > 58000) & (B < 75000)
        ax.plot(B[w], avg[w], color=c, lw=1, label=f"T = {h['T']:g} K ({r})")
    ax.set(xlabel="Field (G)", ylabel="Power (arb.)", title=title); ax.legend(fontsize=8, frameon=False)
    ax.title.set_fontsize(9)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150)
