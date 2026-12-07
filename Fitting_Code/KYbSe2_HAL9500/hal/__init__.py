"""KYbSe2 HAL-9500 muSR analysis package (run analyse.py; settings are at its top).

    io       read MusrRoot files: decay histograms and the run header (run, T, B0, resolution, t0)
    reduce   single-histogram asymmetry a(t) of every detector
    model    global time-domain fit, number of lines by BIC, Ag/background fixed per field
    spectra  power, |FFT| and phase-corrected real FFT for display; window, apodisation and padding from the fits;
             peak positions read from the power spectrum
    figures  overlays, field-scaled spectra, peak shifts, maps against B0 and T, stacks, component breakdown,
             trends against T and B0
"""
GAMMA_MU = 135.538817        # muon gyromagnetic ratio, MHz/T
GAMMA_G = GAMMA_MU * 1e-4    # MHz/G
TAU_MU = 2.1969811           # muon lifetime, us
AG_ZONE = 0.004              # any component within this * B0 of the Ag line is Ag-like background (holder,
                             # stray field); the KYbSe2 sample lines are >= 1% away (lower it if they come closer)


def by_field(runs):
    """[(B0 in G, [runs at that field, lowest temperature first])], lowest field first."""
    fields = sorted({round(r["B0"]) for r in runs})
    return [(B, sorted([r for r in runs if round(r["B0"]) == B], key=lambda r: r["T"])) for B in fields]
