#!/usr/bin/env python3
"""Fit an aperture scan to find the position and size of a beam.

Geometry: a circular aperture of radius R (default 4 mm = 8 mm diameter) is moved
along x at y = 0 across a symmetric 2D Gaussian beam centred at (xBeam, yBeam) with
sigma_x = sigma_y = sigma. The current measured behind the aperture at position x is

    I(x) = I0 * P(beam inside circle) + bkg,   offset d^2 = (x - xBeam)^2 + yBeam^2

P is evaluated exactly: P = noncentral chi^2 CDF(R^2/sigma^2; k=2, nc=d^2/sigma^2).

Fit parameters: xBeam, yBeam (>= 0; the sign of yBeam cannot be determined from an
x scan), sigma, I0 (total beam current) and a constant background bkg.
Use --I0 if the total beam current is known independently (e.g. Faraday cup without
aperture): that is what really pins down yBeam.

xBeam is reported both in scan coordinates and relative to the beam axis (--axis, mm).
In the code xBeam/yBeam are called xG/yG.

Input: comma-separated text file. Each data line is  index, x (mm), current (A);
header lines (any line whose 2nd and 3rd fields are not numbers) are skipped.

Usage: python3 aperture_scan_fit.py datafile [--R 4] [--axis 37.92] [--I0 pA] [--nobkg]
"""
import argparse
import os
import numpy as np
from scipy.stats import ncx2
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


DISPLAY = {"xG": "xBeam", "yG": "yBeam"}  # names used in printed output


def transmission(d2, R, s):
    return ncx2.cdf((R / s) ** 2, 2, np.asarray(d2) / s**2)


def make_model(R, I0_fixed=None, fit_bkg=True):
    """Return (f, names, p0builder, bounds) for curve_fit."""
    names = (["I0"] if I0_fixed is None else []) + ["xG", "yG", "sigma"] + (["bkg"] if fit_bkg else [])

    def unpack(p):
        d = dict(zip(names, p))
        d.setdefault("I0", I0_fixed)
        d.setdefault("bkg", 0.0)
        return d

    def f(x, *p):
        d = unpack(p)
        return d["I0"] * transmission((x - d["xG"]) ** 2 + d["yG"] ** 2, R, d["sigma"]) + d["bkg"]

    lim = {"I0": (0, 1e5), "xG": (-1e3, 1e3), "yG": (0, 50), "sigma": (0.05, 50), "bkg": (-1e3, 1e3)}
    bounds = ([lim[n][0] for n in names], [lim[n][1] for n in names])
    return f, names, unpack, bounds


def do_fit(x, y, R, I0_fixed=None, fit_bkg=True, yG_fixed=None):
    f, names, unpack, bounds = make_model(R, I0_fixed, fit_bkg)
    xc0 = np.sum(x * y) / np.sum(y)
    start = {"I0": 1.1 * y.max(), "xG": xc0, "yG": 0.5, "sigma": 2.0, "bkg": 0.0}
    if yG_fixed is not None:
        lo, hi = list(bounds[0]), list(bounds[1])
        i = names.index("yG")
        lo[i], hi[i] = yG_fixed - 1e-9, yG_fixed + 1e-9
        bounds = (lo, hi)
        start["yG"] = yG_fixed
    best = None
    for yG0 in ([start["yG"]] if yG_fixed is not None else [0.3, 1.5, 3.0]):
        start["yG"] = yG0
        p0 = [start[n] for n in names]
        try:
            p, cov = curve_fit(f, x, y, p0=p0, bounds=bounds, maxfev=50000)
        except RuntimeError:
            continue
        chi2 = np.sum((y - f(x, *p)) ** 2)
        if best is None or chi2 < best[2]:
            best = (p, cov, chi2)
    p, cov, chi2 = best
    return f, names, unpack, p, cov, chi2


def read_scan(path):
    """Read a scan file: comma-separated, x = 2nd value, current = 3rd value.
    Lines that do not have numbers in those fields (headers, blank lines) are skipped."""
    xs, ys = [], []
    with open(path) as fh:
        for line in fh:
            fields = line.strip().split(",")
            if len(fields) < 3:
                continue
            try:
                xv, yv = float(fields[1]), float(fields[2])
            except ValueError:
                continue
            xs.append(xv)
            ys.append(yv)
    if len(xs) < 6:
        raise SystemExit(f"{path}: only {len(xs)} data lines found "
                         "(expected comma-separated lines: index, x [mm], current [A])")
    x, y = np.array(xs), np.array(ys)
    order = np.argsort(x)
    return x[order], y[order]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("datafile", help="scan file: comma-separated, index, x [mm], current [A]; header lines skipped")
    ap.add_argument("--R", type=float, default=4.0, help="aperture radius in mm (default 4)")
    ap.add_argument("--axis", type=float, default=37.92, help="beam-axis position in scan coordinates, mm (default 37.92)")
    ap.add_argument("--I0", type=float, default=None, help="known total beam current in pA (fixes I0)")
    ap.add_argument("--nobkg", action="store_true", help="no constant background term")
    a = ap.parse_args()

    x, y = read_scan(a.datafile)
    y = y * 1e12  # A -> pA (keeps the fitter well conditioned)
    stem = os.path.splitext(a.datafile)[0]
    fit_bkg = not a.nobkg

    print(f"File: {a.datafile}  ({len(x)} points), aperture R = {a.R} mm"
          + (f", I0 fixed = {a.I0} pA" if a.I0 else ", I0 free") + f", beam axis at x = {a.axis} mm")

    f, names, unpack, p, cov, chi2 = do_fit(x, y, a.R, a.I0, fit_bkg)
    ndf = len(x) - len(p)
    s2 = chi2 / ndf  # residual variance -> used as per-point error (no independent errors given)
    err = np.sqrt(np.diag(cov))
    d = unpack(p)
    print(f"\nBest fit (per-point scatter from residuals: {np.sqrt(s2):.3f} pA)")
    for n, v, e in zip(names, p, err):
        u = "pA" if n in ("I0", "bkg") else "mm"
        e_txt = f"+/- {e:.2g}" if np.isfinite(e) and e < 1e3 else "(not constrained at minimum, see scan)"
        print(f"  {DISPLAY.get(n, n):6s} = {v:8.4f} {e_txt} {u}")
    i = names.index("xG")
    print(f"  xBeam - axis = {d['xG'] - a.axis:+8.4f} +/- {err[i]:.2g} mm   <-- beam centre relative to beam axis")
    print(f"  beam FWHM = {2.3548*d['sigma']:.3f} mm, transmission at x = xBeam: "
          f"{transmission(d['yG']**2, a.R, d['sigma']):.3f}")

    # profile chi2 in yG: the honest way to quote yG
    yg = np.round(np.arange(0, 2 * a.R + 1e-9, 0.05), 4)
    prof = []
    print("\nChi2 profile vs |yBeam| (other parameters refit):")
    print(" yBeam xBeam-axis sigma     I0   dchi2")
    for v in yg:
        _, _, unp, pp, _, c2 = do_fit(x, y, a.R, a.I0, fit_bkg, yG_fixed=v)
        dd = unp(pp)
        prof.append(c2)
        if abs(v * 2 - round(v * 2)) < 1e-6 and v <= 5:  # print every 0.5 mm
            print(f"  {v:4.1f}   {dd['xG'] - a.axis:+7.3f}  {dd['sigma']:6.3f}  {dd['I0']:7.2f}  {(c2 - chi2)/s2:6.2f}")
    prof = (np.array(prof) - min(chi2, min(prof))) / s2
    for lev, lab in [(1, "1 sigma"), (4, "2 sigma")]:
        ok = yg[prof <= lev]
        print(f"  |yBeam| {lab} range: {ok.min():.2f} .. {ok.max():.2f} mm")
    print("  NOTE: sign of yBeam is not determined by an x scan at y = 0.")

    # plot
    xf = np.linspace(x.min(), x.max(), 600)
    fig, axs = plt.subplots(3, 1, figsize=(8, 10), gridspec_kw={"height_ratios": [3, 1, 2]})
    ax, axr, axp = axs
    ax.plot(x, y, "ko", ms=4, label="data")
    ax.plot(xf, f(xf, *p), "tab:red",
            label=f"fit: xBeam-axis={d['xG'] - a.axis:+.2f} mm, |yBeam|={d['yG']:.2f} mm, $\\sigma$={d['sigma']:.2f} mm")
    ax.axvline(a.axis, color="gray", ls=":", lw=1, label=f"beam axis {a.axis} mm")
    ax.set_ylabel("current (pA)")
    ax.set_title(f"Aperture scan {a.datafile}  (R = {a.R} mm)")
    ax.legend(fontsize=8)
    axr.plot(x, y - f(x, *p), "o-", color="tab:red", ms=3)
    axr.axhline(0, color="gray", lw=0.8)
    axr.set_ylabel("residual (pA)")
    axr.set_xlabel("aperture position x (mm)")
    axp.plot(yg, np.clip(prof, 1e-2, None), "-", color="tab:blue")  # clip 0 at minimum for log scale
    axp.set_yscale("log")
    axp.set_ylim(bottom=1e-2)
    for lev in (1, 4):
        axp.axhline(lev, color="gray", ls="--", lw=0.8)
    axp.set_xlabel("|yBeam| (mm)")
    axp.set_ylabel(r"$\Delta\chi^2$")
    fig.tight_layout()
    fig.savefig(stem + "_fit.png", dpi=150)
    print(f"\nPlot saved: {stem}_fit.png")


if __name__ == "__main__":
    main()
