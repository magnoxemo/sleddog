"""Regenerate the figures of the 1D iron benchmark report.

Usage:
    python post_process.py [results_dir]

results_dir defaults to benchmark/results. It must contain
    sweep.txt            written by run_sweep.sh
    profiles/n*_p*_c*.csv  written by run_sweep.sh (one_d_iron)
    transient_fe.csv     written by transient_fe.cpp
The figures are written to results_dir/plots/.

Problem (see 1d_benchmark.cpp): Fe56 (n,gamma) Fe57 on a slab x in [0, L] with
    r(x) = r0 (1 + 0.5 sin(2 pi x / L)),   N56 = exp(-r t),   N57 = 1 - exp(-r t).
"""
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scienceplots  
from matplotlib.patches import Rectangle
from numpy.polynomial import legendre
from scipy.integrate import quad


#######################################################################
L = 5.0          # slab length
R0 = 2e-3        # mean reaction rate [1/s]
FLOOR = 1e-12    # errors below this are round-off, left out of the fits
BLUE = "#2a78d6"
MARKERS = ["o", "s", "^", "D", "v", "P"]
BIG_FONT = {k: 20 for k in ("font.size", "axes.labelsize", "xtick.labelsize",
                            "ytick.labelsize", "legend.fontsize")}
#######################################################################
plt.style.use("science")
plt.rcParams.update({"font.size": 9, "legend.fontsize": 8})


def rate(x):
    return R0 * (1 + 0.5 * np.sin(2 * np.pi * x / L))


def load_sweep(path):
    """One row per run, parsed from the 'RESULT key=value ...' lines."""
    rows = [dict(re.findall(r"(\w+)=(\S+)", line))
            for line in path.read_text().splitlines() if line.startswith("RESULT")]
    if not rows:
        sys.exit(f"no RESULT lines in {path}")
    df = pd.DataFrame(rows).astype(float)
    df = df.astype({c: int for c in ["n_elements", "order", "cram", "dofs"]})
    df["h"] = L / df.n_elements
    return df.sort_values(["cram", "n_elements", "order"]).reset_index(drop=True)


def load_profile(profiles, n, p, cram=48):
    """Sampled solution of one run, with the element index of every sample."""
    path = profiles / f"n{n}_p{p}_c{cram}.csv"
    d = pd.read_csv(path)
    assert len(d) % n == 0, f"{path}: {len(d)} rows do not split evenly into {n} elements"
    d["element"] = np.arange(len(d)) // (len(d) // n)
    return d


def plot_per_element(ax, d, column, label=None, **style):
    """One line per element, so the jumps between elements are not joined up."""
    for e, s in d.groupby("element"):
        ax.plot(s.x, s[column], label=label if e == 0 else None, **style)


def slab_rates(out):
    """Problem setup: the slab, the initial condition and r(x)."""
    x = np.linspace(0, L, 501)
    c56, c57 = plt.get_cmap("viridis")([0.15, 0.65])
    with plt.rc_context(BIG_FONT):
        fig, axd = plt.subplot_mosaic([["bar", "rate"], ["conc", "rate"]], figsize=(15, 7),
                                      height_ratios=[1, 3.5], layout="constrained")
        bar, conc, rate_ax = axd["bar"], axd["conc"], axd["rate"]

        bar.add_patch(Rectangle((0, 0), L, 1, facecolor="0.8", edgecolor="black", lw=1))
        bar.text(L / 2, 0.5, r"$^{56}\mathrm{Fe}$", ha="center", va="center", fontsize=28)
        bar.set(xlim=(0, L), ylim=(0, 1))
        bar.axis("off")

        conc.plot(x, np.ones_like(x), color=c56, lw=2, label=r"$^{56}\mathrm{Fe}$")
        conc.plot(x, np.zeros_like(x), color=c57, lw=2, ls="--", label=r"$^{57}\mathrm{Fe}$")
        conc.set(xlabel="$x$", xlim=(0, L), ylabel=r"initial $N/N_0$", ylim=(-0.1, 1.2))
        conc.legend(loc="center right")

        rate_ax.plot(x, rate(x) * 1e3, color="black", lw=1.8)
        rate_ax.set(xlabel="$x$", ylabel=r"$r(x)$ [$10^{-3}$ s$^{-1}$]", xlim=(0, L), ylim=(0, 4))
        rate_ax.text(0.98, 0.93, r"$^{56}\mathrm{Fe}\,(n,\gamma)\,^{57}\mathrm{Fe}$",
                     transform=rate_ax.transAxes, ha="right", va="top")
        for ax in (conc, rate_ax):
            ax.grid(alpha=0.25)
        fig.savefig(out / "slab_rates.pdf")
    plt.close(fig)


def rate_check(profiles, out, n=4, p=5):
    """SLEDDOG's Legendre expansion of r(x) against r(x) and an independent projection."""
    d = load_profile(profiles, n, p)
    h = L / n
    x = np.linspace(0, L, 501)
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(5.5, 4.8), sharex=True, layout="constrained")
    top.plot(x, rate(x) * 1e3, color="black", lw=1.2, label=r"$r(x)$")

    worst_difference = 0.0
    for e, s in d.groupby("element"):
        centre = (e + 0.5) * h
        # Legendre coefficients a_k = (2k+1)/2 * int_{-1}^{1} r P_k, by adaptive quadrature
        coefficients = [(2 * k + 1) / 2 * quad(
            lambda t: rate(centre + 0.5 * h * t) * legendre.legval(t, np.eye(p + 1)[k]),
            -1, 1, epsabs=1e-16, epsrel=1e-14)[0] for k in range(p + 1)]
        independent = legendre.legval((s.x - centre) / (0.5 * h), coefficients)
        worst_difference = max(worst_difference, np.abs(s.rate - independent).max())

        top.plot(s.x, s.rate * 1e3, "o", ms=2.5, color=BLUE,
                 label="functional expansion" if e == 0 else None)
        bottom.plot(s.x, np.abs(s.rate - rate(s.x)), color=BLUE, lw=1.2)

    print(f"rate_check: max |expansion - r(x)|          = {np.abs(d.rate - rate(d.x)).max():.2e} 1/s")
    print(f"rate_check: max |C++ - adaptive quadrature| = {worst_difference:.2e} 1/s")
    top.set(ylabel=r"$r(x)$ [$10^{-3}$ s$^{-1}$]", title=f"n = {n}, p = {p}")
    top.legend()
    bottom.set(yscale="log", xlabel=r"$x$", ylabel=r"$|\texttt{error}|$ [s$^{-1}$]")
    fig.savefig(out / "rate_check.pdf")
    plt.close(fig)


def validation(profiles, out, n=4, orders=(0, 1, 3)):
    """Numerical against analytic N56 at t = 100 s, with the pointwise error."""
    fig, axes = plt.subplots(2, len(orders), figsize=(9, 4.8), sharex=True, layout="constrained")
    for (top, bottom), p in zip(axes.T, orders):
        d = load_profile(profiles, n, p)
        top.plot(d.x, d.analytic, color="0.35", ls="--", lw=1.2, label="analytic")
        plot_per_element(top, d, "numerical", label="numerical", color=BLUE, lw=1.5)
        plot_per_element(bottom, d, "error", lw=1.2)
        top.set_title(f"n = {n}, p = {p}")
        bottom.set(yscale="log", xlabel=r"$x$")
    axes[0, 0].set_ylabel("$N/N_0$")
    axes[1, 0].set_ylabel(r"$|\texttt{error}|$")
    axes[0, 0].legend()
    fig.savefig(out / "validation.pdf")
    plt.close(fig)


def waterfall(transient_csv, out):
    """Fe56 and Fe57 profiles at every time step, as 3D waterfalls."""
    tr = pd.read_csv(transient_csv)
    exact = {"Fe56": np.exp(-rate(tr.x) * tr.t), "Fe57": 1 - np.exp(-rate(tr.x) * tr.t)}
    for isotope, reference in exact.items():
        print(f"waterfall: {isotope} max |numerical - exact| = {np.abs(tr[isotope] - reference).max():.2e}")

    times = np.sort(tr.t.unique())
    colors = plt.get_cmap("viridis")(np.linspace(0, 1, len(times)))
    fig = plt.figure(figsize=(10, 4.6))
    for k, isotope in enumerate(["Fe56", "Fe57"]):
        ax = fig.add_subplot(1, 2, k + 1, projection="3d")
        for t, color in reversed(list(zip(times, colors))):      # draw back to front
            s = tr[tr.t == t]
            ax.plot(s.x, np.full(len(s), t), s[isotope], color=color, lw=1.4)
        # Fe56 falls with time, so put t = 0 at the back of its panel
        ylim = (times[-1], 0) if isotope == "Fe56" else (0, times[-1])
        ax.set(xlabel="x", ylabel="time [s]", zlabel="$N/N_0$", xlim=(0, L), ylim=ylim)
        ax.set_title(rf"$^{{{isotope[2:]}}}\mathrm{{Fe}}$", fontsize=20)
        ax.view_init(elev=24, azim=-62)
        ax.set_box_aspect((1.2, 1.2, 0.8), zoom=0.88)

    fig.subplots_adjust(left=0.0, right=0.88, wspace=0.12)
    colors_by_time = plt.cm.ScalarMappable(norm=plt.Normalize(times[0], times[-1]), cmap="viridis")
    colorbar = fig.colorbar(colors_by_time, cax=fig.add_axes([0.94, 0.22, 0.015, 0.56]))
    colorbar.set_label("time [s]", fontsize=12)
    fig.savefig(out / "waterfall.pdf", bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def convergence(sweep, out):
    """(a) h-convergence against h^(p+1), (b) exponential p-convergence. CRAM48 only."""
    d = sweep[sweep.cram == 48]
    with plt.rc_context(BIG_FONT):
        fig, (a, b) = plt.subplots(1, 2, figsize=(18, 10), layout="constrained")

        for p in range(6):
            s = d[d.order == p]
            fit = s[(s.n_elements >= 8) & (s.rel_l2 > FLOOR)]     # asymptotic range
            slope = np.polyfit(np.log(fit.h), np.log(fit.rel_l2), 1)[0]
            print(f"convergence: p = {p}, fitted h slope = {slope:.3f} (theory {p + 1})")
            line, = a.loglog(s.h, s.rel_l2, marker=MARKERS[p], ms=4, lw=1.5, label=f"$p = {p}$")
            finest = fit.loc[fit.h.idxmin()]
            a.loglog(fit.h, finest.rel_l2 * (fit.h / finest.h) ** (p + 1), "k--", lw=0.8, zorder=3,
                     label=r"theory, $h^{p+1}$" if p == 5 else None)
            a.annotate(rf"$h^{{{p + 1}}}$ ({slope:.2f})", (s.h.min(), s.loc[s.h.idxmin(), "rel_l2"]),
                       xytext=(-8, 0), textcoords="offset points", ha="right", va="center",
                       color=line.get_color())
        a.set_xlim(left=0.008)                                     # room for the labels
        a.set_title(r"(a) $h$-convergence: $\|e\|_{L^2} \propto h^{p+1}$", fontsize=22)
        a.set_xlabel(r"$h$", fontsize=22)
        a.set_ylabel(r"relative $L_2$ error", fontsize=22)
        a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncols=3,
                 handlelength=1.5, columnspacing=1.0)

        for i, n in enumerate([1, 2, 4, 8, 16, 64]):
            s = d[d.n_elements == n]
            fit = s[s.rel_l2 > FLOOR]
            slope, intercept = np.polyfit(fit.order, np.log(fit.rel_l2), 1)   # e = C exp(slope p)
            b.semilogy(s.order, s.rel_l2, marker=MARKERS[i], ms=4, lw=1.5,
                       label=rf"$n = {n}$: $e^{{{slope:.2f}p}}$")
            b.semilogy(fit.order, np.exp(intercept + slope * fit.order), "k--", lw=0.8, zorder=3,
                       label="exponential fit" if n == 64 else None)
        b.set_title(r"(b) exponential $p$-convergence", fontsize=22)
        b.set_xlabel(r"$p$", fontsize=22)
        b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncols=2,
                 handlelength=1.5, columnspacing=1.0)

        for ax in (a, b):
            ax.grid(alpha=0.25)
        fig.savefig(out / "convergence.pdf")
    plt.close(fig)


def error_vs_dofs(sweep, out):
    """Relative L2 error against degrees of freedom per nuclide, CRAM48."""
    d = sweep[sweep.cram == 48]
    ns = [1, 2, 4, 8, 16, 32, 64]
    fig, ax = plt.subplots(figsize=(6, 4), layout="constrained")
    for n, color in zip(ns, plt.get_cmap("viridis")(np.linspace(0, 0.9, len(ns)))):
        s = d[(d.n_elements == n) & (d.rel_l2 > 5e-14)]          # drop the round-off floor
        ax.loglog(s.dofs, s.rel_l2, "o-", ms=3.5, lw=1.2, color=color, label=rf"$n={n}$")
    ax.set_xlabel(r"degrees of freedom per nuclide, $n(p+1)$")
    ax.set_ylabel(r"relative $L_2$ error $\varepsilon$")
    ax.grid(alpha=0.3)
    ax.legend(ncols=2, fontsize=8, frameon=False, loc="lower left")
    fig.savefig(out / "error_vs_dofs.pdf")
    plt.close(fig)


def main():
    results = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results"
    profiles = results / "profiles"
    out = results / "plots"
    out.mkdir(exist_ok=True)

    sweep = load_sweep(results / "sweep.txt")
    slab_rates(out)
    rate_check(profiles, out)
    validation(profiles, out)
    waterfall(results / "transient_fe.csv", out)
    convergence(sweep, out)
    error_vs_dofs(sweep, out)
    print(f"figures written to {out}")


if __name__ == "__main__":
    main()
