# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Plot the checked tutorial solutions, with one set of data for screen and print."""
import sys
from pathlib import Path

import numpy as np
import style as hs
from anim_helper import fig_to_rgb
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
from style import plt

X, ETA = r"Distance $x/d$", r"Elevation $\eta/d$"
TIME = r"$t\sqrt{g/d}$"


def read(name):
    return np.loadtxt(Path(sys.argv[1]) / (name + ".csv"), delimiter=",", skiprows=2).T


def profile(name, limit):
    """Mirror the even wave in physical coordinates, retaining the crest only once."""
    x, y = read(name)
    n = np.searchsorted(x, limit) + 1
    return np.r_[-x[n-1:0:-1], x[:n]], np.r_[y[n-1:0:-1], y[:n]]


def pen(i, marked=False):
    opts = dict(color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.3)
    if marked:
        opts.update(marker=hs.MARKERS[i], mfc=hs.PAPER, ms=4, mew=0.95)
    return opts


def key(fig, labels, indices=None, marked=False, **kwargs):
    handles = [Line2D([], [], **pen(i, marked)) for i in
               (range(len(labels)) if indices is None else indices)]
    fig.legend(handles, labels, loc="upper center", ncol=len(labels),
               handlelength=2, columnspacing=1.25, **kwargs)


def pair(height=2.65, top=0.76, gap=0.38):
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, height), layout="none")
    fig.subplots_adjust(left=0.095, right=0.976, bottom=0.19, top=top, wspace=gap)
    return fig, *axes


def axes(ax, title, xlabel, ylabel):
    ax.set_title(title, loc="left")
    ax.set(xlabel=xlabel, ylabel=ylabel)


def base(ax):
    ax.axhline(0, color=hs.MIST, lw=0.7, zorder=0)


def logscale(ax, ticks):
    ax.set_yscale("log")
    ax.set_yticks(10. ** np.array(ticks))
    ax.yaxis.set_minor_locator(NullLocator())
    hs.grid(ax)


def solitary():
    fig, a, b = pair()
    x, e = profile("euler", 23)
    r, squared, linear = read("estimates")
    kappa, _, _ = read("gravity")
    a.plot(x, e, **pen(0))
    for i, y in enumerate((squared, linear), 1):
        a.plot(np.r_[-r[:0:-1], r], np.r_[y[:0:-1], y], **pen(i))
    a.set(xlim=(-4, 4), ylim=(-0.016, 0.65), xticks=[-4, -2, 0, 2, 4])
    axes(a, "(a)  Three crest heights", X, ETA)
    tail = (x >= 0) & (x <= 22)
    b.plot(x[tail], abs(e[tail]), **pen(0))
    b.plot(r[r <= 22], squared[r <= 22], **pen(1))
    # Anchor only the intercept at eight depths. The slope is predicted.
    s = np.arange(8, 22, 2)
    b.plot(s, np.interp(8, x, e) * np.exp(-kappa * (s - 8)), "o",
           ms=4.2, mfc=hs.PAPER, mec=hs.PLUM, mew=1.1)
    logscale(b, [0, -3, -6, -9, -12])
    b.set(xlim=(0, 22), ylim=(1e-13, 2), xticks=[0, 5, 10, 15, 20])
    axes(b, rf"(b)  Tail slope  $\kappa={kappa:.4f}$", X, r"Magnitude $|\eta|/d$")
    h = [Line2D([], [], **pen(i)) for i in range(3)]
    h.append(Line2D([], [], ls="", marker="o", color=hs.PLUM, mfc=hs.PAPER, ms=4))
    fig.legend(h, ["Euler  0.6000", "Squared speed  0.5625", "Linear speed  0.5000",
                   r"Exact decay $e^{-\kappa x/d}$"], loc="upper center", ncol=4)
    hs.save(fig, "tut_solitary_kdv_vs_euler",
            "Both estimates miss the Euler crest. The predicted exponential slope follows the computed tail beyond eight depths.")

    fig, a, b = pair()
    a.plot(x, e, **pen(0))
    a.plot(*profile("steep", 5), **pen(1))
    xn, yn = read("nodes")
    nodes, = a.plot(xn[::4], yn[::4], "o", color=hs.TEAL, mfc=hs.PAPER, ms=3.3, mew=0.85)
    a.set(xlim=(-4, 4), ylim=(-0.01, 0.88), xticks=[-4, -2, 0, 2, 4])
    axes(a, "(a)  Physical samples near the crest", X, ETA)
    x, y = profile("coast", 26)
    b.fill_between(x, -4, y, color=hs.TEAL, alpha=0.10)
    b.axhline(-4, color=hs.INK, lw=1.6)
    base(b)
    b.plot(x, y, **pen(0))
    b.plot(0, y.max(), "o", mfc=hs.PAPER, mec=hs.NAVY, ms=4)
    b.set(xlim=(-24, 24), ylim=(-4.4, 3), xticks=[-20, -10, 0, 10, 20],
          yticks=[-4, -2, 0, 2.4], yticklabels=["−4", "−2", "0", "2.4"])
    b.text(0, -3.4, "Bed at −4 m", ha="center", color=hs.SLATE)
    axes(b, f"(b)  Crest height {y.max():.4f} m", "Distance $x$ (m)", "Level $z$ (m)")
    fig.legend([*a.lines[:2], nodes], [r"Euler  $\mathrm{Fr}=1.25$",
               r"Past the fold  $a/d=0.815$", "Every fourth sample of 257"],
               loc="upper center", ncol=3)
    hs.save(fig, "tut_solitary_steep_si",
            "Uniform physical samples lie on the lower wave. In four metres of water its crest rises 2.4001 metres.")


def turning():
    fig, a, b = pair(gap=0.42)
    x, ref, unif, cluster = read("crest")
    a.plot(x, ref, color=hs.NAVY, lw=2.2)
    for name, y, i in (("uniform", unif, 1), ("clustered", cluster, 2)):
        a.plot(x, y, **pen(i))
        xn, yn = profile(name, 0.6)
        a.plot(xn, yn, **{**pen(i, True), "ls": "", "ms": 3.2})
    a.set(xlim=(-0.25, 0.25), ylim=(0.689, 0.808), xticks=[-0.2, -0.1, 0, 0.1, 0.2])
    axes(a, "(a)  A mesh of 512 nodes", X, ETA)
    errs = read("errors")
    for j, values in enumerate(errs.T):
        pos = np.arange(2) + (j - 0.5) * 0.32
        b.bar(pos, values - 1e-8, width=0.26, bottom=1e-8, facecolor=hs.SAND if j else "none",
              edgecolor=hs.SERIES[j+1], lw=1.1)
        b.plot(pos, values, **{**pen(j+1, True), "ls": ""})
    logscale(b, [-8, -6, -4, -2, 0])
    b.set(ylim=(1e-8, 1.1), xlim=(-0.5, 1.5), xticks=[0, 1],
          xticklabels=["Crest height", "Bernoulli law"])
    axes(b, f"(b)  Accuracy gain of {np.log10(errs[0,0]/errs[0,1]):.2f} orders",
         r"Test at $\omega=0.90$", "Absolute defect")
    fig.legend([a.lines[0], Line2D([], [], **pen(1, True)), Line2D([], [], **pen(2, True))],
               [r"Reference  $N=2048$", r"Uniform  $q=1$", r"Clustered  $q=0.08$"],
               loc="upper center", ncol=3)
    hs.save(fig, "tut_tp_mobius_zoom",
            "Clustering reduces the crest height error by nearly five orders of magnitude. The Bernoulli defect remains larger.")

    fig, a, b = pair(gap=0.39)
    for i, name in enumerate(("lower", "upper")):
        a.plot(*profile(name, 2), **pen(i))
    a.set(xlim=(-1.5, 1.5), ylim=(0.24, 0.86), xticks=[-1, -0.5, 0, 0.5, 1])
    axes(a, r"(a)  Equal speed  $\mathrm{Fr}=1.290850758$", X, ETA)
    values = read("twins")
    for j, row in enumerate(values):
        for i, v in enumerate(row):
            y = 2 - j + (0.13 if i == 0 else -0.13)
            b.plot([0, v], [y, y], **pen(i))
            b.plot(v, y, **{**pen(i, True), "ls": ""})
            b.text(v + 0.12, y, f"{v:.4f}", va="center", fontsize=8, color=hs.SERIES[i])
    b.set(yticks=[2, 1, 0], yticklabels=["Mass", "Impulse", "Energy"], ylim=(-0.44, 2.44),
          xticks=[0, 1, 2, 3], xlim=(0, 3.45))
    axes(b, "(b)  What each wave carries", "Dimensionless value", "")
    key(fig, [r"Lower  $a/d=0.7578$", r"Taller  $a/d=0.8312$"], marked=True)
    hs.save(fig, "tut_tp_twin_waves",
            "At identical speed the taller wave has narrower flanks and less mass, impulse and energy.")


def kinematics():
    fig, a, b = pair(height=2.9, gap=0.43, top=0.77)
    z, u, w, p, avg = read("column")
    for i, v in enumerate((u, p, avg, w)):
        a.plot(v, z, **pen(i))
    a.set(xlim=(-0.028, 0.68), ylim=(-1.03, 0.64),
          xticks=[0, 0.2, 0.4, 0.6], yticks=[-1, -0.5, 0, 0.6])
    axes(a, "(a)  Directly below the crest", "Dimensionless value", r"Level $z/d$")
    delta, direct, ratio = read("probe")
    for i, y in enumerate((direct, ratio)):
        b.plot(delta, y, markevery=5, **pen(i, True))
    b.set_xscale("log")
    b.set_xticks([1e-1, 1e-4, 1e-7, 1e-10])
    b.xaxis.set_minor_locator(NullLocator())
    logscale(b, [-24, -16, -8, 0, 8])
    b.set(xlim=(0.2, 4e-11), ylim=(1e-26, 2e10))
    axes(b, "(b)  Approaching the surface", r"Gap $(a-z)/d$", r"Velocity error / $\sqrt{gd}$")
    fig.legend(a.lines, [r"$u/\sqrt{gd}$", r"$p_d/(\rho gd)$", r"Mean $u/\sqrt{gd}$",
                         r"$w/\sqrt{gd}$"], loc="upper left", ncol=2, bbox_to_anchor=(0.07, 1.03))
    fig.legend(b.lines, ["Cauchy", "Barycentric"], loc="upper right", ncol=2,
               bbox_to_anchor=(0.98, 1.0))
    hs.save(fig, "tut_kin_cauchy_probe",
            "Vertical velocity is zero below the crest. Horizontal speed exceeds its depth average at the surface. Only the plain Cauchy velocity loses accuracy near it.")

    fig = plt.figure(figsize=(hs.WIDTH, 2.98), layout="none")
    gs = fig.add_gridspec(2, 2, left=0.088, right=0.976, top=0.88, bottom=0.17,
                          hspace=0.68, wspace=0.43)
    a, b, c = (fig.add_subplot(pos) for pos in (gs[:, 0], gs[0, 1], gs[1, 1]))
    level, x, z = read("lines")
    for v in np.unique(level):
        xx, zz = x[level == v], z[level == v]
        if v == 0:
            a.fill_between(xx, -6, zz, color=hs.TEAL, alpha=0.09)
            a.plot(xx, zz, **pen(0))
        elif v == -1:
            a.plot(xx, zz, color=hs.INK, lw=1.8)
        elif v == -0.5:
            a.plot(xx, zz, **pen(1))
            a.plot(0, zz.max(), "s", mfc=hs.PAPER, mec=hs.WINE, ms=4)
        else:
            a.plot(xx, zz, color=hs.SLATE, lw=0.72)
    a.set(ylim=(-6.35, 3.3), yticks=[-6, -3, 0, 3])
    axes(a, "(a)  Streamlines in the wave frame", "Distance $x$ (m)", "Level $z$ (m)")
    x, pressure, speed, vertical = read("bed")
    b.plot(x, pressure, **pen(0))
    axes(b, f"(b)  Pressure peak {pressure.max():.3f} kPa", "", r"$p_d$ (kPa)")
    b.set(ylim=(-1, 22), yticks=[0, 10, 20], xticks=[])
    c.plot(x, speed, **pen(1))
    c.plot(x, vertical, **pen(2))
    axes(c, f"(c)  Bed speed {speed.max():.4f} m/s", "Distance $x$ (m)", "Speed (m/s)")
    c.set(ylim=(-0.16, 2.76), yticks=[0, 1, 2])
    for ax in (a, b, c):
        ax.set_xlim(-32, 32)
        if ax is not b:
            ax.set_xticks([-30, -15, 0, 15, 30])
    hs.save(fig, "tut_kin_coastal_bed",
            "The dashed mid-depth streamline rises by 1.1959 metres. Bed pressure and horizontal velocity peak below the crest while vertical flow vanishes.")


def capillary():
    fig = plt.figure(figsize=(hs.WIDTH, 3.54), layout="none")
    gs = fig.add_gridspec(2, 2, left=0.102, right=0.97, top=0.81, bottom=0.14,
                          wspace=0.48, hspace=0.71)
    a, b, c = (fig.add_subplot(pos) for pos in (gs[:, 0], gs[0, 1], gs[1, 1]))
    s, bc = read("threshold")
    a.fill_between(s, 1/3, bc, color=hs.SAND)
    a.fill_between(np.r_[s, 0.25], np.r_[bc, 1/3], 0.49, color=hs.TEAL, alpha=0.09)
    a.fill_between([1, 1.58], 0.22, 1/3, color=hs.PLUM, alpha=0.12)
    a.plot(s, bc, color=hs.INK, lw=1.1)
    a.axvline(1, color=hs.SLATE, lw=0.8, ls=":")
    a.axhline(1/3, color=hs.SLATE, lw=0.8, ls="--")
    s, bo, _ = read("regimes")
    for i, (f, v) in enumerate(zip(s, bo)):
        a.plot(f, v, **{**pen(i, True), "ls": "", "ms": 4.6})
    a.set(xlim=(0.25, 1.58), ylim=(0.22, 0.49), xticks=[0.36, 0.6, 1, 1.44],
          yticks=[0.25, 1/3, 0.4, 0.46], yticklabels=["0.25", "1/3", "0.40", "0.46"])
    a.text(0.711, 0.444, "Monotone", ha="center", fontsize=8)
    a.text(1.29, 0.292, "Radiation", ha="center", fontsize=8)
    a.text(0.764, 0.360, "Oscillatory", ha="center", fontsize=7.7)
    a.text(0.79, 0.386, r"$b_c$", fontsize=9)
    axes(a, "(a)  Leading tail mode", r"Squared speed $\mathrm{Fr}^2$", r"Bond number $\mathrm{Bo}$")
    base(b)
    for i, name in enumerate(("monotone", "osc36", "osc34")):
        b.plot(*profile(name, 5), **pen(i))
    b.set(xlim=(-4, 4), xticks=[-4, -2, 0, 2, 4], yticks=[-0.6, -0.3, 0], ylim=(-0.67, 0.05))
    axes(b, "(b)  Depression profiles", "", r"$\eta/d$")
    x, y = read("osc34")
    base(c)
    c.plot(x, 1e6*y, **pen(2))
    c.plot(x[y.argmax()], y.max()*1e6, "^", mfc=hs.PAPER, mec=hs.TEAL, ms=5)
    c.set(xlim=(5.55, 9.1), xticks=[6, 7, 8, 9], ylim=(-0.5, 1.65), yticks=[0, 0.7, 1.4])
    axes(c, "(c)  Positive flank at Bo = 0.34", X, r"$10^6\,\eta/d$")
    key(fig, ["Bo = 0.46", "Bo = 0.36", "Bo = 0.34", "Bo = 0.25"], marked=True)
    hs.save(fig, "tut_cg_tails_regime",
            "The narrow band between one third and the critical curve admits oscillatory decay. At Bond number 0.34 a positive lobe appears six depths from the trough.")

    fig, ax = plt.subplots(2, 2, figsize=(hs.WIDTH, 3.92), layout="none")
    fig.subplots_adjust(left=0.098, right=0.976, top=0.835, bottom=0.129, wspace=0.42, hspace=0.86)
    a, b, c, d = ax.flat
    for i, name in enumerate(("ripples", "coarse")):
        x, y = read(name)
        a.plot(x[x <= 9.2], y[x <= 9.2], **pen(i))
    a.set(xlim=(0, 9), xticks=[0, 3, 6, 9], yticks=[0, 0.15, 0.3])
    axes(a, "(a)  One flank at fixed length", X, r"$\eta/d$")
    fig.legend(a.lines, ["2048 nodes", "1024 nodes"], loc="upper left", ncol=2,
               bbox_to_anchor=(0.045, 1.0))
    n, raw, corrected = read("defects")
    for i, y in enumerate((raw, corrected)):
        c.plot([0, 1], y, **pen(i, True))
    logscale(c, [-12, -7, -2])
    c.set(ylim=(1e-14, 0.16), xticks=[0, 1], xticklabels=n.astype(int), xlim=(-0.16, 1.16))
    axes(c, "(c)  Bernoulli defect", "Number of nodes", "Residual")
    fig.legend(c.lines, ["Raw (c)", "Flux corrected (c)"], loc="upper right", ncol=2,
               bbox_to_anchor=(0.99, 1.0))
    places, _ = read("precision")
    for i, v in enumerate(places):
        b.barh(i, v, height=0.46, edgecolor=hs.SERIES[i], facecolor=hs.SAND if i else "none")
        b.text(v + 1, i, str(int(v)), va="center", color=hs.SERIES[i])
    b.set(yticks=[0, 1], yticklabels=["Float64", "Double64"], ylim=(-0.47, 1.47),
          xlim=(0, 34), xticks=[0, 10, 20, 30])
    axes(b, "(b)  Gravity crest precision", "Matching decimal places", "")
    x, y = profile("film", 0.018)
    d.fill_between(1000*x, -4, 1000*y, color=hs.TEAL, alpha=0.12)
    d.plot(1000*x, 1000*y, **pen(0))
    d.axhline(-4, color=hs.INK, lw=1.5)
    d.set(xlim=(-16, 16), ylim=(-4.3, 0.32), xticks=[-16, -8, 0, 8, 16], yticks=[-4, -2, 0])
    axes(d, "(d)  Air over a 4 mm layer", "Distance $x$ (mm)", "Level $z$ (mm)")
    hs.save(fig, "tut_cg_gsw_precision",
            "The ripple profiles coincide at this scale. Recalibrating flux reduces the defect. Higher precision resolves more gravity crest digits. The physical depression lies above the bed.")


def animate(name, count, panels, legend, draw, description, height=2.75):
    """Use identical times and geometry for each printed and moving scene."""
    fig, axs = plt.subplots(2, 2, figsize=(hs.WIDTH, 3.85), layout="none")
    fig.subplots_adjust(left=0.097, right=0.968, bottom=0.127, top=0.83,
                        wspace=0.35, hspace=0.86)
    legend(fig)
    for ax, j, tag in zip(axs.flat, panels, "abcd"):
        draw(ax, j, tag)
    hs.save(fig, name, description)
    frames = []
    for j in range(count):
        fig = plt.figure(figsize=(hs.WIDTH, height), dpi=130, layout="none",
                         facecolor=hs.PAPER)
        legend(fig)
        draw(fig, j, None)
        for ax in fig.axes:
            ax.set_facecolor(hs.PAPER)
        hs.check_layout(fig, f"{name} frame {j}")
        frames.append(fig_to_rgb(fig))
        plt.close(fig)
    path = hs.save_animation(frames, name, end_hold_ms=500)
    print(f"{name}: {count} frames, {path.stat().st_size} bytes")


def travel():
    x, y = profile("coast", 135)
    r, h = profile("trial", 135)
    _, speed, estimate = read("gravity")
    times = np.linspace(0, 12, 49)

    def legend(fig):
        key(fig, [f"Euler   {speed:.4f} m/s", f"KdV shape at Grimshaw speed   {estimate:.4f} m/s"],
            marked=True)

    def draw(canvas, j, tag):
        t = times[j]
        lead, lag = speed*t, (speed-estimate)*t
        if tag is None:
            a, b = canvas.subplots(1, 2, width_ratios=[1.4, 1])
            canvas.subplots_adjust(left=0.087, right=0.962, bottom=0.19, top=0.75, wspace=0.38)
            base(a)
            a.plot(x + lead, y, **pen(0))
            a.plot(r + lead - lag, h, **pen(1))
            a.set(xlim=(-14, 110), ylim=(-0.12, 2.6), xticks=[0, 25, 50, 75, 100],
                  yticks=[0, 1, 2])
            axes(a, rf"Channel at $t={t:.2f}$ s", "Distance $x$ (m)", r"Elevation $\eta$ (m)")
            title = f"Crest lag {lag:.2f} m"
        else:
            b = canvas
            title = rf"({tag})  $t={t:.0f}$ s     lag {lag:.2f} m"
        # The detail travels with the Euler crest. Both coordinates are metres.
        for i, (xx, yy) in enumerate(((x, y), (r-lag, h))):
            use = abs(xx) <= 3
            b.plot(xx[use], yy[use], **pen(i))
            b.plot(xx[yy.argmax()], yy.max(), **{**pen(i, True), "ls": ""})
        b.set(xlim=(-2.5, 2.5), ylim=(1.96, 2.45), xticks=[-2, -1, 0, 1, 2],
              yticks=[2, 2.2, 2.4])
        axes(b, title, r"Offset $x-c_{\mathrm{E}}t$ (m)", r"Elevation $\eta$ (m)")

    animate("tut_solitary_travel", len(times), [0, 16, 32, 48], legend, draw,
            "The comparison crest starts 0.15 m lower and falls 0.71 m behind the Euler crest in twelve seconds.")


def folds():
    omega, height, fr, energy, mass, impulse = read("branch")
    frame, x, y = read("profiles")
    events, peaks = read("folds")
    # Stretch the approach to the limiting crest, without changing the order
    # or spacing of any observed wave relative to the refined extrema.
    def scale(om):
        return -np.log10(1 - om)
    abscissa = scale(omega)

    def legend(fig):
        if len(fig.axes) == 4:
            key(fig, ["Current profile", "Initial profile", "120° guide"], [0, 1, 2])
        else:
            symbols = [Line2D([], [], ls="", marker=m, ms=5, color=c, mfc=hs.PAPER)
                       for m, c in zip(("o", "^", "v"), (hs.NAVY, hs.WINE, hs.TEAL))]
            symbols.extend(Line2D([], [], **pen(i)) for i in (1, 2))
            fig.legend(symbols, ["Current wave", "Maximum", "Minimum", "Initial crest", "120° guide"],
                       loc="upper center", ncol=5)

    def curve(ax, j, i):
        sel = frame == j + 1
        xx, yy = x[sel], y[sel]
        ax.plot(np.r_[-xx[:0:-1], xx], np.r_[yy[:0:-1], yy], **pen(i))

    def draw(canvas, j, tag):
        if tag is None:
            gs = canvas.add_gridspec(4, 2, left=0.092, right=0.946, bottom=0.17, top=0.83,
                                     hspace=0.35, wspace=0.58, width_ratios=[1.10, 1])
            a = canvas.add_subplot(gs[:, 0])
            for k, (label, series) in enumerate(zip(("Mass", "Impulse", "Energy", "Fr"),
                                                   (mass, impulse, energy, fr))):
                b = canvas.add_subplot(gs[k, 1])
                # A separate scale for each observable keeps every extremum visible.
                lo, hi = series.min(), peaks[k]
                span = hi - lo
                b.plot(abscissa, series, **pen(k))
                b.axvline(abscissa[j], color=hs.SLATE, lw=0.75, ls=":")
                for p, symbol, color in ((k, "^", hs.WINE), (k+4, "v", hs.TEAL)):
                    # Offset the symbols vertically so the moving circle can pass.
                    level = peaks[p] + (0.31 if p == k else -0.31) * span
                    b.plot(scale(events[p]), level, marker=symbol, ms=4.5,
                           ls="", mfc=hs.PAPER, mec=color)
                b.plot(abscissa[j], series[j], "o", ms=4, mec=hs.NAVY, mfc=hs.PAPER)
                b.set(xlim=(0.12, 2.50), ylim=(lo-0.18*span, hi+0.49*span), yticks=[])
                b.set_ylabel(f"{label}\n{series[j]:.6f}", rotation=0, ha="right", va="center",
                             fontsize=8, labelpad=5)
                if k == 3:
                    ticks = [0.4, 0.8, 0.95, 0.99, 0.996]
                    b.set_xticks(scale(np.array(ticks)), [str(v) for v in ticks])
                    b.set_xlabel(r"Crest parameter $\omega$   (log gap to 1)")
                else:
                    b.set_xticks([])
            title = rf"$\omega={omega[j]:.5f}$     $a/d={height[j]:.4f}$"
        else:
            a = canvas
            title = rf"({tag})  $\omega={omega[j]:.4f}$    $E={energy[j]:.4f}$"
        if j > 0:
            curve(a, 0, 1)
        curve(a, j, 0)
        # Offset the 120° corner vertically. Equal length scales preserve its angle.
        guide = np.array([-0.30, 0, 0.30])
        a.plot(guide, 0.935 - abs(guide)/np.sqrt(3), **pen(2))
        radius = 0.98 if tag else 0.54
        a.set(xlim=(-radius, radius), ylim=(0.16, 0.98), xticks=[-0.5, 0, 0.5],
              yticks=[0.2, 0.5, 0.8], aspect="equal")
        axes(a, title, X, r"$\eta/d$")

    panels = [0, np.argmin(abs(omega-0.70)), np.argmin(abs(omega-events[3])), len(fr)-1]
    animate("tut_tp_folds", len(fr), panels, legend, draw,
            "The steady crest sharpens past the energy and speed maxima. The last computed profile is still smooth.", 3.26)


def drift():
    x, y = profile("surface", 23)
    level, t, px, pz, _, c = read("paths")
    paths = []
    for v in np.unique(level)[::-1]:
        keep = level == v
        paths.append((t[keep], px[keep], pz[keep]))
    times = np.linspace(-8, 10, 49)

    def legend(fig):
        key(fig, ["Surface", r"$-d/4$", r"$-d/2$", r"$-3d/4$", "Bed"], marked=True)

    def draw(canvas, j, tag):
        time = times[j]
        if tag is None:
            a, b = canvas.subplots(1, 2, width_ratios=[2.8, 1])
            canvas.subplots_adjust(left=0.085, right=0.94, top=0.76, bottom=0.19, wspace=0.26)
            b.set(xlim=(-0.24, 3.6), ylim=(-0.5, 4.5), yticks=[], xticks=[0, 1, 2])
            axes(b, "Displacement", r"Advance $\Delta x/d$", "")
            title = f"Laboratory frame     {TIME} = {time:.2f}".replace("= -", "= −")
        else:
            a = canvas
            title = f"({tag})   {TIME} = {time:.2f}".replace("= -", "= −")
        surface = x + c[0]*time
        window = (surface > -3.6) & (surface < 5.6)
        a.fill_between(surface[window], -1, y[window], color=hs.TEAL, alpha=0.085)
        a.plot(surface[window], y[window], color=hs.SLATE, lw=1.15)
        a.axhline(-1, color=hs.INK, lw=1.1)
        a.axvline(0, color=hs.MIST, ls=":", lw=0.8)
        for i, (ts, xs, zs) in enumerate(paths):
            last = np.searchsorted(ts, time)
            xx, zz = np.interp(time, ts, xs), np.interp(time, ts, zs)
            trail = slice(np.searchsorted(ts, times[0]), last, 2)
            a.plot(np.r_[xs[trail], xx], np.r_[zs[trail], zz], **pen(i))
            dot = {**pen(i, True), "ls": "", "ms": 4.7}
            a.plot(xx, zz, **dot)
            if tag is None:
                b.plot([0, xx], [4-i, 4-i], **pen(i))
                b.plot(xx, 4-i, **dot)
                b.text(2.75, 4-i, f"{max(0, xx):.3f}", va="center", fontsize=8)
        a.set(xlim=(-3.5, 5.5), ylim=(-1.11, 0.72), xticks=[-3, 0, 2, 5],
              yticks=[-1, -0.5, 0, 0.6])
        axes(a, title, X, r"$z/d$")

    animate("tut_kin_drift", len(times), [0, 21, 26, 48], legend, draw,
            "Five particles rise and fall as the wave passes. The surface particle advances 2.415 depths and the bed particle 1.790 depths.")


def transition():
    x, y = profile("monotone", 20)
    r, h = profile("ripples", 20)
    speed = read("regimes")[2]
    times = np.linspace(-5, 5, 49)

    def legend(fig):
        key(fig, [r"Generalized   $\mathrm{Bo}=0.25$", r"Depression   $\mathrm{Bo}=0.46$"])

    def draw(canvas, j, tag):
        time = times[j]
        if tag is None:
            a = canvas.add_subplot()
            canvas.subplots_adjust(left=0.10, right=0.971, top=0.76, bottom=0.19)
            title = f"Two independent waves     {TIME} = {time:.2f}"
        else:
            a = canvas
            title = f"({tag})   {TIME} = {time:.2f}"
        base(a)
        a.plot(r + speed[3]*time, h, **pen(0))
        a.plot(x + speed[0]*time, y, **pen(1))
        a.set(xlim=(-10, 10), ylim=(-0.69, 0.43), xticks=[-10, -5, 0, 5, 10],
              yticks=[-0.6, -0.3, 0, 0.3])
        axes(a, title.replace("= -", "= −"), X, r"$\eta/d$")

    animate("tut_cg_transition", len(times), [0, 16, 32, 48], legend, draw,
            "Independent waves in different fluids. The left-moving depression decays to still water. The right-moving generalized wave retains ripples.")


if __name__ == "__main__":
    solitary()
    turning()
    kinematics()
    capillary()
    travel()
    folds()
    drift()
    transition()
