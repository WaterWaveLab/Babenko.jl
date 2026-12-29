# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Build ten SVG figures, synchronized steepening animation (GIF + SVG), and docs/numbers.json."""
import csv
import io
import json
from pathlib import Path

import numpy as np
import style as hs
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle
from PIL import Image
from style import DOCS, plt

DESCRIPTIONS = {
    "conformal-strip": "Schematic of the physical fluid domain beneath a solitary wave and the mapped flat conformal strip showing Möbius grid clustering around the crest.",
    "solitary-convergence": "Euler profiles and a finite-width KdV comparison at a/d = 0.75. Petviashvili and warm-started Newton residuals use different grids.",
    "mobius-efficiency": "Crest amplitude error versus grid size showing orders-of-magnitude gains from Möbius crest clustering on steep solitary waves.",
    "turning-points": "Gravity solitary wave Froude number, impulse, and total energy against crest parameter omega, with the first maximum and minimum of each marked.",
    "anim-branch-steepening": "Four key frames of the gravity solitary wave branch steepening past the mass, impulse, energy, and speed turning points toward the limiting crest.",
    "subsurface-kinematics": "Interior speed contours, moving-frame streamlines, and near-crest Cauchy versus Gaussian-windowed barycentric error under the Fr = 1.25 solitary wave.",
    "stokes-drift": "Laboratory-frame Lagrangian particle orbits at five depths and net displacement checked by planar RK4 below the surface and horizontal RK4 on it.",
    "depression-waves": "Capillary–gravity depression solitary waves with signed profiles and semilog tail magnitudes. Gaps indicate crossings or samples at or below the plotting threshold.",
    "generalized-wave": "Generalized solitary wave profile at Fr = 1.2 and Bo = 0.25 riding on persistent ripples together with its strip spectrum. The ripple peak differs from the linear prediction.",
    "precision-ladder": "Babenko residual, Starr virial residual, and crest differences from a 34-digit reference across four precisions. The last difference has a display floor of 1e-34.",
}


def load_csv(name):
    with (DOCS / "data" / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def sci(x):
    return format(float(x), ".2e")


def build_numbers():
    result = {}

    def scalar(name, val, digits=None):
        result[name] = {"value": sci(val) if digits is None else val,
                        "digits": 3 if digits is None else digits}

    def table(name, header, digits, rows):
        assert rows and all(len(r) == len(header) == len(digits) for r in rows)
        result[name] = {"header": header, "digits": digits, "rows": rows}

    bench = load_csv("gravity_benchmarks")
    b125 = next(r for r in bench if "1.25" in r["label"])
    scalar("fr125Amp", float(b125["amplitude"]), 6)
    scalar("fr125Mass", float(b125["mass"]), 6)
    scalar("fr125Impulse", float(b125["impulse"]), 6)
    scalar("fr125Energy", float(b125["energy"]), 6)
    scalar("fr125Virial", b125["virial"])

    b_rows = [
        [r["label"], float(r["froude"]), float(r["amplitude"]), float(r["omega"]),
         float(r["mass"]), float(r["energy"]), sci(r["virial"])]
        for r in bench
    ]
    table("benchmarkTable",
          ["Case", "Fr", "a/d", "ω", "M/(ρd²)", "E/(ρgd³)", "Virial"],
          [0, 6, 6, 6, 6, 6, 0], b_rows)

    tps = load_csv("turning_points")
    tps_sorted = sorted(tps, key=lambda r: float(r["omega"]))
    tp_rows = [
        [r["quantity"].title() + " " + r["kind"], float(r["omega"]), float(r["amplitude"]),
         float(r["froude"]), float(r["value"])]
        for r in tps_sorted
    ]
    table("turningPointsTable",
          ["Turning point", "ω", "a/d", "Fr", "Extremal value"],
          [0, 9, 9, 9, 9], tp_rows)

    branch = load_csv("gravity_branch")
    scalar("maxOmega", float(branch[-1]["omega"]), 4)
    scalar("maxHeight", float(branch[-1]["amplitude"]), 4)

    nc = load_csv("near_crest_cauchy")
    near_10 = next((r for r in nc if float(r["dist"]) == 1e-10), None)
    if near_10 is None:
        raise ValueError("Regenerate near_crest_cauchy.csv with measure.jl for the exact 1e-10 offset.")
    scalar("plainCauchyCrestErr", near_10["err_cauchy"])
    scalar("baryCrestErr", near_10["err_barycentric"])

    dr = load_csv("stokes_drift")
    d_surf = next(r for r in dr if abs(float(r["z0"])) < 1e-6)
    d_bed = next(r for r in dr if abs(float(r["z0"]) + 1.0) < 1e-6)
    scalar("fr125DriftSurface", float(d_surf["drift_exact"]), 6)
    scalar("fr125DriftBed", float(d_bed["drift_exact"]), 6)

    dep = load_csv("depression_summary")
    dep46 = next(r for r in dep if r["case"] == "bo046_fr06")
    scalar("cgDepHeight", float(dep46["height"]), 6)
    scalar("cgDepVirial", dep46["virial"])

    gsw_sp = load_csv("gsw_spectrum")
    scalar("gswHeight", float(gsw_sp[0]["height"]), 6)
    scalar("gswRadK", float(gsw_sp[0]["k_rad"]), 4)

    prec = load_csv("precision_ladder")
    p_rows = [
        [r["type"], int(r["bits"]), sci(r["eps"]), sci(r["babenko_res"]),
         sci(r["virial_res"]), sci(r["amp_err"])]
        for r in prec
    ]
    table("precisionTable",
          ["Precision", "Bits", "Spacing at one", "Babenko residual", "Virial residual", "Amplitude error"],
          [0, 0, 0, 0, 0, 0], p_rows)

    target = DOCS / "numbers.json"
    text = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if not target.exists() or target.read_text(encoding="utf-8") != text:
        target.write_text(text, encoding="utf-8")
    print(f"Wrote {target} ({len(result)} entries)")


def draw_conformal_strip():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.35), constrained_layout=True)

    # Panel (a): physical fluid domain beneath solitary wave
    x = np.linspace(-4.2, 4.2, 240)
    eta = 0.62 * np.cosh(0.55 * x) ** (-2)
    poly = np.vstack([np.column_stack([x, eta]), [[4.2, -1.0], [-4.2, -1.0]]])
    ax1.add_patch(Polygon(poly, facecolor="#DCE7E3", edgecolor="none", alpha=0.75))
    ax1.plot(x, eta, color=hs.NAVY, lw=1.6, label=r"Free surface $z = \eta(x)$")
    ax1.axhline(0.0, color=hs.SLATE, ls="--", lw=0.8)
    ax1.axhline(-1.0, color=hs.INK, lw=1.4)
    # Clustered physical sample points
    u_pts = np.linspace(-np.pi * 0.72, np.pi * 0.72, 19)
    q = 0.25
    xi_pts = 4.2 * (2 / np.pi) * np.arctan(q * np.tan(u_pts / 2))
    eta_pts = 0.62 * np.cosh(0.55 * xi_pts) ** (-2)
    ax1.plot(xi_pts, eta_pts, "o", ms=3.2, mfc="white", mec=hs.WINE, mew=0.9)
    ax1.annotate("", xy=(0.0, 0.62), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="<->", color=hs.WINE, lw=1.0))
    ax1.text(0.22, 0.30, r"$a$", color=hs.WINE, fontsize=9)
    ax1.annotate("", xy=(-3.3, 0.0), xytext=(-3.3, -1.0),
                 arrowprops=dict(arrowstyle="<->", color=hs.INK, lw=0.9))
    ax1.text(-3.05, -0.55, r"$d$", color=hs.INK, fontsize=9)
    ax1.annotate("", xy=(3.0, 0.42), xytext=(1.5, 0.42),
                 arrowprops=dict(arrowstyle="->", color=hs.NAVY, lw=1.1))
    ax1.text(1.75, 0.50, r"$c = \mathrm{Fr}\sqrt{gd}$", color=hs.NAVY, fontsize=8.2)
    ax1.set_xlim(-4.2, 4.2)
    ax1.set_ylim(-1.12, 0.82)
    ax1.set_xticks([-4, -2, 0, 2, 4])
    ax1.set_yticks([-1.0, -0.5, 0.0, 0.5])
    ax1.set_xlabel(r"Physical coordinate $x / d$")
    ax1.set_ylabel(r"Elevation $z / d$")
    ax1.set_title("(a) Physical fluid domain", loc="left")

    # Panel (b): mapped conformal strip -1 <= beta <= 0
    ax2.add_patch(Rectangle((-4.2, -1.0), 8.4, 1.0, facecolor="#DCE7E3", edgecolor="none", alpha=0.75))
    ax2.axhline(0.0, color=hs.NAVY, lw=1.6)
    ax2.axhline(-1.0, color=hs.INK, lw=1.4)
    ax2.axhline(-0.5, color=hs.TEAL, ls=(0, (4, 2)), lw=1.0)
    ax2.plot(xi_pts, np.zeros_like(xi_pts), "o", ms=3.2, mfc="white", mec=hs.WINE, mew=0.9)
    ax2.text(0.0, 0.14, r"Free surface $\beta = 0$ (Möbius nodes)", color=hs.WINE, fontsize=7.8, ha="center")
    ax2.text(0.0, -0.42, r"Streamline $\beta = \beta_0$", color=hs.TEAL, fontsize=8.0, ha="center")
    ax2.text(0.0, -0.88, r"Flat bed $\beta = -d$", color=hs.INK, fontsize=8.0, ha="center")
    ax2.set_xlim(-4.2, 4.2)
    ax2.set_ylim(-1.12, 0.42)
    ax2.set_xticks([-4, -2, 0, 2, 4])
    ax2.set_yticks([-1.0, -0.5, 0.0])
    ax2.set_xlabel(r"Conformal coordinate $\alpha / d$")
    ax2.set_ylabel(r"Stream coordinate $\beta / d$")
    ax2.set_title("(b) Conformal strip", loc="left")

    hs.save(fig, "conformal-strip", DESCRIPTIONS["conformal-strip"])


def draw_solitary_convergence():
    profs = load_csv("gravity_profiles")
    hist = load_csv("solver_history")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.85), constrained_layout=True)

    meta = [
        ("a020", r"$a/d = 0.20$", 0),
        ("a050", r"$a/d = 0.50$", 2),
        ("a075", r"$a/d = 0.75$", 3),
        ("a831", r"$a/d = 0.831$ ($99.8\%$)", 1),
    ]
    for tag, lbl, idx in meta:
        sub = [r for r in profs if r["case"] == tag]
        x = np.array([float(r["x"]) for r in sub])
        ye = np.array([float(r["eta_euler"]) for r in sub])
        ax1.plot(x, ye, color=hs.SERIES[idx], ls=hs.DASHES[idx], lw=1.35, label=lbl)
        if tag == "a075":
            yk = np.array([float(r["eta_kdv"]) for r in sub])
            ax1.plot(x, yk, color=hs.SLATE, ls=":", lw=1.0, label="KdV shape, adjusted width")
    ax1.set_xlim(-6.0, 6.0)
    ax1.set_ylim(-0.02, 0.90)
    ax1.set_xticks([-6, -3, 0, 3, 6])
    ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax1.set_xlabel(r"Horizontal coordinate $x / d$")
    ax1.set_ylabel(r"Elevation $\eta / d$")
    ax1.set_title("(a) Euler solitary profiles", loc="left")
    hs.grid(ax1)

    pet = [r for r in hist if r["method"] == "petviashvili"]
    nwt = [r for r in hist if r["method"] == "newton"]
    ax2.semilogy([int(r["iter"]) for r in pet], [float(r["residual"]) for r in pet],
                 color=hs.NAVY, ls="-", lw=1.35, label="Petviashvili")
    ax2.semilogy([int(r["iter"]) for r in nwt], [float(r["residual"]) for r in nwt],
                 color=hs.WINE, ls="--", marker="o", ms=3.5, mfc="white", lw=1.35, label="Newton–Raphson")
    xmax = max(int(pet[-1]["iter"]) + 2, 12)
    ax2.set_xlim(-1, xmax)
    ax2.set_xticks(np.arange(0, xmax, 50))
    ax2.set_ylim(1e-16, 1e1)
    ax2.set_yticks([1e-15, 1e-10, 1e-5, 1e0])
    ax2.set_xlabel("Iteration count")
    ax2.set_ylabel(r"Babenko residual $\|B\|_\infty$")
    ax2.set_title(r"(b) Convergence at $\mathrm{Fr} = 1.25$", loc="left")
    hs.grid(ax2)

    handles1, labels1 = ax1.get_legend_handles_labels()
    handles2, labels2 = ax2.get_legend_handles_labels()
    fig.legend(handles1 + handles2, labels1 + labels2, loc="outside upper center", ncol=4)
    hs.save(fig, "solitary-convergence", DESCRIPTIONS["solitary-convergence"])


def draw_mobius_efficiency():
    rows = load_csv("mobius_efficiency")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.85), constrained_layout=True)

    panels = [
        (ax1, "0.900", [("1.000", r"$q = 1$ (uniform)", 0), ("0.250", r"$q = 0.25$", 2), ("0.080", r"$q = 0.08$", 1)],
         r"(a) Steep wave $\omega = 0.90$"),
        (ax2, "0.983", [("1.000", r"$q = 1$ (uniform)", 0), ("0.100", r"$q = 0.10$", 3), ("0.020", r"$q = 0.02$", 4)],
         r"(b) Near-limiting $\omega = 0.983$"),
    ]
    for ax, om_str, q_meta, title in panels:
        for q_str, lbl, idx in q_meta:
            sub = sorted([r for r in rows if r["omega"] == om_str and r["q"] == q_str],
                         key=lambda r: int(r["N"]))
            Ns = [int(r["N"]) for r in sub]
            expected = [256, 384, 512, 768, 1024, 1536, 2048]
            if om_str == "0.900":
                expected.insert(0, 128)
            if Ns != expected:
                raise ValueError(f"Incomplete resolution sweep for omega={om_str}, q={q_str}: {Ns}")
            errs = [float(r["amp_err"]) for r in sub]
            ax.semilogy(Ns, errs, color=hs.SERIES[idx], ls=hs.DASHES[idx],
                        marker=hs.MARKERS[idx], ms=3.8, mfc="white", label=lbl)
        ax.set_xlim(100, 2150)
        ax.set_xticks([256, 768, 1280, 1792])
        ax.set_ylim(6e-17, 1.0)
        ax.set_yticks([1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 1.0])
        ax.set_xlabel(r"Total nodes $N$")
        ax.set_title(title, loc="left")
        hs.grid(ax)
    ax1.set_ylabel(r"Amplitude error $|a - a_{\mathrm{ref}}|/d$")

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    seen, hs_all, ls_all = set(), [], []
    for h, l in list(zip(h1, l1)) + list(zip(h2, l2)):
        if l not in seen:
            seen.add(l)
            hs_all.append(h)
            ls_all.append(l)
    fig.legend(hs_all, ls_all, loc="outside upper center", ncol=3)
    hs.save(fig, "mobius-efficiency", DESCRIPTIONS["mobius-efficiency"])


def draw_turning_points_and_animation():
    br = load_csv("gravity_branch")
    tps = load_csv("turning_points")

    om = np.array([float(r["omega"]) for r in br])
    fr = np.array([float(r["froude"]) for r in br])
    en = np.array([float(r["energy"]) for r in br])
    im = np.array([float(r["impulse"]) for r in br])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.25), constrained_layout=True)

    ax1.plot(om, fr, color=hs.NAVY, lw=1.45, label=r"$\mathrm{Fr}(\omega)$")
    for tp in tps:
        if tp["quantity"] == "froude":
            m = "o" if tp["kind"] == "maximum" else "s"
            col = hs.WINE if tp["kind"] == "maximum" else hs.TEAL
            lbl = r"$\mathrm{Fr}$ max" if tp["kind"] == "maximum" else r"$\mathrm{Fr}$ min"
            ax1.plot(float(tp["omega"]), float(tp["froude"]), marker=m, ms=5.0,
                     mfc="white", mec=col, mew=1.2, ls="none", label=lbl)
    ax1.axhline(1.2908904558, color=hs.SLATE, ls=":", lw=0.9, label=r"Limiting $\mathrm{Fr}$")
    ax1.set_xlim(0.75, 1.005)
    ax1.set_xticks([0.75, 0.80, 0.85, 0.90, 0.95, 1.00])
    ax1.set_ylim(1.274, 1.2952)
    ax1.set_yticks([1.275, 1.280, 1.285, 1.290, 1.295])
    ax1.set_xlabel(r"Crest parameter $\omega$")
    ax1.set_ylabel(r"Froude number $\mathrm{Fr}$")
    ax1.set_title("(a) Speed folds", loc="left")
    hs.grid(ax1)

    ax2.plot(om, en, color=hs.WINE, lw=1.45, label=r"Energy $E$")
    ax2.plot(om, im / 2.6, color=hs.TEAL, ls="--", lw=1.35, label=r"Impulse $I / 2.6$")
    for tp in tps:
        if tp["quantity"] == "energy":
            m = "o" if tp["kind"] == "maximum" else "s"
            ax2.plot(float(tp["omega"]), float(tp["value"]), marker=m, ms=4.8,
                     mfc="white", mec=hs.WINE, mew=1.1, ls="none", label="Energy max" if tp["kind"] == "maximum" else "Energy min")
        elif tp["quantity"] == "impulse":
            m = "^" if tp["kind"] == "maximum" else "v"
            ax2.plot(float(tp["omega"]), float(tp["value"]) / 2.6, marker=m, ms=4.8,
                     mfc="white", mec=hs.TEAL, mew=1.1, ls="none", label="Impulse max" if tp["kind"] == "maximum" else "Impulse min")
    ax2.set_xlim(0.75, 1.005)
    ax2.set_xticks([0.75, 0.80, 0.85, 0.90, 0.95, 1.00])
    ax2.set_ylim(0.928, 1.018)
    ax2.set_yticks([0.94, 0.96, 0.98, 1.00])
    ax2.set_xlabel(r"Crest parameter $\omega$")
    ax2.set_ylabel("Dimensionless invariant")
    ax2.set_title("(b) Energy and impulse extrema", loc="left")
    hs.grid(ax2)

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    # Pair the two speed lines and the two speed markers in adjacent legend columns.
    fig.legend([h1[0], h1[-1], *h1[1:-1], *h2], [l1[0], l1[-1], *l1[1:-1], *l2],
               loc="outside upper center", ncol=5, columnspacing=1.0, handlelength=1.7)
    hs.save(fig, "turning-points", DESCRIPTIONS["turning-points"])

    # Synchronized animation GIF + 4-panel static key-frame montage SVG
    anim_rows = load_csv("branch_animation")
    frame_ids = sorted({int(r["frame"]) for r in anim_rows})
    frames_data = {}
    for fid in frame_ids:
        sub = [r for r in anim_rows if int(r["frame"]) == fid]
        frames_data[fid] = (
            float(sub[0]["omega"]),
            float(sub[0]["amplitude"]),
            float(sub[0]["froude"]),
            np.array([float(r["x"]) for r in sub]),
            np.array([float(r["eta"]) for r in sub]),
        )

    # Static 4-panel key-frame SVG for manual PDF & reduced-motion web views
    key_ids = [frame_ids[0], frame_ids[len(frame_ids) // 3], frame_ids[2 * len(frame_ids) // 3], frame_ids[-1]]
    fig_m, axes = plt.subplots(1, 4, figsize=(hs.WIDTH, 1.85), sharey=True, constrained_layout=True)
    panel_tags = ["(a)", "(b)", "(c)", "(d)"]
    for ax, tag, fid in zip(axes, panel_tags, key_ids):
        om_f, a_f, fr_f, xf, yf = frames_data[fid]
        ax.fill_between(xf, 0.0, yf, color="#DCE7E3", alpha=0.8)
        ax.plot(xf, yf, color=hs.NAVY, lw=1.35)
        ax.set_xlim(-3.5, 3.5)
        ax.set_xticks([-3, 0, 3])
        ax.set_ylim(0.0, 0.98)
        ax.set_yticks([0.0, 0.4, 0.8])
        ax.set_xlabel(r"$x/d$")
        ax.set_title(f"{tag} $\\omega={om_f:.3f}$", loc="left", fontsize=8.3)
        ax.text(0.0, 0.88, f"$a/d={a_f:.3f}$", ha="center", fontsize=7.2, color=hs.WINE)
        hs.grid(ax)
    axes[0].set_ylabel(r"$\eta/d$")
    hs.save(fig_m, "anim-branch-steepening", DESCRIPTIONS["anim-branch-steepening"])

    # Animated GIF (ping-pong smooth steepening along branch)
    pil_frames = []
    seq = frame_ids + list(reversed(frame_ids[1:-1]))
    for fid in seq:
        om_f, a_f, fr_f, xf, yf = frames_data[fid]
        fig_g, (ag1, ag2) = plt.subplots(1, 2, figsize=(5.8, 2.35), dpi=130, constrained_layout=True)
        fig_g.patch.set_facecolor(hs.PAPER)
        for ag in (ag1, ag2):
            ag.set_facecolor(hs.PAPER)
        ag1.fill_between(xf, 0.0, yf, color="#DCE7E3", alpha=0.85)
        ag1.plot(xf, yf, color=hs.NAVY, lw=1.6)
        ag1.set_xlim(-3.8, 3.8)
        ag1.set_ylim(0.0, 0.90)
        ag1.set_xlabel(r"Horizontal coordinate $x/d$")
        ag1.set_ylabel(r"Elevation $\eta/d$")
        ag1.set_title(f"Crest $a/d = {a_f:.4f}$", loc="left")
        hs.grid(ag1)

        ag2.plot(om, fr, color=hs.SLATE, lw=1.0)
        ag2.plot(om_f, fr_f, "o", ms=6.0, mfc=hs.WINE, mec=hs.INK, mew=0.8)
        ag2.set_xlim(0.0, 1.02)
        ag2.set_ylim(1.01, 1.31)
        ag2.set_xlabel(r"Crest parameter $\omega$")
        ag2.set_ylabel(r"Froude number $\mathrm{Fr}$")
        ag2.set_title(f"$\\omega = {om_f:.4f}$, $\\mathrm{{Fr}} = {fr_f:.5f}$", loc="left")
        hs.grid(ag2)

        buf = io.BytesIO()
        fig_g.savefig(buf, format="png", dpi=130)
        plt.close(fig_g)
        buf.seek(0)
        pil_frames.append(Image.open(buf).convert("P", palette=Image.ADAPTIVE))

    gif_path = DOCS / "figures" / "anim-branch-steepening.gif"
    pil_frames[0].save(gif_path, save_all=True, append_images=pil_frames[1:],
                       duration=110, loop=0, optimize=True)
    print(f"Wrote {gif_path} ({len(pil_frames)} frames)")


def draw_subsurface_kinematics():
    fld = load_csv("subsurface_field")
    sls = load_csv("streamlines")
    nc = load_csv("near_crest_cauchy")

    nx = max(int(r["ix"]) for r in fld)
    nz = max(int(r["iz"]) for r in fld)
    X = np.zeros((nz, nx))
    Z = np.zeros((nz, nx))
    S = np.zeros((nz, nx))
    for r in fld:
        i = int(r["iz"]) - 1
        j = int(r["ix"]) - 1
        X[i, j] = float(r["x"])
        Z[i, j] = float(r["z"])
        S[i, j] = float(r["speed_ratio"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.55), constrained_layout=True)

    pcm = ax1.pcolormesh(X, Z, S, shading="gouraud", cmap="cavity", vmin=0.0, vmax=0.55, rasterized=True)
    for lvl in sorted({r["level"] for r in sls}, key=float):
        sub = [r for r in sls if r["level"] == lvl]
        xs = [float(r["x"]) for r in sub]
        zs = [float(r["z"]) for r in sub]
        lw = 1.4 if float(lvl) in (0.0, -1.0) else 0.75
        col = hs.INK if float(lvl) in (0.0, -1.0) else hs.SLATE
        ax1.plot(xs, zs, color=col, lw=lw)
    cbar = fig.colorbar(pcm, ax=ax1, shrink=0.88, pad=0.03)
    cbar.set_label(r"Speed $|(u,w)|/c$")
    ax1.set_xlim(-4.2, 4.2)
    ax1.set_xticks([-4, -2, 0, 2, 4])
    ax1.set_ylim(-1.02, 0.66)
    ax1.set_yticks([-1.0, -0.5, 0.0, 0.5])
    ax1.set_xlabel(r"Horizontal coordinate $x/d$")
    ax1.set_ylabel(r"Vertical coordinate $z/d$")
    ax1.set_title(r"(a) Speed and streamlines ($\mathrm{Fr} = 1.25$)", loc="left")

    dist = np.array([float(r["dist"]) for r in nc])
    ec = np.array([float(r["err_cauchy"]) for r in nc])
    eb = np.array([float(r["err_barycentric"]) for r in nc])
    ax2.loglog(dist, ec, color=hs.WINE, ls="--", marker="s", ms=3.0, markevery=3, mfc="white",
               label="Plain Cauchy")
    ax2.loglog(dist, eb, color=hs.NAVY, ls="-", marker="o", ms=3.0, markevery=3, mfc="white",
               label="Gaussian barycentric")
    ax2.set_xlim(7e-13, 1.0)
    ax2.set_xticks([1e-12, 1e-9, 1e-6, 1e-3, 1e0])
    ax2.set_ylim(6e-17, 1e11)
    ax2.set_yticks([1e-15, 1e-10, 1e-5, 1e0, 1e5, 1e10])
    ax2.set_xlabel(r"Distance below crest $(a - z)/d$")
    ax2.set_ylabel(r"Velocity error $|W - W_{\mathrm{conf}}|$")
    ax2.set_title("(b) Near-crest boundary error", loc="left")
    hs.grid(ax2)

    h2, l2 = ax2.get_legend_handles_labels()
    fig.legend(h2, l2, loc="outside upper center", ncol=2)
    hs.save(fig, "subsurface-kinematics", DESCRIPTIONS["subsurface-kinematics"])


def draw_stokes_drift():
    orbs = load_csv("particle_orbits")
    dr = load_csv("stokes_drift")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.85), constrained_layout=True)

    ax1.axhline(-1.0, color=hs.MIST, lw=0.95, zorder=0.5)
    z_lvls = ["0.00", "-0.25", "-0.50", "-0.75", "-1.00"]
    for idx, zl in enumerate(z_lvls):
        sub = [r for r in orbs if r["z0"] == zl]
        xs = [float(r["x"]) for r in sub]
        zs = [float(r["z"]) for r in sub]
        ax1.plot(xs, zs, color=hs.SERIES[idx], ls=hs.DASHES[idx], lw=1.35, label=f"$z_0/d = {float(zl):.2f}$")
        ax1.plot(xs[0], zs[0], "o", ms=3.2, mfc="white", mec=hs.SERIES[idx], mew=0.9)
        ax1.plot(xs[-1], zs[-1], "s", ms=3.2, mfc=hs.SERIES[idx], mec=hs.INK, mew=0.5)
    ax1.set_xlim(-0.15, 2.65)
    ax1.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
    ax1.set_ylim(-1.08, 0.68)
    ax1.set_yticks([-1.0, -0.5, 0.0, 0.5])
    ax1.set_xlabel(r"Laboratory displacement $x/d$")
    ax1.set_ylabel(r"Vertical position $z/d$")
    ax1.set_title("(a) Lagrangian orbits", loc="left")
    hs.grid(ax1)

    z0 = np.array([float(r["z0"]) for r in dr])
    de = np.array([float(r["drift_exact"]) for r in dr])
    ax2.plot(de, z0, color=hs.NAVY, lw=1.5, label="Conformal integral")
    rk = np.array([float(r["drift_rk4"]) for r in dr])
    for where, marker, col, label in (
        (z0 < 0, "o", hs.WINE, "RK4 in (x, z)"),
        (z0 == 0, "D", hs.TEAL, "Surface RK4 in x"),
    ):
        keep = where & np.isfinite(rk)
        ax2.plot(rk[keep], z0[keep], marker, ms=4.6, mfc="white", mec=col, mew=1.1,
                 ls="none", label=label)
    ax2.set_xlim(1.70, 2.50)
    ax2.set_xticks([1.75, 2.00, 2.25, 2.50])
    ax2.set_ylim(-1.05, 0.05)
    ax2.set_yticks([-1.0, -0.75, -0.5, -0.25, 0.0])
    ax2.set_xlabel(r"Net Stokes drift $\Delta x_S / d$")
    ax2.set_ylabel(r"Undisturbed level $z_0 / d$")
    ax2.set_title("(b) Depth profile of Stokes drift", loc="left")
    hs.grid(ax2)

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    fig.legend(h1 + h2, l1 + l2, loc="outside upper center", ncol=4)
    hs.save(fig, "stokes-drift", DESCRIPTIONS["stokes-drift"])


def draw_depression_waves():
    profs = load_csv("depression_profiles")
    summ = {r["case"]: r for r in load_csv("depression_summary")}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.85), constrained_layout=True)

    meta = [
        ("bo046_fr06", r"$\mathrm{Bo}=0.46,\,\mathrm{Fr}=-0.6$", 0),
        ("bo040_fr06", r"$\mathrm{Bo}=0.40,\,\mathrm{Fr}=-0.6$", 2),
        ("bo036_fr07", r"$\mathrm{Bo}=0.36,\,\mathrm{Fr}=-0.7$", 3),
        ("bo034_fr075", r"$\mathrm{Bo}=0.34,\,\mathrm{Fr}=-0.75$", 1),
    ]
    for tag, lbl, idx in meta:
        sub = [r for r in profs if r["case"] == tag]
        x = np.array([float(r["x"]) for r in sub])
        y = np.array([float(r["eta"]) for r in sub])
        xm = np.concatenate([-x[:0:-1], x])
        ym = np.concatenate([y[:0:-1], y])
        ax1.plot(xm, ym, color=hs.SERIES[idx], ls=hs.DASHES[idx], lw=1.35, label=lbl)
        # Preserve gaps at censored samples and at zero crossings between samples.
        tail = np.where(np.abs(y) > 1e-13, np.abs(y), np.nan)
        crossings = np.flatnonzero(np.signbit(y[:-1]) != np.signbit(y[1:])) + 1
        ax2.semilogy(np.insert(x, crossings, np.nan), np.insert(tail, crossings, np.nan),
                     color=hs.SERIES[idx], ls=hs.DASHES[idx], lw=1.3)
    ax1.axhline(0.0, color=hs.SLATE, ls=":", lw=0.8)
    ax1.set_xlim(-6.0, 6.0)
    ax1.set_xticks([-6, -3, 0, 3, 6])
    ax1.set_ylim(-0.70, 0.12)
    ax1.set_yticks([-0.6, -0.4, -0.2, 0.0])
    ax1.set_xlabel(r"Horizontal coordinate $x/d$")
    ax1.set_ylabel(r"Elevation $\eta/d$")
    ax1.set_title("(a) Depression solitary profiles", loc="left")
    hs.grid(ax1)

    ax2.set_xlim(1.5, 16.5)
    ax2.set_xticks([2, 6, 10, 14])
    ax2.set_ylim(1e-13, 1.0)
    ax2.set_yticks([1e-12, 1e-9, 1e-6, 1e-3, 1e0])
    ax2.set_xlabel(r"Horizontal coordinate $x/d$")
    ax2.set_ylabel(r"Tail magnitude $|\eta(x)|/d$")
    ax2.set_title("(b) Asymptotic tail decay", loc="left")
    hs.grid(ax2)

    h1, l1 = ax1.get_legend_handles_labels()
    fig.legend(h1, l1, loc="outside upper center", ncol=2)
    hs.save(fig, "depression-waves", DESCRIPTIONS["depression-waves"])


def draw_generalized_wave():
    prof = load_csv("gsw_profile")
    spec = load_csv("gsw_spectrum")

    x = np.array([float(r["x"]) for r in prof])
    y = np.array([float(r["eta"]) for r in prof])
    xm = np.concatenate([-x[:0:-1], x])
    ym = np.concatenate([y[:0:-1], y])

    k = np.array([float(r["k"]) for r in spec])
    amp = np.array([float(r["amp"]) for r in spec])
    k_rad = float(spec[0]["k_rad"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), constrained_layout=True)

    ax1.plot(xm, ym, color=hs.NAVY, lw=1.2)
    ax1.axhline(0.0, color=hs.SLATE, ls=":", lw=0.8)
    ax1.set_xlim(-18.0, 18.0)
    ax1.set_xticks([-15, -10, -5, 0, 5, 10, 15])
    ax1.set_ylim(-0.08, 0.44)
    ax1.set_yticks([0.0, 0.1, 0.2, 0.3, 0.4])
    ax1.set_xlabel(r"Horizontal coordinate $x/d$")
    ax1.set_ylabel(r"Elevation $\eta/d$")
    ax1.set_title(r"(a) Profile ($\mathrm{Fr}=1.2,\,\mathrm{Bo}=0.25$)", loc="left")
    hs.grid(ax1)

    ax2.semilogy(k, amp, color=hs.NAVY, lw=1.25, label="Fourier modes")
    peak = np.argmax(amp)
    ax2.plot(k[peak], amp[peak], "o", ms=4.5, mfc="white", mec=hs.TEAL, zorder=4,
             label=rf"Ripple peak $k = {k[peak]:.3f}$")
    ax2.axvline(k_rad, color=hs.WINE, ls="--", lw=1.1, label=rf"Linear root $k = {k_rad:.3f}$")
    ax2.set_xlim(0.0, 15.0)
    ax2.set_xticks([0, 3, 6, 9, 12, 15])
    ax2.set_ylim(1e-16, 1.0)
    ax2.set_yticks([1e-15, 1e-10, 1e-5, 1e0])
    ax2.set_xlabel(r"Wavenumber $k d$")
    ax2.set_ylabel(r"Modal amplitude $|\hat{\eta}_k|$")
    ax2.set_title("(b) Spectrum in the strip", loc="left")
    hs.grid(ax2)

    h2, l2 = ax2.get_legend_handles_labels()
    fig.legend(h2, l2, loc="outside upper center", ncol=3)
    hs.save(fig, "generalized-wave", DESCRIPTIONS["generalized-wave"])


def draw_precision_ladder():
    rows = load_csv("precision_ladder")
    bits = [int(r["bits"]) for r in rows]
    labels = [r["type"].replace(" (192-bit)", "\n(192-bit)") for r in rows]
    eps_v = [float(r["eps"]) for r in rows]
    res_v = [float(r["babenko_res"]) for r in rows]
    vir_v = [float(r["virial_res"]) for r in rows]
    err_v = [float(r["amp_err"]) for r in rows]

    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.55), constrained_layout=True)
    x = np.arange(len(bits))
    ax.semilogy(x, eps_v, color=hs.SLATE, ls=":", lw=1.1, label="Spacing eps(T)")
    ax.semilogy(x, res_v, color=hs.NAVY, ls="-", marker="o", ms=4.5, mfc="white", label="Babenko residual")
    ax.semilogy(x, vir_v, color=hs.TEAL, ls="--", marker="s", ms=4.5, mfc="white", label="Starr virial residual")
    ax.semilogy(x, err_v, color=hs.WINE, ls="-.", marker="^", ms=4.5, mfc="white", markevery=[0, 1, 2], label="Error vs 34-digit reference")
    ax.plot(x[-1], err_v[-1], "v", ms=5.0, color=hs.WINE, label=r"Display floor $10^{-34}$")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(1e-62, 1e-3)
    ax.set_ylabel("Magnitude")
    ax.set_title(r"Multi-precision convergence at $\mathrm{Fr} = 1.066365888477383$", loc="left")
    hs.grid(ax)
    fig.legend(loc="outside upper center", ncol=3)
    hs.save(fig, "precision-ladder", DESCRIPTIONS["precision-ladder"])


if __name__ == "__main__":
    build_numbers()
    draw_conformal_strip()
    draw_solitary_convergence()
    draw_mobius_efficiency()
    draw_turning_points_and_animation()
    draw_subsurface_kinematics()
    draw_stokes_drift()
    draw_depression_waves()
    draw_generalized_wave()
    draw_precision_ladder()
    print("All 10 SVGs and synchronized branch-steepening animation built cleanly.")
