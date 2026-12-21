"""Regenerate the 12 manuscript radar plots from the 14 original metrics."""

from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.transforms import Affine2D
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parent
ORDER = [
    ("M3GNet", "MP-2021.2.8"),
    ("CHGNet", "MPTrj"),
    ("MACE", "MPTrj + sAlex (MPA-0)"),
    ("M3GNet-MatPES", "MatPES-PBE"),
    ("TensorNet-MatPES", "MatPES-PBE"),
    ("MACE-MatPES", "MatPES-PBE (fine-tuned)"),
    ("MatterSim", "MatterSim dataset"),
    ("UMA", "OMat24 + OC20 + others"),
    ("Orb", "OMat24 (AIMD subset)"),
    ("DPA4", "OMat24"),
    ("GRACE", "sAlex + MPTrj (fine-tuned)"),
    ("MACE-OMAT", "OMat24"),
]
FPS = [f for f, _ in ORDER]


def load_metrics(folder):
    """Use the published, rounded axis limits and the unrounded NEB input values."""
    meta = pd.read_csv(folder / "axes.csv", index_col="axis")
    raw = pd.read_csv(folder / "metrics.csv", index_col="fp", float_precision="round_trip")
    raw.columns = raw.columns.astype(int)
    if (
        list(meta.index) != list(range(1, 15))
        or list(raw.columns) != list(meta.index)
        or len(raw) != 12
        or set(raw.index) != set(FPS)
    ):
        raise ValueError("Fig. 12 requires 14 ordered axes and the 12 manuscript models.")
    raw = raw.loc[FPS]
    span = meta.best_limit - meta.worst_limit
    if (span == 0).any() or set(meta.index[span < 0]) != {3, 4, 10, 11, 13}:
        raise ValueError("Check the direction of the axis limits.")
    # A negative span reverses a smaller-is-better metric.
    scores = (raw - meta.worst_limit) / span
    if not np.isfinite(scores.to_numpy()).all() or ((scores < 0) | (scores > 1)).any().any():
        raise ValueError("A metric is missing or outside the manuscript limits.")
    radii = 0.1 + 0.9 * scores
    return meta, radii, radii.median(axis=0).to_numpy()


def render(out):
    out.mkdir(exist_ok=True, parents=True)
    meta, RAD, med = load_metrics(ROOT / "data")
    RAD.to_csv(out / "model_radii.csv")
    meta.assign(median_radius=med).to_csv(out / "axis_summary.csv")
    available = {f.name for f in font_manager.fontManager.ttflist}
    font = next((name for name in ("Arial", "Liberation Sans") if name in available), "DejaVu Sans")
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [font],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "mathtext.fontset": "custom",
            "mathtext.rm": font,
            "savefig.bbox": None,
            "text.usetex": False,
        }
    )
    FS_NAME, FS_TITLE, FS_SUB, FS_SPOKE = 7.8, 8.3, 6.75, 6.75
    if font == "DejaVu Sans":
        # Allow room for the wider glyphs on systems without Arial or Liberation Sans.
        FS_NAME, FS_TITLE, FS_SUB, FS_SPOKE = 6.55, 7.4, 6.1, 6.4
    C = {
        "Force": "#2F6FB5",
        "Phase stability": "#A77919",
        "Elemental ordering": "#6B4A12",
        "NEB": "#288F6C",
    }
    INK, INK2, GRID, FPC, CARD = "#1f1f1f", "#5f5f5f", "#cfcfcf", "#2B3A55", "#F5F6F8"
    LW_FP, LW_MED, LW_GRID = 0.9, 0.6, 0.5

    R0 = 0.10

    def scale_label(axis, worst, best):
        if axis in (4, 13):
            unit = " eV/Å" if axis == 4 else " eV"
            return f"{worst:g} → {best:g}{unit}"
        if axis == 11:
            return f"{worst:g} → {best:g} of 154"
        unit = "" if axis == 9 else "%"
        return f"{worst:g}{unit} → {best:g}{unit}"

    SCALE = {
        axis: scale_label(axis, row.worst_limit, row.best_limit) for axis, row in meta.iterrows()
    }
    # ---- canvas / geometry
    n = 14
    OFFSET = np.pi / n
    th = np.pi / 2 + OFFSET + np.arange(n) * 2 * np.pi / n
    DPI = 600
    WPX, HPX = 4040, 4960
    W_CM, H_CM = WPX / DPI * 2.54, HPX / DPI * 2.54
    fig = plt.figure(figsize=(WPX / DPI, HPX / DPI), dpi=DPI)

    def place(x, ytop, d):
        return fig.add_axes(
            [x / W_CM, 1 - (ytop + d) / H_CM, d / W_CM, d / H_CM], projection="polar"
        )

    def fx(x):
        return x / W_CM

    def fy(y):
        return 1 - y / H_CM

    def base(ax, ring_w):
        ax.set_ylim(0, 1.16)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.spines["polar"].set_visible(False)
        ax.grid(False)
        ax.patch.set_alpha(0)
        tt = np.r_[th, th[0]]
        for q in (0.25, 0.5, 0.75, 1.0):
            ax.plot(tt, np.full_like(tt, R0 + (1 - R0) * q), color=GRID, lw=LW_GRID, zorder=0)
        ax.plot(
            tt, np.full_like(tt, R0), color="#b5b5b5", lw=LW_GRID, zorder=0
        )  # inner ring = worst end
        for t in th:
            ax.plot([t, t], [R0, 1], color=GRID, lw=LW_GRID, zorder=0)
        step = 2 * np.pi / n
        for g in C:
            idx = [i for i, k in enumerate(meta.index) if meta.loc[k, "task"] == g]
            a0, a1 = th[idx[0]] - 0.42 * step, th[idx[-1]] + 0.42 * step
            t = np.linspace(a0, a1, 60)
            ax.plot(t, np.full_like(t, 1.10), color=C[g], lw=ring_w, solid_capstyle="butt")
        ax.plot(tt, np.r_[med, med[0]], color=INK2, lw=LW_MED, ls=(0, (3, 2)), zorder=2)

    # ---- key
    KD = 4.6
    KCY = 3.10
    ax = place((W_CM - KD) / 2, KCY - KD / 2, KD)
    base(ax, ring_w=3.0)
    WRAP = {
        1: "Highly accurate force predictions (|Δ|F|| < 0.01 eV/Å)",
        2: "Joint force magnitude-angle accuracy\n(|Δ|F|| < 0.01 eV/Å & Δθ < 1°)",
        3: "Large-force-error atoms\n(|Δ|F|| > 1 eV/Å)",
        4: "Force errors on FE atoms\n(Δ|F| MAE)",
        6: "Within-phase hull-minimum\nagreement",
        12: "Energy-profile shape\nagreement",
    }

    def unwrap(v):  # a line ending in "-" is a hyphen break, otherwise a space
        out = ""
        for ln in v.split("\n"):
            out += ln if (not out or out.endswith("-")) else " " + ln
        return out

    for k, v in WRAP.items():  # wrapped text must be the CSV name exactly
        assert unwrap(v) == meta.loc[k, "metric"], (k, v)
    LINE_H = 0.2893  # cm per 7.8 pt line at linespacing 1.12 (measured bbox height / lines)
    KCX, RING_R = W_CM / 2, 1.10 / 1.16 * KD / 2
    RING_HW = 3.0 / 72 * 2.54 / 2
    RING_MARGIN = 0.12

    def ring_inner_x(
        y,
    ):  # x of the ring's outer edge on the left side at height y (None above/below the ring)
        dy = abs(KCY - y)
        r = RING_R + RING_HW
        return None if dy >= r else KCX - np.sqrt(r * r - dy * dy)

    TOP1, TOP5 = 0.106, 3.886
    GAP45 = 0.10
    CAP = {1: 8.0, 2: 7.006, 3: 6.318, 4: 6.073}
    nl = {k: WRAP[k].count("\n") + 2 for k in (1, 2, 3, 4)}
    G = (TOP5 - GAP45 - TOP1 - LINE_H * sum(nl.values())) / 3
    # equalise the visible (ink) gaps: measured ink-minus-box offsets are 0.054, 0.054 and 0.084 cm for gaps 1-2, 2-3, 3-4
    OFF = [0.054, 0.054, 0.084]
    E = G + sum(OFF) / 3
    GAPS = [E - o for o in OFF]
    POS, y = {}, TOP1
    for k in (1, 2, 3, 4):
        ys = [y + i * LINE_H for i in range(nl[k] + 1)]
        xs = [ring_inner_x(v) for v in ys]
        xs = [v for v in xs if v is not None]
        POS[k] = [min([CAP[k]] + [v - RING_MARGIN for v in xs]), y, "right", "top"]
        y += nl[k] * LINE_H + (GAPS[k - 1] if k < 4 else 0)
    POS[6] = [6.855, 4.604, "right", "top"]

    for i, k in enumerate(meta.index):
        t = th[i]
        cx, cy = np.cos(t), np.sin(t)
        ha = "left" if cx > 0 else "right"
        va = "bottom" if cy > 0.9 else ("top" if cy < -0.9 else "center")
        g = meta.loc[k, "task"]
        txt = f"{k}. {WRAP.get(k, meta.loc[k, 'metric'])}\n{SCALE[k]}"
        if k in POS:
            x_cm, y_cm, ha, va = POS[k]
            ax.text(
                fx(x_cm),
                fy(y_cm),
                txt,
                transform=fig.transFigure,
                ha=ha,
                va=va,
                fontsize=FS_NAME,
                color=C[g],
                linespacing=1.12,
            )
        else:
            ax.text(t, 1.25, txt, ha=ha, va=va, fontsize=FS_NAME, color=C[g], linespacing=1.12)
    for g in C:
        idx = [i for i, k in enumerate(meta.index) if meta.loc[k, "task"] == g]
        tm = (th[idx[0]] + th[idx[-1]]) / 2
        rot = np.degrees(tm) - 90 + (180 if np.sin(tm) < 0 else 0)
        lab = {
            "Phase stability": "Phase\nstability",
            "Elemental ordering": "Elemental\nordering",
        }.get(g, g)
        ax.text(
            tm,
            0.88 if "\n" in lab else 0.93,
            lab,
            linespacing=0.95,
            ha="center",
            va="center",
            fontsize=FS_NAME,
            fontweight="bold",
            color=C[g],
            rotation=rot,
            rotation_mode="anchor",
            bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.9),
            zorder=6,
        )
    # Place the boxed legend in page points measured from the top left.
    page_w, page_h = fig.get_size_inches() * 72
    LEG_H = 87.4
    page = Affine2D().scale(1 / page_w, -1 / page_h).translate(0, 1) + fig.transFigure
    DXL = page_w - 2.2 - 76.2 - 2.2  # 2.2 pt margin
    frame = FancyBboxPatch(
        (2.2 + DXL, 2.2),
        76.2,
        LEG_H,
        transform=page,
        boxstyle="round,pad=0,rounding_size=3",
        facecolor="white",
        edgecolor="#c9cdd3",
        linewidth=0.55,
        zorder=6,
    )
    frame.set_gid("reference_legend_frame")
    fig.add_artist(frame)

    def legend_text(text, x, y):
        fig.text(
            x + DXL,
            y,
            text,
            transform=page,
            ha="left",
            va="center",
            fontsize=FS_NAME,
            color=INK,
            linespacing=1.08,
            zorder=8,
        )

    def line_sample(y, colour, width, style):
        fig.add_artist(
            plt.Line2D(
                [6.0 + DXL, 24.6 + DXL],
                [y, y],
                transform=page,
                color=colour,
                linewidth=width,
                linestyle=style,
                solid_capstyle="butt",
                zorder=7,
            )
        )

    line_sample(12, FPC, LW_FP, "-")
    legend_text("FP", 28.0, 12)
    line_sample(30, INK2, LW_MED, (0, (3, 2)))
    legend_text("Median of the\n12 FPs", 28.0, 30)
    legend_text("Outer ring = best", 6.0, 50)
    legend_text("Inner ring = worst", 6.0, 61)
    legend_text("Ranges:\nworst → best", 6.0, 76.2)
    # ---- 4 x 3 cards
    GAP = 0.42
    CW = (W_CM - 0.1 - 3 * GAP) / 4
    CH = 4.55
    T0 = 6.45
    PD = 3.30
    for j, (fp, sub) in enumerate(ORDER):
        r, c = divmod(j, 4)
        x0 = 0.05 + c * (CW + GAP)
        y0 = T0 + r * (CH + GAP)
        fig.patches.append(
            FancyBboxPatch(
                (fx(x0), fy(y0 + CH)),
                CW / W_CM,
                CH / H_CM,
                boxstyle="round,pad=0,rounding_size=0.012",
                transform=fig.transFigure,
                fc=CARD,
                ec="#E3E6EB",
                lw=0.5,
                zorder=-5,
            )
        )
        cx = x0 + CW / 2
        fig.text(
            fx(cx),
            fy(y0 + 0.10),
            fp,
            ha="center",
            va="top",
            fontsize=FS_TITLE,
            fontweight="bold",
            color=INK,
        )
        fig.text(fx(cx), fy(y0 + 0.44), sub, ha="center", va="top", fontsize=FS_SUB, color=INK2)
        ay = y0 + 0.73 + 0.24  # spoke-number clearance above the axes box
        ax = place(cx - PD / 2, ay, PD)
        base(ax, ring_w=2.0)
        v = RAD.loc[fp].to_numpy()
        tt = np.r_[th, th[0]]
        ax.fill(tt, np.r_[v, v[0]], color=FPC, alpha=0.16, lw=0, zorder=3)
        ax.plot(tt, np.r_[v, v[0]], color=FPC, lw=LW_FP, zorder=4)
        ax.scatter(th, v, s=3.5, color=FPC, zorder=5, edgecolors="white", linewidths=0.3)
        for i, t in enumerate(th):
            ax.text(
                t,
                1.25,
                str(i + 1),
                ha="center",
                va="center",
                fontsize=FS_SPOKE,
                color=C[meta.iloc[i].task],
                fontweight="bold",
            )

    for suffix in ("png", "pdf", "svg"):
        fig.savefig(out / f"Figure_12.{suffix}", dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"Wrote Figure_12 (PNG, PDF and SVG) using {font}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "generated")
    render(parser.parse_args().out)
