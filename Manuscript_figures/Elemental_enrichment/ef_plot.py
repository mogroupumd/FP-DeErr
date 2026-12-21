"""Draw periodic tables and model-by-element heatmaps from the manuscript counts."""

from pathlib import Path
from functools import lru_cache
import gc, math, re
import numpy as np
import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.patches import Rectangle, Circle
from matplotlib.font_manager import FontProperties, fontManager
from matplotlib.textpath import TextToPath
from species import MODELS, KEYS, TITLE, CONDITION, ROOT, data, summary


periods = [
    (0, "H . . . . . . . . . . . . . . . . He"),
    (0, "Li Be . . . . . . . . . . B C N O F Ne"),
    (0, "Na Mg . . . . . . . . . . Al Si P S Cl Ar"),
    (0, "K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr"),
    (0, "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe"),
    (0, "Cs Ba . Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi"),
    (3, "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu"),
    (3, "Ac Th Pa U Np Pu"),
]

INK = "#102b3b"
SUB = "#41596c"
RULE = "#adc0cc"
TEAL = "#006b63"
RUST = "#a74117"
WHITE = "#ffffff"
STOPS = [
    (-6, "#321009"),
    (-4, "#50190b"),
    (-3, "#68210c"),
    (-2, "#89300e"),
    (-1.5, "#a44317"),
    (-1, "#d16b37"),
    (-0.5, "#efab7b"),
    (-0.2, "#f8d6b9"),
    (0, "#fcf9f1"),
    (0.2, "#c5e5d9"),
    (0.5, "#85c7b8"),
    (1, "#339e8d"),
    (1.5, "#05776b"),
    (2, "#005955"),
    (3, "#004147"),
    (4, "#00323a"),
    (6, "#001921"),
]
LARGE_STOPS = [
    (-4, "#bb4026"),
    (-3, "#d1542d"),
    (-2, "#eb7645"),
    (-1.5, "#f09364"),
    (-1, "#f6b28c"),
    (-0.5, "#fad3b5"),
    (-0.2, "#fcede0"),
    (0, "#fcf9f1"),
    (0.2, "#def2ea"),
    (0.5, "#bde9dc"),
    (1, "#93dbcc"),
    (1.5, "#72d0be"),
    (2, "#51c5b2"),
    (3, "#28b39f"),
    (4, "#0da18d"),
    (5, "#008f7e"),
    (6, "#007b70"),
]


def palette(t):
    return LARGE_STOPS if t == "lfe" else STOPS


def domain(t):
    return (-6, 4) if t == "lfe" else (-3, 3)


def signed_stops(t):
    lo, hi = domain(t)
    return sorted(
        [
            (-a if t == "lfe" else a, c)
            for a, c in palette(t)
            if lo <= (-a if t == "lfe" else a) <= hi
        ]
    )


def rgb(h):
    return tuple(int(h[i : i + 2], 16) for i in [1, 3, 5])


def shade(value, t):
    lo, hi = domain(t)
    z = lo if value <= 0 else max(lo, min(hi, math.log2(value)))
    if t == "lfe":
        z = -z
    stops = palette(t)
    for (a, c1), (b, c2) in zip(stops, stops[1:]):
        if z <= b:
            alpha = (z - a) / (b - a)
            return "#%02x%02x%02x" % tuple(
                round(v + (w - v) * alpha) for v, w in zip(rgb(c1), rgb(c2))
            )
    return stops[-1][1]


@lru_cache(None)
def fg(c):
    vals = np.array(rgb(c)) / 255
    lum = np.dot(
        np.where(vals <= 0.04045, vals / 12.92, ((vals + 0.055) / 1.055) ** 2.4),
        [0.2126, 0.7152, 0.0722],
    )
    if lum < 0.18:
        return WHITE
    if lum < 0.25:
        return "#010304"
    return "#092634"


LETTERS = "abcd"
METRICS = dict(zip(LETTERS, KEYS))
RECORDS = {(r.element, r.outcome, r.model): r for r in data.itertuples()}
SUM = {(r.element, r.outcome): r for r in summary.itertuples()}
ORDER = (
    summary.loc[summary.outcome == "acc"]
    .sort_values(["favorable_FPs", "median_EF", "element"], ascending=[False, False, True])
    .element.tolist()
)
DEFAULT_TEXT = {
    "titles": dict(zip(LETTERS, TITLE)),
    "criteria": dict(zip(LETTERS, CONDITION)),
    "letters": dict(zip(LETTERS, LETTERS)),
    "model_labels": {m: m for m in MODELS},
    "dataset": "MatPES-PBE",
    "all_fps": "All 11 FPs",
    "scale_title": "Species enrichment factor (EF)",
    "colorbar_labels": {
        "accuracy": ("Lower fraction", "Higher fraction"),
        "errors": ("Fewer large errors", "More large errors"),
    },
    "favorable": "favorable",
    "unfavorable": "unfavorable",
    "accuracy": "Accuracy",
    "errors": "Large errors",
    "above": "EF > 1 is favorable",
    "below": "EF < 1 is favorable",
    "elements": "Elements",
    "count": "Count",
    "reference": "Reference rate",
    "inset_above": "FPs with EF > 1",
    "inset_below": "FPs with EF < 1",
    "all": "All 11 FPs",
    "some": "1–10 FPs",
    "none": "No FPs",
    "above_one": "EF > 1",
    "below_one": "EF < 1",
    "equal_one": "EF = 1",
    "median_header": "Median EF",
    "ef_header": "EF",
    "low_n": "Fewer than 2,000 atom observations",
    "dot": "Fewer than 10 parent materials with the outcome for at least one FP",
    "dot_fp": "Fewer than 10 parent materials with the outcome for this FP",
    "notes": {
        "Median": "Color and number show the median species enrichment factor (EF) across 11 FPs.",
        "Median_counts": "Color and bold values show the median EF across 11 FPs. Parentheses give the number of favorable FPs.",
        "Counts": "Color shows the median EF across 11 FPs. Each number counts FPs with a favorable EF.",
        "Model": "Color and number show the species enrichment factor (EF) for {model}.",
    },
    "ref": "Ref.",
    "ref_unit": "%",
    "median": "Median",
    "fps": "FPs",
    "heatmap_legend": {
        "a": ("Less frequent", "More frequent"),
        "b": ("Fewer large errors", "More large errors"),
        "c": ("Less frequent", "More frequent"),
        "d": ("Less frequent", "More frequent"),
    },
    "heatmap_note": "Ref. % gives the all-atom rate for each FP.",
    "heatmap_summary": {
        "Median_counts": "The last two columns show the median EF and the number of favorable FPs out of 11.",
        "Median": "The last column gives the median EF across all 11 FPs.",
        "Counts": "The last column counts favorable FPs out of 11. Its color shows the median EF.",
        "Model": "Each cell shows the species EF for the indicated FP.",
    },
    "heatmap_dot": "A dot flags fewer than 10 parent materials with cases for this FP or for any FP in a summary column.",
    "heatmap_dot_fp": "A dot flags fewer than 10 parent materials with cases for this FP.",
    "units": "×",
    "tick_labels": {},
}


def merge_text(base, changes):
    out = base.copy()
    for key, val in (changes or {}).items():
        if key not in base and base:
            raise KeyError(f"Unknown text key {key!r}. Options: {list(base)}")
        out[key] = (
            merge_text(base[key], val)
            if isinstance(base.get(key), dict) and isinstance(val, dict)
            else val
        )
    return out


def token(v):
    return re.sub("[^a-z0-9]", "", str(v).lower())


def panels(panel):
    if isinstance(panel, str):
        p = panel.strip().lower().strip("()[] ")
        if p == "all":
            return list(LETTERS)
        if p in KEYS:
            return [LETTERS[KEYS.index(p)]]
        chosen = [v.strip(" \"'") for v in p.split(",")] if "," in p else list(p.replace(" ", ""))
    else:
        chosen = [str(x).strip().lower() for x in panel]
    chosen = [LETTERS[KEYS.index(q)] if q in KEYS else q for q in chosen]
    if not chosen or len(set(chosen)) != len(chosen) or any(q not in list(LETTERS) for q in chosen):
        raise ValueError('Select each panel once. Examples: "a", "a,b", ("d","c"), "all".')
    return chosen


def model_names(model):
    if model is None or token(model) in ("all", "allmodels", "allfps"):
        return list(MODELS)
    names = {token(m): m for m in MODELS}
    names.update({"tensornet": "TensorNet-MatPES", "tensorenet": "TensorNet-MatPES"})
    raw = model.split(",") if isinstance(model, str) else list(model)
    if not raw or any(token(v) not in names for v in raw):
        raise ValueError('Choose "all" or one or more of ' + ", ".join(MODELS))
    return list(dict.fromkeys(names[token(v)] for v in raw))


def normalize(view):
    canonical = {
        "median": "Median",
        "medianonly": "Median",
        "counts": "Counts",
        "count": "Counts",
        "countsonly": "Counts",
        "countonly": "Counts",
        "mediancounts": "Median_counts",
        "mediancount": "Median_counts",
        "medianandcounts": "Median_counts",
        "model": "Model",
        "fp": "Model",
        "permodel": "Model",
        "singlemodel": "Model",
        "modelonly": "Model",
    }
    if token(view) not in canonical:
        raise ValueError("view must be Median, Median_counts, Counts or Model.")
    return canonical[token(view)]


def format_ef(v, decimals, small_sig=True, keep_side=False):
    """Round an unrounded EF once, for display only.
    decimals: places for EF >= 10**-decimals.
    small_sig: below that, keep one significant figure (0.016 -> 0.02), and print
               "<0.01" below a tenth of it; otherwise print "<0.1" as before.
    keep_side: near 1, add a digit so the label shows which side of 1 the EF lies
               (old behaviour). With False, 0.98 and 1.03 both print "1.0"."""
    if v == 0:
        return "0"
    floor = 10 ** (-decimals)
    if v < floor:
        if not small_sig:
            return "<" + f"{floor:.{decimals}f}"
        # Below a tenth of the floor (EF < 0.01 at 1 decimal) the counts behind the
        # EF are 1-3 events, so no digit is meaningful: print an upper bound.
        if v < floor / 10:
            return "<" + f"{floor/10:.{decimals+1}f}"
        places = -math.floor(math.log10(v))
        val = f"{v:.{places}f}"
        if float(val) >= floor:
            return f"{floor:.{decimals}f}"
        return val
    val = f"{v:.{decimals}f}"
    if keep_side and float(val) == 1 and v != 1:
        val = f"{v:.{decimals+1}f}"
        if float(val) == 1:
            return "<1" if v < 1 else ">1"
    return val


_fonts = {f.name for f in fontManager.ttflist}
_text = TextToPath()


@lru_cache(maxsize=5000)
def width_em(s, family, bold):
    prop = FontProperties(family=family, weight="bold" if bold else "normal", size=12)
    return _text.get_text_width_height_descent(s, prop, ismath=False)[0] / 12


MIN_PT = 6.0  # smallest printed text at the exported size (pt)


class Page:
    """Coordinates in points from the top left. All printed labels are editable PDF text."""

    def __init__(self, w, h, opt):
        self.w, self.h = w, h
        self.opt = opt
        self.font = (
            opt["font"]
            if opt["font"] in _fonts
            else ("Liberation Sans" if "Liberation Sans" in _fonts else "DejaVu Sans")
        )
        self.narrow = (
            "Arial Narrow" if "Arial Narrow" in _fonts and self.font == "Arial" else self.font
        )
        self.fig = Figure(figsize=(w / 72, h / 72), dpi=100, facecolor="white")
        FigureCanvasAgg(self.fig)
        self.ax = self.fig.add_axes([0, 0, 1, 1])
        self.ax.set(xlim=(0, w), ylim=(h, 0))
        self.ax.set_axis_off()
        self.x = 0
        self.y = 0
        self.sizes = []

    def txt(
        self,
        x,
        y,
        label,
        size=9,
        bold=False,
        c=INK,
        align="left",
        limit=None,
        narrow=False,
        vertical=False,
        role="text",
        va="center",
    ):
        if label is None or label == "":
            return
        label = " ".join(str(label).splitlines())
        fam = self.narrow if narrow else self.font
        size *= self.opt.get(role + "_scale", 1)
        if limit:
            span = width_em(label, fam, bold)
            if span and limit / span < size:
                # Try the narrow face before shrinking the text.
                if (
                    not narrow
                    and self.narrow != self.font
                    and limit / (width_em(label, self.narrow, bold) or 1) > limit / span
                ):
                    fam = self.narrow
                    span = width_em(label, fam, bold)
                size = min(size, limit / span)
        self.sizes.append(size)
        self.ax.text(
            x + self.x,
            y + self.y,
            label,
            fontsize=size,
            fontfamily=fam,
            fontweight="bold" if bold else "normal",
            color=c,
            ha=align,
            va=va,
            rotation=90 if vertical else 0,
            parse_math=False,
            zorder=3,
        )

    def box(self, x, y, w, h, fill):
        self.ax.add_patch(
            Rectangle((x + self.x, y + self.y), w, h, linewidth=0, facecolor=fill, zorder=1)
        )

    def frame(self, x, y, w, h, color, lw=0.6):
        self.ax.add_patch(
            Rectangle(
                (x + self.x, y + self.y),
                w,
                h,
                linewidth=lw,
                edgecolor=color,
                facecolor="none",
                zorder=2,
            )
        )

    def dot(self, x, y, color, r):
        self.ax.add_patch(Circle((x + self.x, y + self.y), r, color=color, linewidth=0, zorder=4))

    def bar(self, x, y, w, k, fontsize=8):
        lo, hi = domain(k)
        pad = fontsize * (1.57 if self.opt["colorbar_style"] == "descriptive" else 1.23)
        left = x + pad
        width = w - 2 * pad
        # Draw in vector strips so the PDF is sharp at any zoom.
        for j in range(185):
            self.box(
                left + j * width / 185,
                y,
                width / 185 + 0.07,
                5.6,
                shade(2 ** (lo + (hi - lo) * j / 184), k),
            )
        for a in [-6, -4, -2, -1, 0, 1, 2, 4] if k == "lfe" else range(-3, 4):
            xx = left + width * (a - lo) / (hi - lo)
            label = "1/" + str(2 ** (-a)) if a < 0 else str(2**a)
            label = (
                self.opt["labels"]["tick_labels"].get(label, label) + self.opt["labels"]["units"]
            )
            if a == lo:
                label = "≤" + label
            if a == hi:
                label = "≥" + label
            self.box(xx - 0.2, y + 5.6, 0.4, 1.8, SUB)
            limit = min(width / (hi - lo) * 0.94, fontsize * 3.5)
            if a in (lo, hi) and self.opt["colorbar_style"] == "descriptive":
                limit = 2 * pad
            self.txt(xx, y + 12.7, label, fontsize, a == 0, INK if a == 0 else SUB, "center", limit)

    def heading(self, q, w, compact=False, right=None, model_label=None):
        t = self.opt["labels"]
        letter = self.opt["letter_map"].get(q, "")
        start = 15 if letter else 1
        if letter:
            self.txt(1, 9.0, letter, 11.5 if compact else 13, True, limit=13, role="title")
        title = t["titles"][q]
        if model_label:
            title = f"{title} ({model_label})"
        self.txt(
            start, 9, title, 10.8 if compact else 13.1, True, limit=w - start - 1, role="title"
        )
        self.txt(
            start,
            23.2 if compact else 25.5,
            t["criteria"][q],
            9.55 if compact else 10.95,
            limit=w - start - 1,
            role="title",
        )
        if right and self.opt["show_model_label"]:
            self.txt(466.8, 9, right, 11.5, True, TEAL, "right", 126, role="title")
            if self.opt["show_dataset"]:
                self.txt(466.8, 25.5, t["dataset"], 9.5, False, SUB, "right", 126)


def table_mode(value, mode):
    """The table in the empty space is independent of the element labels."""
    key = token(value)
    if key in ("auto", "default"):
        return {"Median": "ef", "Model": "reference"}.get(mode, "count")
    if key in ("off", "none", "hide", "no", "false", ""):
        return "none"
    if key in ("ef", "eftable", "median", "medianef"):
        return "ef"
    if key in ("count", "counts", "counttable", "agreement", "fps"):
        return "count"
    raise ValueError('inset must be "EF", "Count", "None" or "auto".')


def inset_rows(kind, k, model, l):
    """Use unrounded values. Only the count table always spans all FPs."""
    if kind == "none":
        return []
    if kind == "count":
        hits = [SUM[e, k].favorable_FPs for e in ORDER]
        all_n = hits.count(len(MODELS))
        no_n = hits.count(0)
        return [
            (l["inset_below" if k == "lfe" else "inset_above"], l["elements"]),
            (l["all"], all_n),
            (l["some"], len(hits) - all_n - no_n),
            (l["none"], no_n),
        ]
    values = [RECORDS[e, k, model].EF if model else SUM[e, k].median_EF for e in ORDER]
    scores = [
        (l["above_one"], sum(v > 1 for v in values)),
        (l["below_one"], sum(v < 1 for v in values)),
    ]
    if k == "lfe":
        scores.reverse()  # Favorable on the first line in each panel.
    if 1 in values:
        scores.append((l["equal_one"], values.count(1)))
    if kind == "reference":
        ref = RECORDS[ORDER[0], k, model].reference
        return [(l["reference"], f"{100*ref:.2f}%"), (l["elements"], l["count"])] + scores
    return [(l["ef_header" if model else "median_header"], l["elements"])] + scores


def inset(pg, base, pw, ph, k, model, small):
    kind = pg.opt["inset"]
    rows = inset_rows(kind, k, model, pg.opt["labels"])
    if not rows:
        return
    left = 2.56 * pw
    right = 11.4 * pw
    size = 8.02 if small else 10.5
    dy = min(12.25 if small else 17, 2.65 * ph / len(rows))
    top = base + 1.5 * ph - dy * (len(rows) - 1) / 2 - 0.5
    for j, (a, b) in enumerate(rows):
        y = top + j * dy + (1 if j else 0)
        bold = j == 0 or (j == 1 and kind == "reference")
        pg.txt(left, y, a, size, bold, SUB if bold else INK, limit=(right - left) * 0.61)
        pg.txt(right, y, b, size + 0.15, True, SUB if bold else INK, "right", (right - left) * 0.38)
    if pg.opt["show_inset_divider"]:
        pg.box(left, top + dy * 0.51, right - left, 0.53, RULE)
    frame = pg.opt.get("inset_box")
    if frame:
        # Outline around the small table, kept inside the empty block (columns 3-12).
        pad = 0.22 * pw
        x0 = max(left - pad, 0.5 + 2 * pw + 1)
        x1 = min(right + pad, 0.5 + 12 * pw - 1)
        y0 = top - 0.62 * dy
        y1 = top + (len(rows) - 1) * dy + 1 + 0.62 * dy
        pg.frame(x0, y0, x1 - x0, y1 - y0, RULE if frame is True else frame, 0.5 if small else 0.7)


def wrap(text, family, bold, size, width):
    """Greedy word wrap using the real font metrics."""
    lines, cur = [], ""
    for word in text.split():
        trial = (cur + " " + word).strip()
        if cur and width_em(trial, family, bold) * size > width:
            lines.append(cur)
            cur = word
        else:
            cur = trial
    return lines + ([cur] if cur else [])


def gap_keys(pg, base, pw, ph, small, low, dot):
    """Draw the low-count and dot keys in the empty block above the transition metals
    (columns 3-12, periods 1-3), where the small table goes when it is shown."""
    if not (low or dot):
        return
    left = 0.5 + 2 * pw + (2 if small else 4)
    right = 0.5 + 12 * pw - (5 if small else 8)
    size = (7.0 if small else 9.2) * pg.opt["text_scale"]
    lead = size * 1.22
    indent = size * 1.25
    items = [
        (kind, wrap(t, pg.font, False, size, right - left - indent))
        for kind, t in (("low", low), ("dot", dot))
        if t
    ]
    n = sum(len(l) for _, l in items) + (len(items) - 1) * 0.45
    y = base + 1.5 * ph - lead * (n - 1) / 2
    for kind, lines in items:
        if kind == "low":
            m = size * 0.86
            pg.box(left, y - m / 2, m, m, RULE)
            pg.box(left + 0.6, y - m / 2 + 0.6, m - 1.2, m - 1.2, WHITE)
        else:
            pg.dot(left + size * 0.42, y, INK, size * 0.16)
        for line in lines:
            pg.txt(left + indent, y, line, size / pg.opt["text_scale"], False, SUB)
            y += lead
        y += lead * 0.45


def periodic_panel(pg, q, mode, model, small, ph, keys=None):
    k = METRICS[q]
    l = pg.opt["labels"]
    width = 230 if small else 468
    base = 33.0 if small else 40.8
    pw = (width - 1) / 18
    gap = 3.75 if small else 6
    # Keep the FP identifiable even when the explanatory sentence is hidden.
    model_label = (
        l["model_labels"][model]
        if model
        and small
        and pg.opt["show_model_label"]
        and (not pg.opt["show_note"] or "{model}" not in (l["notes"][mode] or ""))
        else None
    )
    pg.heading(
        q,
        230 if small else 335,
        small,
        None if small else (l["model_labels"][model] if model else l["all_fps"]),
        model_label,
    )
    for i, (start, line) in enumerate(periods):
        y = base + i * ph + (gap if i >= 6 else 0)
        for j, e in enumerate(line.split(), start):
            if e == ".":
                continue
            x = 0.5 + j * pw
            cx = x + 0.5 * pw
            pad = 0.27 if small else 0.46
            if (e, k) not in SUM:
                pg.box(x + pad, y + pad, pw - 2 * pad, ph - 2 * pad, RULE)
                a = pad + (0.55 if small else 0.8)
                pg.box(x + a, y + a, pw - 2 * a, ph - 2 * a, WHITE)
                pg.txt(cx, y + ph / 2, e, 7.1 if small else 10.6, False, SUB, "center", pw - 2.1)
                continue
            stat = SUM[e, k]
            v, marked = (
                (stat.median_EF, stat.parents_flag)
                if not model
                else (RECORDS[e, k, model].EF, RECORDS[e, k, model].few_parents)
            )
            marked = bool(marked and pg.opt["dots"])
            bg = shade(v, k)
            ink = fg(bg)
            pg.box(x + pad, y + pad, pw - 2 * pad, ph - 2 * pad, bg)
            if marked:
                pg.dot(
                    x + pw - (1.6 if small else 2.6),
                    y + (1.83 if small else 3.05),
                    ink,
                    0.84 if small else 1.37,
                )
            med = (
                str(stat.favorable_FPs)
                if mode == "Counts"
                else format_ef(v, pg.opt["decimals"], pg.opt["small_sig"], pg.opt["keep_side"])
            )
            both = mode == "Median_counts"
            pg.txt(
                cx - (0.28 if small else 0.36) * marked,
                y + (5.1 if small else 7.6),
                e,
                7.9 if small else 12,
                True,
                ink,
                "center",
                pw - ((2.4 if marked else 1.1) if small else 4.7),
                role="cell",
            )
            pg.txt(
                cx,
                y + ((12.84 if both else 13.45) if small else 19.4),
                med,
                7.3 if small else 10.88,
                both or small,
                ink,
                "center",
                pw - (1.5 if small else 3.2),
                role="cell",
            )
            if both:
                pg.txt(
                    cx,
                    y + (20.1 if small else 29.65),
                    "(" + str(stat.favorable_FPs) + ")",
                    6.85 if small else 9.5,
                    False,
                    ink,
                    "center",
                    pw - (1.7 if small else 4.8),
                    narrow=small,
                    role="cell",
                )
    for i, label in [(5, "57–71"), (6, "57–71"), (7, "89–94")]:
        yy = base + ph * (i + 0.5) + gap * (i >= 6)
        if i >= 6:  # f-block rows start at column 3: use the empty width to their left
            pg.txt(
                0.5 + pw * 3 - 1.2,
                yy,
                label,
                max(MIN_PT, 6.3) if small else 7.94,
                False,
                SUB,
                "right",
                3 * pw - 2,
            )
        elif small:  # one narrow cell: two lines instead of 4.5 pt text
            pg.txt(
                0.5 + pw * 2.5,
                yy - 3.3,
                label.split("–")[0] + "–",
                MIN_PT,
                False,
                SUB,
                "center",
                pw - 0.35,
                narrow=True,
            )
            pg.txt(
                0.5 + pw * 2.5,
                yy + 3.3,
                label.split("–")[1],
                MIN_PT,
                False,
                SUB,
                "center",
                pw - 0.35,
                narrow=True,
            )
        else:
            pg.txt(0.5 + pw * 2.5, yy, label, 7.94, False, SUB, "center", pw - 0.35)
    inset(pg, base, pw, ph, k, model, small)
    if keys:
        gap_keys(pg, base, pw, ph, small, *keys)


def periodic_keys(pg, y, low, dot, dataset):
    """Reflow the three keys and remove the associated marker with each label."""
    right = 467
    if dataset:
        pg.txt(right, y, dataset, 8.05, True, SUB, "right", 75)
        right -= min(75, width_em(dataset, pg.font, True) * 8.05 * pg.opt["text_scale"]) + 9
    x = 1.4
    if low:
        pg.box(x, y - 3.55, 7.1, 7.1, RULE)
        pg.box(x + 0.65, y - 2.9, 5.8, 5.8, WHITE)
        limit = (right - x - 22) * 0.31 if dot else right - x - 10
        pg.txt(x + 10, y, low, 8.1, False, SUB, limit=limit)
        x += 10 + min(limit, width_em(low, pg.font, False) * 8.1 * pg.opt["text_scale"]) + 14
    if dot:
        pg.dot(x + 1.2, y, INK, 1.18)
        pg.txt(x + 6, y, dot, 8.1, False, SUB, limit=right - x - 6)


def endpoint_labels(opt, err):
    # From low EF to high EF in both cases. The favorable end changes with the metric.
    if not opt["show_scale_titles"]:
        return "", ""
    labels = opt["labels"]
    words = labels["colorbar_labels"]["errors" if err else "accuracy"]

    def endpoint(text, good):
        suffix = labels["favorable" if good else "unfavorable"]
        if not text:
            return ""
        return f"{text} ({suffix})" if opt["show_favorable"] and suffix else text

    return endpoint(words[0], err), endpoint(words[1], not err)


def draw_endpoints(pg, x, y, w, err, left, right, size):
    # Match both ends' font sizes. Fit the longer pair without colliding.
    left_w = width_em(left, pg.font, True) if left else 0
    right_w = width_em(right, pg.font, True) if right else 0
    space = w - (8 if left and right else 0)
    unit = space / max(1, left_w + right_w)
    pg.txt(x, y, left, size, True, TEAL if err else RUST, limit=unit * left_w)
    pg.txt(x + w, y, right, size, True, RUST if err else TEAL, "right", unit * right_w)


def periodic(qs, mode, model, opt):
    l = opt["labels"]
    cols = 1 if len(qs) == 1 or opt["layout"] == "column" else 2
    small = cols == 2
    ph = (
        (24.55 if mode == "Median_counts" else 18.55)
        if small
        else (36.5 if mode == "Median_counts" else 27.2)
    )
    step = ph * 8 + (48.5 if small else 63)
    rows = math.ceil(len(qs) / cols)
    line = step * rows - 5
    name = l["model_labels"][model] if model else l["all_fps"]
    note = (l["notes"][mode] or "").replace("{model}", name) if opt["show_note"] else ""
    low = l["low_n"] if opt["show_low_n"] else ""
    dot = l["dot_fp" if model else "dot"] if opt["dots"] and opt["show_dot_note"] else ""
    dataset = l["dataset"] if opt["show_dataset"] else ""
    pos = token(opt["key_position"])
    top = (pos == "top" or (pos == "auto" and opt["inset"] == "none")) and bool(low or dot)
    if top and opt["inset"] != "none":
        raise ValueError(
            'key_position="top" uses the space of the small table. Set inset="None" first.'
        )
    keys = (low, dot) if top else None
    if top:
        low = dot = ""
    # Both color scales share one row. Only visible content takes up space.
    scales = []
    if opt["show_colorbar"]:
        for err in dict.fromkeys(q == "b" for q in qs):
            if opt["colorbar_style"] == "descriptive":
                scales.append((err, *endpoint_labels(opt, err)))
                continue
            suffix = ", ".join(
                opt["letter_map"].get(q, "")
                for q in qs
                if (q == "b") == err and opt["letter_map"].get(q)
            )
            label = l["errors" if err else "accuracy"]
            heading = (
                l["scale_title"]
                if len(qs) == 1
                else (label + (" (" + suffix + ")" if suffix else "") if label else "")
            )
            scales.append(
                (
                    err,
                    heading if opt["show_scale_titles"] else "",
                    l["below" if err else "above"] if opt["show_favorable"] else "",
                )
            )
    captions = any(a or b for _, a, b in scales)
    y = line + (4.5 if opt["show_divider"] else 0)
    bar_y = y + (14 if captions else 0)
    if scales:
        y = bar_y + 21
    note_y = y + 6.3
    if note:
        y += 13.7
    key_y = y + 6.3
    if low or dot or dataset:
        y += 13.5
    pg = Page(468, y + 3.5, opt)
    for idx, q in enumerate(qs):
        pg.x = 238 * (idx % cols)
        pg.y = step * (idx // cols)
        if len(qs) == 3 and idx == 2 and cols == 2:
            pg.x = 119
        periodic_panel(pg, q, mode, model, small, ph, keys if idx == 0 else None)
    pg.x = pg.y = 0
    if opt["show_divider"]:
        pg.box(1, line, 466, 0.5, RULE)
    for i, (err, heading, fav) in enumerate(scales):
        x = 1 + 238 * i
        w = 228 if len(scales) == 2 else 466
        if opt["colorbar_style"] == "descriptive":
            draw_endpoints(pg, x, bar_y - 8.5, w, err, heading, fav, 7.55 if w < 240 else 9.5)
        else:
            sz = 8.25 if w < 240 else 9.5
            pg.txt(x, bar_y - 8.5, heading, sz, True, limit=w * 0.51 if fav else w)
            pg.txt(x + w, bar_y - 8.5, fav, sz, True, TEAL, "right", w * 0.48 if heading else w)
        pg.bar(x + 1, bar_y, w - 2, "lfe" if err else "acc", 7.5 if w < 240 else 8.65)
    if note:
        pg.txt(1.4, note_y, note, 8.9, True, limit=465.2)
    periodic_keys(pg, key_y, low, dot, dataset)
    return pg


def hm_footer(pg, top, w, mode, opt):
    """Measure the same footer used to draw the heatmap. pg=None measures only."""
    import textwrap

    l = opt["labels"]
    # Line 1: "Ref. %" sentence and the summary-column sentence, each switchable.
    ref = l["heatmap_note"] or ""
    summ = l["heatmap_summary"][mode] or ""
    if "{summary}" in ref:  # old single-string form still works
        ref = ref.replace("{summary}", "").strip()
    parts = [ref if opt["show_ref_note"] else "", summ if opt["show_summary_note"] else ""]
    note = " ".join(x for x in parts if x) if opt["show_note"] else ""
    dot = (
        l["heatmap_dot_fp" if mode == "Model" else "heatmap_dot"]
        if opt["dots"] and opt["show_dot_note"]
        else ""
    )
    dataset = l["dataset"] if opt["show_dataset"] else ""

    def lines(msg):
        if not msg:
            return []
        if w < 420 and len(msg) > 65:
            parts = textwrap.wrap(msg, width=62)
            return [parts[0], " ".join(parts[1:])] if len(parts) > 1 else parts
        return [msg]

    y = top + 4.1
    if opt["show_divider"]:
        if pg:
            pg.box(1, y, w - 2, 0.5, RULE)
        y += 2
    for s in lines(note):
        if pg:
            pg.txt(1, y + 6, s, 8 if w < 420 else 8.42, True, limit=w - 2)
        y += 10
    if dot or dataset:
        if note:
            y += 1.5
        parts = lines(dot) or [""]
        if pg and dot:
            pg.dot(2.55, y + 6, INK, 1.14)
        for j, s in enumerate(parts):
            last = j == len(parts) - 1
            if pg:
                pg.txt(7.4, y + 6, s, 8, False, SUB, limit=w - (80 if dataset and last else 9))
                if dataset and last:
                    pg.txt(w - 1, y + 6, dataset, 8, True, SUB, "right", 67)
            y += 10
    return y + 3.5


def hm_legend_y(w, opt):
    if not opt["show_colorbar"]:
        return 15
    if w > 486 or opt.get("hm_split"):
        return 15
    return 49.5 if opt["show_scale_titles"] else 39


def hm_panel(pg, q, mode, models, w, blocks, nrows):
    m = METRICS[q]
    l = pg.opt["labels"]
    err = q == "b"
    plot = (w - 10 * (blocks - 1)) / blocks
    fields = (
        list(models)
        + (["median"] if mode in ("Median", "Median_counts") else [])
        + (["count"] if mode in ("Counts", "Median_counts") else [])
    )
    span = plot - 16.7
    big = pg.opt.get("hm_portrait", False)
    weights = np.array(
        [
            (
                (1.3 if big else 1.24)
                if f == "median"
                else (1.5 if big else 1.25) if f == "count" else 1.0
            )
            for f in fields
        ]
    )
    widths = span * weights / weights.sum()
    split = w > 486 or bool(pg.opt.get("hm_split"))
    pg.heading(q, w * 0.488 if split else w, w < 390)
    lx = w * 0.515 if split else 1
    ly = hm_legend_y(w, pg.opt)
    ww = w - lx - 2
    if pg.opt["show_colorbar"]:
        if pg.opt["show_scale_titles"]:
            pair = (
                endpoint_labels(pg.opt, err)
                if pg.opt["colorbar_style"] == "descriptive"
                else l["heatmap_legend"][q]
            )
            draw_endpoints(pg, lx, ly - 8.7, ww, err, *pair, 8.4)
        pg.bar(lx, ly, ww, m, 8)
    if pg.opt["show_header_divider"]:
        pg.box(0.5, ly + 20, w - 1, 0.48, RULE)
    big = pg.opt.get("hm_portrait", False)
    start = ly + 108.5 + (14 if big else 0)  # portrait: room for the larger FP names
    rh = pg.opt["rh"]
    # Portrait (Word SI page): larger numbers, element symbols and headers.
    sz_cell = (
        min(9.0, rh * (0.84 if pg.opt.get("hm_split") else 0.8))
        if big
        else min(7.9 if nrows >= 42 else 9.1, rh * 0.98)
    )
    sz_el = (
        min(9.4, rh * (0.9 if pg.opt.get("hm_split") else 0.84))
        if big
        else min(8.03 if nrows >= 42 else 9.25, rh * 0.98)
    )
    sz_fp = 9.0 if big else 8.15
    sz_ref = 7.6 if big else 6.95
    sz_unit = 7.0 if big else 6.2
    sz_head = 8.0 if big else 7.8
    ref_dec = 1 if big else 2
    ell = [ORDER[i : i + nrows] for i in range(0, len(ORDER), nrows)]
    for bi, block in enumerate(ell):
        x0 = bi * (plot + 10)
        if bi and pg.opt["show_column_divider"]:
            pg.box(x0 - 5.25, ly + 25, 0.5, start - ly - 28.5 + rh * nrows, RULE)
        pg.txt(x0 + 7.5, start - 10, l["ref"], sz_ref, True, INK, "center", 15)
        pg.txt(x0 + 7.5, start - 3.5, l["ref_unit"], sz_unit, True, INK, "center", 15)
        for i, e in enumerate(block):
            yy = start + rh * (
                i + (0.56 if pg.opt.get("hm_split") else 0.5)
            )  # match the cell numbers
            pg.txt(x0 + 14.8, yy, e, sz_el, True, INK, "right", 14.25, role="cell")
        x = x0 + 16.5
        for key, cw in zip(fields, widths):
            center = x + cw / 2
            fp = key in MODELS
            if fp:
                # Bottom-aligned: every name starts just above the Ref. % row and reads upward.
                pg.txt(
                    center,
                    start - 16.2,
                    l["model_labels"][key],
                    sz_fp,
                    False,
                    INK,
                    "center",
                    84 if big else 70,
                    vertical=True,
                    va="bottom",
                )
                label = f"{RECORDS[ORDER[0],m,key].reference*100:.{ref_dec}f}"
            else:
                label = l["median" if key == "median" else "fps"]
            pg.box(x + 0.17, start - 13.6, cw - 0.34, 12, "#e0ebf2" if fp else INK)
            pg.txt(
                center,
                start - 7.6,
                label,
                sz_head,
                True,
                INK if fp else WHITE,
                "center",
                cw - 1.1,
                narrow=big and not fp,
            )
            for i, e in enumerate(block):
                row = SUM[e, m]
                if fp:
                    v = RECORDS[e, m, key].EF
                    marked = RECORDS[e, m, key].few_parents
                else:
                    v = row.median_EF
                    marked = row.parents_flag and (key == "count" or mode == "Median")
                marked = bool(marked and pg.opt["dots"])
                label = (
                    f"{row.favorable_FPs}/11"
                    if key == "count"
                    else format_ef(v, pg.opt["decimals"], pg.opt["small_sig"], pg.opt["keep_side"])
                )
                col = shade(v, m)
                ink = fg(col)
                y = start + i * rh
                pg.box(x + 0.135, y + 0.15, cw - 0.27, rh - 0.3, col)
                if big:  # tall rows: the dot sits in the top corner, above the digits
                    pg.txt(
                        center,
                        y + 0.6 * rh,
                        label,
                        sz_cell,
                        not fp,
                        ink,
                        "center",
                        cw - 1.5,
                        role="cell",
                    )
                    if marked:
                        pg.dot(x + cw - 1.35, y + 1.3, ink, 0.72)
                else:
                    pg.txt(
                        center - 0.58 * marked,
                        y + 0.5 * rh,
                        label,
                        sz_cell,
                        not fp,
                        ink,
                        "center",
                        cw - 1.5 - 1.85 * marked,
                        role="cell",
                    )
                    if marked:
                        pg.dot(x + cw - 1.4, y + 1.45, ink, 0.79)
            x += cw
    hm_footer(pg, start + nrows * rh, w, mode, pg.opt)


def heatmaps(qs, mode, models, opt):
    cols = 1 if len(qs) == 1 or opt["layout"] == "column" else 2
    # Keep the paired matrix legible. Each complete 11-model panel has 84 rows.
    count = (
        len(models) + (mode in ("Median", "Median_counts")) + (mode in ("Counts", "Median_counts"))
    )
    spacing = 14
    # Widths fit a Word page with 1-inch margins: 9 in landscape or 6.5 in portrait.
    w = (648 if count >= 7 else 468) if cols == 1 else (465 if count >= 7 else (648 - spacing) / 2)
    blocks = max(j for j in [1, 2, 3, 4, 6] if (w + 10) / j - 27 >= min(22 * count, 300))
    nrows = 84 // blocks
    rh = 8.6 if nrows >= 42 else 11.7
    size = opt.get("page") if isinstance(opt.get("page"), tuple) else None
    portrait = opt.get("page") == "portrait" or size is not None
    opt["hm_portrait"] = portrait
    opt["hm_split"] = False
    if size:
        # Exact page size in inches, e.g. (6.5, 7.44) to leave room for a caption.
        # Two 42-row blocks; the color bar sits beside the title to give the rows more height.
        cols = 1
        w = size[0] * 72
        blocks = 2
        nrows = 42
        opt["hm_split"] = True
        head = hm_legend_y(w, opt) + 108.5 + 14
        foot = hm_footer(None, 0, w, mode, opt)
        rh = min(13.0, (size[1] * 72 - head - foot) / nrows)
        if rh < 7:
            raise ValueError(
                f"page={size} is too short for 84 rows: rows would be {rh:.1f} pt. Use a taller page."
            )
    elif portrait:
        # One metric on a portrait Word page (6.5 x 9 in): two 42-row blocks,
        # rows stretched to fill the 9 in height (capped so rows never get huge).
        cols = 1
        w = 468
        blocks = 2
        nrows = 42
        head = hm_legend_y(w, opt) + 108.5 + 14
        foot = hm_footer(None, 0, w, mode, opt)
        rh = min(13.0, (648 - head - foot) / nrows)
    head = hm_legend_y(w, opt) + 108.5 + (14 if portrait else 0)
    h = hm_footer(None, head + nrows * rh, w, mode, opt)
    if size:
        h = max(h, size[1] * 72)
    # A single landscape heatmap must also fit 6.5 in of height: tighten the rows.
    limit = 468 if w > 468 else 648
    if cols == 1 and len(qs) == 1 and h > limit and not portrait:
        rh = max(7.3, rh - (h - limit) / nrows)
        h = hm_footer(None, head + nrows * rh, w, mode, opt)
    opt["rh"] = rh
    rows = math.ceil(len(qs) / cols)
    pg = Page(cols * w + (cols - 1) * spacing, rows * h + (rows - 1) * spacing, opt)
    for i, q in enumerate(qs):
        pg.x = (w + spacing) * (i % cols)
        pg.y = (h + spacing) * (i // cols)
        if len(qs) == 3 and cols == 2 and i == 2:
            pg.x = (w + spacing) / 2
        hm_panel(pg, q, mode, models, w, blocks, nrows)
    return pg


def _export(page, dest, dpi):
    dest.parent.mkdir(parents=True, exist_ok=True)
    paths = [Path(str(dest) + ".pdf"), Path(str(dest) + ".png")]
    for path in paths:
        page.fig.savefig(path, dpi=dpi, facecolor="white")
    page.fig.clear()
    return paths


def figure(
    view="Median_counts",
    panel="all",
    model="all",
    dpi=600,
    *,
    kind="periodic",
    text=None,
    layout="auto",
    folder=None,
    name=None,
    decimals=1,
    small_sig=True,
    keep_side=False,
    key_position="auto",
    dots=True,
    font="Arial",
    title_scale=1.0,
    cell_scale=1.0,
    text_scale=1.0,
    inset="auto",
    show_inset_divider=True,
    inset_box=False,
    show_divider=False,
    show_note=True,
    show_low_n=True,
    show_dot_note=True,
    show_dataset=True,
    show_colorbar=True,
    show_scale_titles=True,
    show_favorable=True,
    show_header_divider=True,
    show_column_divider=True,
    colorbar_style="descriptive",
    page="landscape",
    panel_letters="auto",
    show_model_label=False,
    show_ref_note=True,
    show_summary_note=True,
):
    """Render from the unrounded EF data and export PNG + vector PDF.
    panel may be 'all', 'c', 'd,a', ('a','b') or a list. Panel order is preserved.
    Summary views always use the full set of 11 FPs. To draw an FP, choose Model.
    inset='EF' counts elements above and below 1 by median or selected FP.
    'Count' groups elements by agreement across all 11 FPs. 'None' hides the table.
    'auto' selects EF for Median, agreement for Counts and Median_counts, and a
    reference rate plus EF counts for Model. show_inset_divider controls the table rule.
    inset_box=True draws a thin outline around the small table; a color string
    (e.g. "#102b3b") sets the outline color. False (default) draws no box.
    show_divider controls the horizontal rule above the periodic color scales
    or above a heatmap footer. show_note, show_low_n, show_dot_note and show_dataset
    control individual labels. dots=False also removes the dots from the cells.
    show_colorbar hides or shows the whole scale area. show_scale_titles controls
    the labels above it. colorbar_style='descriptive' explains both ends of the
    gradient. Set show_favorable=False to omit the words in parentheses.
    colorbar_style='classic' restores the previous labels and EF inequalities.
    decimals (default 1), small_sig and keep_side control EF labels; see format_ef.
    key_position='auto' puts the low-count and dot keys in the empty block at the
    top of the first periodic table when inset='None'; 'bottom' keeps them below.
    In a heatmap, model filters FP columns and view controls the summary columns.
    show_header_divider and show_column_divider control the other heatmap rules.
    page (heatmap only): 'landscape' (default) puts each 11-FP panel on a 9 x 6.5 in
    page; 'portrait' puts one metric per 6.5 x 9 in page (portrait Word SI page) with
    two 42-row blocks and larger numbers. Ref. % prints 1 decimal in portrait.
    page=(width, height) in inches, e.g. (6.5, 7.44), draws each metric at exactly
    that size (room for a caption below on a Word page); text scales with row height.
    panel_letters='auto' letters the panels of one figure a, b, c... in the order
    drawn (panel="c,d" prints a and b) and omits the letter on a single panel;
    'metric' uses the fixed letters in text["letters"]; 'none' omits them.
    show_model_label=False hides "All 11 FPs" or the FP name in the panel heading.
    Heatmap footer, each independent: show_ref_note ("Ref. % ..."), show_summary_note
    (summary columns), show_dot_note (dot sentence), show_dataset ("MatPES-PBE").
    show_note=False hides both note sentences. A blank text string also hides a line.
    """
    colorbar_style = token(colorbar_style)
    if colorbar_style not in ("descriptive", "classic"):
        raise ValueError('Choose colorbar_style="descriptive" or "classic".')
    qs = panels(panel)
    if token(view) in ("heatmap", "heatmaps", "enrichmentbyfp"):
        kind = "heatmap"
        view = "Median_counts"
    if token(view) in [token(x) for x in MODELS] + ["tensornet", "tensorenet"]:
        model = view
        view = "Model"
    view = normalize(view)
    hm = token(kind) in ("heatmap", "heatmaps", "enrichmentbyfp", "byfp", "matrix")
    if not hm and token(kind) not in ("periodic", "periodictable"):
        raise ValueError("kind must be periodic or heatmap.")
    models = model_names(model)
    if not isinstance(dpi, (int, np.integer)) or dpi < 1:
        raise ValueError("dpi must be a positive integer.")
    if layout not in ("auto", "row", "column", "pages"):
        raise ValueError("Choose auto, row, column or pages.")
    if not isinstance(decimals, int) or not 0 <= decimals <= 6:
        raise ValueError("Use 0–6 decimal places.")
    if name is not None and (not name or Path(name).name != name or name in (".", "..")):
        raise ValueError("Use a plain file stem for name and folder for the directory.")
    if min(title_scale, cell_scale, text_scale) <= 0:
        raise ValueError("Font scales must be positive.")
    who = models if view == "Model" and not hm else [None]
    if token(panel_letters) not in ("auto", "metric", "none"):
        raise ValueError('panel_letters must be "auto", "metric" or "none".')
    if token(key_position) not in ("auto", "top", "bottom"):
        raise ValueError('key_position must be "auto", "top" or "bottom".')
    if isinstance(page, (tuple, list)):
        if len(page) != 2 or not all(isinstance(v, (int, float)) and v > 0 for v in page):
            raise ValueError(
                "page=(width, height) takes two positive numbers in inches, e.g. (6.5, 7.44)."
            )
        page = (float(page[0]), float(page[1]))
        if not 4 <= page[0] <= 9:
            raise ValueError("Heatmap page width must be 4–9 in.")
    elif token(page) in ("landscape", "portrait"):
        page = token(page)
    else:
        raise ValueError('page must be "landscape", "portrait" or (width, height) in inches.')
    if hm and page != "landscape" and len(qs) > 1 and layout != "pages":
        layout = "pages"
        print(
            "Heatmaps: page="
            + (
                f"{page[0]:g} × {page[1]:g} in"
                if isinstance(page, tuple)
                else '"portrait" (6.5 × 9 in)'
            )
            + " exports one page per metric."
        )
    elif hm and layout == "auto" and len(qs) > 1 and len(models) + (view != "Model") >= 7:
        # Two full 11-FP heatmaps side by side are 13 in wide; give each its own page.
        layout = "pages"
        print(
            'Heatmaps: layout="auto" with several 11-FP panels exports one page per metric so each fits a Word page.'
        )
    opt = dict(
        labels=merge_text(DEFAULT_TEXT, text),
        layout=layout,
        font=font,
        dots=dots,
        decimals=decimals,
        small_sig=small_sig,
        keep_side=keep_side,
        key_position=key_position,
        cell_scale=cell_scale,
        title_scale=title_scale,
        text_scale=text_scale,
        inset=table_mode(inset, view),
        show_inset_divider=show_inset_divider,
        inset_box=inset_box,
        show_divider=show_divider,
        show_note=show_note,
        show_low_n=show_low_n,
        show_dot_note=show_dot_note,
        show_dataset=show_dataset,
        show_colorbar=show_colorbar,
        show_scale_titles=show_scale_titles,
        show_favorable=show_favorable,
        show_header_divider=show_header_divider,
        show_column_divider=show_column_divider,
        colorbar_style=colorbar_style,
        show_model_label=show_model_label,
        show_ref_note=show_ref_note,
        show_summary_note=show_summary_note,
        letter_map={},
        page=page,
    )
    dest = ROOT / "exports" if folder is None else Path(folder).expanduser()
    groups = [[q] for q in qs] if layout == "pages" else [qs]
    results = []
    settings = {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.bbox": None,
        "text.usetex": False,
        "text.hinting": "none",
        "figure.autolayout": False,
        "figure.constrained_layout.use": False,
    }
    with mpl.rc_context(settings):
        for fp in who:
            for group in groups:
                stamp = "".join(group)
                if token(panel_letters) == "metric":
                    opt["letter_map"] = {q: opt["labels"]["letters"][q] for q in group}
                elif token(panel_letters) == "auto" and len(group) > 1:
                    opt["letter_map"] = {q: LETTERS[i] for i, q in enumerate(group)}
                else:
                    opt["letter_map"] = {}
                if hm:
                    scope = "all_FPs" if models == MODELS else "_".join(models)
                    base = f"By_FP_{stamp}_{scope}_{view}" + (
                        "_portrait"
                        if page == "portrait"
                        else f"_{page[0]:g}x{page[1]:g}in" if isinstance(page, tuple) else ""
                    )
                else:
                    base = f"Periodic_{stamp}_{fp or view}"
                    if token(inset) not in ("auto", "default"):
                        base += (
                            "_" + {"ef": "EF", "count": "Count", "none": "NoTable"}[opt["inset"]]
                        )
                if name:
                    base = (
                        name
                        + ("_" + fp if len(who) > 1 else "")
                        + ("_" + stamp if len(groups) > 1 else "")
                    )
                else:
                    base += f"_{dpi}dpi"
                pg = heatmaps(group, view, models, opt) if hm else periodic(group, view, fp, opt)
                results.extend(_export(pg, dest / base, dpi))
                del pg
                gc.collect()
    return results
