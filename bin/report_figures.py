"""Figures of the report, drawn from the results model (imported by render_report_inputs.py)."""
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Categorical slots in fixed order (validated for colour-vision deficiency); brand navy/teal
BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"
NAVY, TEAL = "#063371", "#0b94aa"
TEXT, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"

plt.rcParams.update({
    "figure.dpi": 200, "savefig.bbox": "tight", "figure.facecolor": "white",
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.edgecolor": GRID, "axes.labelcolor": MUTED, "text.color": TEXT,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.major.size": 0, "ytick.major.size": 0,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "lines.linewidth": 1.6, "lines.solid_capstyle": "round",
})


def _save(fig, path):
    fig.savefig(path)
    plt.close(fig)


def busco_bars(rows, lineage, n, path):
    """rows: list of (label, single, duplicated, fragmented, missing) in %."""
    fig, ax = plt.subplots(figsize=(6.2, 0.55 * len(rows) + 1.0))
    names = [r[0] for r in rows]
    left = np.zeros(len(rows))
    for i, (label, colour) in enumerate((("Complete, single copy", BLUE), ("Complete, duplicated", ORANGE),
                                         ("Fragmented", AQUA), ("Missing", YELLOW))):
        values = np.array([r[i + 1] or 0 for r in rows])
        ax.barh(names, values, left=left, height=0.42, color=colour, edgecolor="white", linewidth=1.5, label=label)
        left += values
    for y, r in enumerate(rows):
        if r[1]:
            ax.text(r[1] / 2, y, f"{r[1]:.1f} %", color="white", ha="center", va="center", fontweight="bold")
    title = f"BUSCO completeness ({lineage}" + (f", n = {int(n):,}" if n else "") + ")"
    ax.set(title=title, xlabel="BUSCOs (%)", xlim=(0, 100))
    ax.grid(axis="y", visible=False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.45 if len(rows) < 3 else -0.25), ncol=4,
              handlelength=1, columnspacing=1.2)
    _save(fig, path)


def nx_curves(series, path):
    """series: list of (label, contig lengths). Step curves of contig length against Nx."""
    fig, ax = plt.subplots(figsize=(6.2, 2.8))
    for (label, lengths), colour in zip(series, (BLUE, ORANGE, AQUA)):
        s = np.sort(np.asarray(lengths, dtype=float))[::-1]
        if not len(s):
            continue
        x = np.concatenate([[0], np.cumsum(s) / s.sum() * 100])
        ax.step(x, np.concatenate([[s[0]], s]) / 1e6, where="pre", color=colour, label=label)
    ax.axvline(50, color=MUTED, linewidth=0.8)
    ax.set(title="Contiguity (Nx)", xlabel="Nx (%)", ylabel="Contig length (Mb)", xlim=(0, 100), ylim=(0, None))
    if len(series) > 1:
        ax.legend(loc="upper right")
    _save(fig, path)


def repeat_landscape(landscape_bp, genome_bp, path):
    """landscape_bp: {class: [bp at divergence 0, 1, ...]} -> stacked % of genome."""
    groups = {"DNA": "DNA transposons", "LINE": "LINEs", "LTR": "LTR elements", "SINE": "SINEs"}
    merged = {}
    for cls, values in landscape_bp.items():
        key = groups.get(cls, "Other and unclassified")
        merged.setdefault(key, np.zeros(51))
        v = np.asarray(values[:51], dtype=float)
        merged[key][:len(v)] += v
    order = [g for g in ("DNA transposons", "LINEs", "LTR elements", "SINEs", "Other and unclassified") if g in merged]
    fig, ax = plt.subplots(figsize=(6.2, 2.9))
    bottom = np.zeros(51)
    for g, colour in zip(order, (BLUE, ORANGE, AQUA, YELLOW, MAGENTA)):
        pct = merged[g] / genome_bp * 100
        ax.bar(np.arange(51), pct, bottom=bottom, width=0.82, color=colour, label=g)
        bottom += pct
    ax.set(title="Repeat landscape", xlabel="Kimura substitution level (%)", ylabel="Genome (%)", xlim=(-1, 50))
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper right")
    _save(fig, path)


def parse_newick(text):
    """Minimal Newick parser: nested dicts with name, length, children."""
    text = text.strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        children = []
        if text[pos] == "(":
            pos += 1
            while True:
                children.append(node())
                if text[pos] == ",":
                    pos += 1
                    continue
                pos += 1
                break
        start = pos
        while pos < len(text) and text[pos] not in ",()":
            pos += 1
        label, _, length = text[start:pos].partition(":")
        return {"name": label, "length": float(length or 0), "children": children}

    return node()


def tree(newick, title, highlight, path):
    """Rectangular phylogram; tips containing `highlight` are marked as this study."""
    root = parse_newick(newick)
    tips = []

    def layout(n, x):
        n["x"] = x + n["length"]
        if n["children"]:
            for child in n["children"]:
                layout(child, n["x"])
            n["y"] = (n["children"][0]["y"] + n["children"][-1]["y"]) / 2
        else:
            n["y"] = len(tips)
            tips.append(n)

    layout(root, 0)
    depth = max(t["x"] for t in tips) or 1
    fig, ax = plt.subplots(figsize=(6.6, 0.36 * len(tips) + 1.0))

    def draw(n):
        for child in n["children"]:
            ax.plot([n["x"], n["x"]], [n["y"], child["y"]], color=NAVY, linewidth=1.3)
            ax.plot([n["x"], child["x"]], [child["y"], child["y"]], color=NAVY, linewidth=1.3)
            draw(child)
        if n["children"] and n["name"]:
            ax.text(n["x"] - depth * 0.008, n["y"] - 0.12, n["name"], ha="right", va="bottom", fontsize=6.5, color=MUTED)

    draw(root)
    for tip in tips:
        ours = bool(highlight) and highlight in tip["name"].split("_")
        label = tip["name"].replace("_", " ")
        if ours:
            label = label.replace(highlight, "").strip() + f"  {highlight} (this study)"
            ax.scatter([tip["x"]], [tip["y"]], s=34, color=TEAL, zorder=3, edgecolor="white", linewidth=0.8)
        ax.text(tip["x"] + depth * 0.02, tip["y"], label, va="center", fontsize=8.5, fontstyle="italic",
                fontweight="bold" if ours else "normal", color=TEAL if ours else TEXT)
    bar = 10 ** math.floor(math.log10(depth / 4))
    y_bar = len(tips) - 0.35
    ax.plot([0, bar], [y_bar, y_bar], color=MUTED, linewidth=1.2)
    ax.text(0, y_bar + 0.18, f"{bar:g} substitutions per site", ha="left", va="top", fontsize=7, color=MUTED)
    ax.set(xlim=(-depth * 0.02, depth * 1.75), ylim=(len(tips) - 0.1, -0.7))
    ax.set_title(title)
    ax.axis("off")
    _save(fig, path)
