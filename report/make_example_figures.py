"""Example figures for the report template. All data are simulated.

Usage: python make_example_figures.py [output_dir]   (requires matplotlib, numpy)
In the real report most figures come from the tools themselves (NanoPlot,
GenomeScope2, Merqury); the others are redrawn from the pipeline tables.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent / "figures")
out.mkdir(exist_ok=True)
rng = np.random.default_rng(7)

# Categorical slots, fixed order (colour-vision-deficiency validated)
BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"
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


def save(fig, name):
    fig.savefig(out / f"{name}.png")
    plt.close(fig)


# 1. Read length distribution (bases per length bin)
lengths = rng.lognormal(mean=9.45, sigma=0.75, size=200_000)
bins = np.linspace(0, 80_000, 81)
weights, _ = np.histogram(lengths, bins=bins, weights=lengths)
fig, ax = plt.subplots(figsize=(6.2, 2.8))
ax.bar(bins[:-1] / 1e3, weights / weights.sum() * 100, width=0.8, align="edge", color=BLUE)
srt = np.sort(lengths)[::-1]
n50 = srt[np.searchsorted(np.cumsum(srt), srt.sum() / 2)] / 1e3
ax.axvline(n50, color=MUTED, linewidth=0.8)
ax.text(n50 + 0.7, ax.get_ylim()[1] * 0.92, f"N50 {n50:.1f} kb", color=MUTED, va="top")
print(f"reads: N50 {n50:.1f} kb, mean {lengths.mean() / 1e3:.1f} kb")
ax.set(title="Read length distribution, filtered reads", xlabel="Read length (kb)", ylabel="Bases (%)", xlim=(0, 80))
ax.grid(axis="x", visible=False)
save(fig, "read_lengths")

# 2. k-mer spectrum with fitted model
cov = np.arange(1, 141)
def peak(mu, sd, h): return h * np.exp(-0.5 * ((cov - mu) / sd) ** 2)
model = peak(30, 5.5, 2.1e6) + peak(60, 8, 1.15e7) + peak(120, 14, 6e5)
errors = 4e7 * np.exp(-cov / 1.6)
observed = (model + errors) * rng.normal(1, 0.02, cov.size)
fig, ax = plt.subplots(figsize=(6.2, 2.8))
ax.fill_between(cov, observed / 1e6, color=BLUE, alpha=0.10, linewidth=0)
ax.plot(cov, observed / 1e6, color=BLUE, label="Observed")
ax.plot(cov, model / 1e6, color=ORANGE, label="Fitted model")
ax.annotate("heterozygous", (30, 2.3), (14, 6.5), color=MUTED, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
ax.annotate("homozygous", (60, 11.7), (74, 11.2), color=MUTED)
ax.set(title="k-mer spectrum (k = 21)", xlabel="k-mer coverage", ylabel="Distinct k-mers (millions)", xlim=(0, 140), ylim=(0, 13.5))
ax.legend(loc="upper right")
save(fig, "kmer_spectrum")

# 3. Nx curves of the two candidates
def nx_curve(sizes):
    s = np.sort(sizes)[::-1]
    return np.concatenate([[0], np.cumsum(s) / s.sum() * 100]), np.concatenate([[s[0]], s]) / 1e6
hifiasm = np.concatenate([rng.uniform(18, 41, 22) * 1e6, rng.lognormal(13.2, 1.3, 120)])
flye = np.concatenate([rng.uniform(4, 19, 62) * 1e6, rng.lognormal(11.75, 1.3, 256)])
fig, ax = plt.subplots(figsize=(6.2, 2.8))
for sizes, colour, label in ((hifiasm, BLUE, "hifiasm"), (flye, ORANGE, "Flye")):
    x, y = nx_curve(sizes)
    srt = np.sort(sizes)[::-1]
    i50 = np.searchsorted(np.cumsum(srt), srt.sum() / 2)
    print(f"{label}: {sizes.size} contigs, {sizes.sum() / 1e6:.1f} Mb, N50 {srt[i50] / 1e6:.1f} Mb, L50 {i50 + 1}, largest {srt[0] / 1e6:.1f} Mb")
    ax.step(x, y, where="pre", color=colour, label=label)
ax.axvline(50, color=MUTED, linewidth=0.8)
ax.text(51, ax.get_ylim()[1] * 0.95, "N50", color=MUTED, va="top")
ax.set(title="Contiguity of the candidate assemblies", xlabel="Nx (%)", ylabel="Contig length (Mb)", xlim=(0, 100), ylim=(0, None))
ax.legend(loc="upper right")
save(fig, "nx_curve")

# 4. BUSCO: stacked horizontal bars
rows = ["Proteome", "Genome"]
busco = {"Complete, single copy": [91.4, 96.4], "Complete, duplicated": [1.7, 1.2],
         "Fragmented": [2.6, 0.9], "Missing": [4.3, 1.5]}
fig, ax = plt.subplots(figsize=(6.2, 1.9))
left = np.zeros(len(rows))
for (label, values), colour in zip(busco.items(), (BLUE, ORANGE, AQUA, YELLOW)):
    ax.barh(rows, values, left=left, height=0.42, color=colour, edgecolor="white", linewidth=1.5, label=label)
    left += values
for y, single in enumerate(busco["Complete, single copy"]):
    ax.text(single / 2, y, f"{single:.1f} %", color="white", ha="center", va="center", fontweight="bold")
ax.set(title="BUSCO completeness (actinopterygii_odb12.2, n = 9,048)", xlabel="BUSCOs (%)", xlim=(0, 100))
ax.grid(axis="y", visible=False)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.38), ncol=4, handlelength=1, columnspacing=1.2)
save(fig, "busco")

# 5. Contamination screen: GC against coverage per contig
n = 139
gc = rng.normal(41.5, 1.6, n)
depth = rng.normal(58, 5, n)
size = rng.lognormal(14.5, 1.8, n)
fig, ax = plt.subplots(figsize=(6.2, 3.2))
ax.scatter(gc, depth, s=8 + np.sqrt(size) / 60, color=BLUE, edgecolor="white", linewidth=0.6, label="Retained (139 contigs)")
ax.scatter([62.1, 63.4, 60.8], [9, 14, 11], s=[30, 22, 18], color=ORANGE, edgecolor="white", linewidth=0.6,
           label="Removed: Bacteria (3 contigs)")
ax.scatter([38.2], [1480], s=30, color=AQUA, edgecolor="white", linewidth=0.6, label="Mitogenome")
ax.set_yscale("log")
ax.set(title="Contamination screen: GC content against read depth", xlabel="GC (%)", ylabel="Read depth (log scale)", xlim=(34, 68))
ax.legend(loc="center right")
save(fig, "contamination")

# 6. Repeat landscape: genome share by Kimura divergence and class
div = np.arange(0, 50)
def land(mu, sd, h): return h * np.exp(-0.5 * ((div - mu) / sd) ** 2)
classes = {"DNA transposons": land(9, 6, 1.05) + land(24, 7, 0.35), "LINEs": land(12, 7, 0.30),
           "LTR elements": land(6, 4, 0.34), "SINEs": land(15, 5, 0.09), "Unclassified": land(18, 9, 0.36)}
fig, ax = plt.subplots(figsize=(6.2, 2.9))
bottom = np.zeros(div.size)
for (label, values), colour in zip(classes.items(), (BLUE, ORANGE, AQUA, YELLOW, MAGENTA)):
    ax.bar(div, values, bottom=bottom, width=0.82, color=colour, label=label)
    bottom += values
ax.set(title="Repeat landscape", xlabel="Kimura substitution level (%)", ylabel="Genome (%)", xlim=(-1, 50))
ax.grid(axis="x", visible=False)
ax.legend(loc="upper right")
save(fig, "repeat_landscape")

# 7. Phylogenetic trees, drawn from Newick files (example trees in trees/)
NAVY, TEAL = "#063371", "#0b94aa"


def parse_newick(text):
    """Minimal Newick parser: returns nested dicts with name, length, children."""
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
                pos += 1                       # closing bracket
                break
        start = pos
        while pos < len(text) and text[pos] not in ",()":
            pos += 1
        label, _, length = text[start:pos].partition(":")
        return {"name": label, "length": float(length or 0), "children": children}

    return node()


def draw_tree(newick_file, name, title, highlight):
    tree = parse_newick(Path(newick_file).read_text())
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

    layout(tree, 0)
    depth = max(t["x"] for t in tips)
    fig, ax = plt.subplots(figsize=(6.6, 0.36 * len(tips) + 1.0))

    def draw(n):
        for child in n["children"]:
            ax.plot([n["x"], n["x"]], [n["y"], child["y"]], color=NAVY, linewidth=1.3, solid_capstyle="round")
            ax.plot([n["x"], child["x"]], [child["y"], child["y"]], color=NAVY, linewidth=1.3, solid_capstyle="round")
            draw(child)
        if n["children"] and n["name"]:        # support value on internal nodes
            ax.text(n["x"] - depth * 0.008, n["y"] - 0.12, n["name"], ha="right", va="bottom", fontsize=6.5, color=MUTED)

    draw(tree)
    for tip in tips:
        ours = highlight in tip["name"]
        label = tip["name"].replace("_", " ")
        if ours:
            label = label.replace(highlight, "").strip() + f"  {highlight} (this study)"
            ax.scatter([tip["x"]], [tip["y"]], s=34, color=TEAL, zorder=3, edgecolor="white", linewidth=0.8)
        ax.text(tip["x"] + depth * 0.02, tip["y"], label, va="center", fontsize=8.5, fontstyle="italic",
                fontweight="bold" if ours else "normal", color=TEAL if ours else TEXT)
    bar = 0.05
    y_bar = len(tips) - 0.35
    ax.plot([0, bar], [y_bar, y_bar], color=MUTED, linewidth=1.2)
    ax.text(0, y_bar + 0.18, f"{bar} substitutions per site", ha="left", va="top", fontsize=7, color=MUTED)
    ax.set(xlim=(-depth * 0.02, depth * 1.75), ylim=(len(tips) - 0.1, -0.7))
    ax.set_title(title)
    ax.axis("off")
    save(fig, name)


trees = Path(__file__).parent / "trees"
draw_tree(trees / "mitogenome.nwk", "tree_mitogenome", "Mitochondrial phylogeny", "EF-001")
draw_tree(trees / "phylogenomic.nwk", "tree_phylogenomic", "Nuclear phylogeny", "EF-001")

print(f"Figures written to {out}")
