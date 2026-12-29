#!/usr/bin/env python3
"""Publication-oriented ChikScan workflow schematic (v0.2.0).

Generate a vector SVG, a vector PDF and a 600-dpi PNG by running
    python docs/chikscan_metro.py
Requires Matplotlib >= 3.6. No sequencing data or network access is needed.
The drawing summarises workflows/chikscan.nf; it is not a full execution DAG.
"""
from argparse import ArgumentParser
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib import rcParams

# Dimensions in millimetres; sized for a two-column manuscript figure.
WIDTH, HEIGHT = 190, 160
INK = "#20252B"
MUTED = "#565D64"
RULE = "#CFD5D9"
BLUE = "#27658A"
TEAL = "#258177"
ORANGE = "#B76822"
PURPLE = "#72518D"
GREY = "#505C66"

rcParams.update({
    "font.family": ["Liberation Sans", "DejaVu Sans", "sans-serif"],
    "font.size": 8.1,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "chikscan-metro-v020",
    "savefig.facecolor": "white",
})


def draw():
    fig = plt.figure(figsize=(WIDTH / 25.4, HEIGHT / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH)
    ax.set_ylim(0, HEIGHT)
    ax.set_aspect("equal")
    ax.axis("off")

    def text(x, y, value, *, size=8.1, weight="normal", color=INK,
             ha="center", va="center", **kwargs):
        return ax.text(x, y, value, fontsize=size, fontweight=weight,
                       color=color, ha=ha, va=va, linespacing=1.16,
                       zorder=5, **kwargs)

    def path(points, color, lw=1.55, ls="-"):
        x, y = zip(*points)
        ax.add_line(Line2D(x, y, color=color, lw=lw, linestyle=ls,
                           solid_capstyle="round", solid_joinstyle="round",
                           dash_capstyle="round", zorder=1))

    def arrow(x1, y1, x2, y2, color, *, lw=1.55):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                    color=color, mutation_scale=6,
                                    lw=lw, shrinkA=0, shrinkB=0, zorder=2))

    def station(x, y, color, terminal=False):
        ax.add_patch(Circle((x, y), 0.98, facecolor=color if terminal else "white",
                            edgecolor=color, lw=1.35, zorder=4))

    def title(letter, title, y):
        text(4, y, letter, size=12, weight="bold", ha="left")
        text(11, y, title, size=10.7, weight="bold", ha="left")

    def rule(y):
        path([(4, y), (186, y)], RULE, lw=0.50)

    def line_route(y, xs, names, color, *, labels_above=True,
                   last_terminal=True, start_terminal=True, emphasis=()):
        """Use an open station for a process and a filled terminal for data."""
        path([(xs[0], y), (xs[-1], y)], color)
        for i, (x, name) in enumerate(zip(xs, names)):
            station(x, y, color, terminal=(i == 0 and start_terminal) or
                    (i == len(xs) - 1 and last_terminal))
            text(x, y + 2.7 if labels_above else y - 2.7, name,
                 weight="bold" if i in emphasis else "normal",
                 va="bottom" if labels_above else "top")
        # One directional cue per gap, not arrowheads at every station.
        for x1, x2 in zip(xs, xs[1:]):
            mid = (x1 + x2) / 2
            arrow(mid - 1.3, y, mid + 1.3, y, color)

    title("a", "Read processing and genome reconstruction", 155)
    xs = [12, 32, 52, 72, 94, 115, 136, 157, 177]
    y = 120
    # Trimmed reads flow to reference selection and then the mapping backbone.
    path([(xs[0], y), (xs[3], y)], TEAL)
    path([(xs[3], y), (xs[7], y)], BLUE)
    path([(xs[7], y), (xs[8], y)], ORANGE)
    names = ["FASTQ +\nsample sheet", "Validate\nsample sheet", "Merge\nlanes",
             "fastp\nTrimming", "k-mer\nselection", "BWA-MEM\nAlignment",
             "SAMtools\nBAM + stats", "SAMtools\nDepth", "bcftools\nMasked\nconsensus + VCF"]
    colors = [TEAL] * 4 + [BLUE] * 4 + [ORANGE]
    for i, (x, name, color) in enumerate(zip(xs, names, colors)):
        station(x, y, color, terminal=(i == 0))
        text(x, y - 2.7, name, va="top", size=8.0)
        if i:
            mid = (xs[i-1] + x) / 2
            arrow(mid - 1.2, y, mid + 1.2, y, color)

    # Independent QC branches and a report collection rail.
    # Fastp JSON/HTML and software versions also enter MultiQC (labelled).
    path([(52, y), (52, 136), (52, 145), (18, 145)], TEAL, lw=1.1)
    path([(72, y), (72, 136), (72, 145), (52, 145)], TEAL, lw=1.1)
    arrow(52, 129, 52, 132, TEAL, lw=1.1)
    arrow(72, 129, 72, 132, TEAL, lw=1.1)
    station(52, 136, TEAL)
    station(72, 136, TEAL)
    station(18, 145, TEAL, terminal=True)
    arrow(29, 145, 24, 145, TEAL, lw=1.1)
    text(48.5, 136, "FastQC\nraw", ha="right")
    text(75.5, 136, "FastQC\ntrimmed", ha="left")
    text(18, 141.7, "MultiQC", weight="bold", va="top")
    text(18, 136.8, "+ fastp reports\n+ software versions", size=7.3, color=MUTED, va="top")

    # The mapping FASTA is prepared independently of the read path.
    path([(169, 143), (123, 143), (94, 143), (94, y)], BLUE, lw=1.1)
    station(169, 143, BLUE, terminal=True)
    station(123, 143, BLUE)
    arrow(151, 143, 147, 143, BLUE, lw=1.1)
    arrow(94, 130, 94, 125, BLUE, lw=1.1)
    text(169, 146, "Mapping FASTA\n+ optional GFF", va="bottom")
    text(123, 146, "Validate\nreference panel", va="bottom")
    text(145, 135.0, "Selected FASTA, BAM and depth\nfeed consensus generation.",
         color=MUTED, size=7.5)

    rule(106.6)
    title("b", "Genome analysis and interpretation", 102.6)
    # Group related processes rather than duplicate intermediate channels.
    # First column uses the outputs produced in panel a (and panel inputs).
    line_route(88, [15, 83, 175],
               ["Depth + GFF", "Gene / domain coverage", "Coverage tables"],
               BLUE, emphasis=(2,))

    # Variant table and amino-acid annotations are siblings, not sequential.
    yv = 74
    path([(15, yv), (46, yv), (51, yv+3), (175, yv+3)], ORANGE)
    path([(46, yv), (51, yv-3), (175, yv-3)], ORANGE)
    station(15, yv, ORANGE, terminal=True)
    text(15, yv+2.8, "VCF", va="bottom")
    station(83, yv+3, ORANGE)
    station(83, yv-3, ORANGE)
    station(175, yv+3, ORANGE, terminal=True)
    station(175, yv-3, ORANGE, terminal=True)
    text(83, yv+5.4, "Variant tabulation", va="bottom")
    text(83, yv-5.4, "Amino-acid annotation*", va="top")
    text(175, yv+5.4, "Nucleotide variants", weight="bold", va="bottom")
    text(175, yv-5.4, "Protein changes", weight="bold", va="top")
    arrow(116, yv+3, 120, yv+3, ORANGE)
    arrow(116, yv-3, 120, yv-3, ORANGE)

    line_route(54.5, [15, 65, 120, 175],
               ["Consensus +\ngenotype panel", "Edlib\nNearest reference",
                "C1 evidence\nscreen", "Raw + reportable\ngenotype"],
               PURPLE, emphasis=(3,))
    text(120, 51.3, "Evidence sufficiency, not probability", size=7.2,
         color=MUTED, va="top")

    line_route(38.5, [15, 65, 120, 175],
               ["Consensus +\nmean depth", "Mean-depth\ninclusion",
                "UPGMA\n+ reference panel", "Distance tree\n+ metadata"],
               GREY, emphasis=(3,))
    text(120, 35.3, "Genotype CSV used for metadata", size=7.2,
         color=MUTED, va="top")

    rule(30)
    title("c", "Batch synthesis", 25.5)
    line_route(12, [22, 70, 119, 175],
               ["BAM stats, depth,\ncoverage, consensus + VCF", "Sample\nsummary",
                "Batch\nsummary", "HTML / PDF\nreports"],
               GREY, emphasis=(3,))
    text(175, 8.7, "+ genotypes, tree, gene coverage", color=MUTED,
         va="top", ha="right", size=7.2)
    text(4, 3.1, "*Requires selected mapping FASTA and compatible GFF. "
         "Optional modules shown; see the workflow for skip flags.",
         ha="left", color=MUTED, size=6.9)

    return fig


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--formats", nargs="+", choices=["svg", "pdf", "png"],
                        default=["svg", "pdf", "png"])
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    fig = draw()
    for fmt in args.formats:
        metadata = {"Date": None, "Title": "ChikScan v0.2.0 workflow",
                    "Description": "Schematic of read processing, genome reconstruction, parallel genome analyses and batch reporting."} if fmt == "svg" else (
            {"CreationDate": None, "ModDate": None} if fmt == "pdf" else {})
        fig.savefig(args.outdir / f"chikscan_metro.{fmt}", dpi=600,
                    metadata=metadata)
    plt.close(fig)


if __name__ == "__main__":
    main()
