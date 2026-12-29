#!/usr/bin/env python3
"""Generate ChikScan's continuous metro-map diagram.

The schematic summarizes the default Nextflow DSL2 workflow (v0.2.1).
Shared track = shared processing; colored branches = parallel analyses.
It is a conceptual process map, not a literal Nextflow execution DAG.
The visual approach is inspired by nf-core's workflow-schematic convention;
all geometry and labels are specific to ChikScan.
Requires matplotlib >= 3.6; no input data or network access.

    python docs/chikscan_metro.py
"""
from argparse import ArgumentParser
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.path import Path as MplPath
from matplotlib.patches import Circle, PathPatch, FancyBboxPatch, FancyArrowPatch

W, H = 270, 130
INK = "#252B2C"
MUTED = "#505A5C"
PANEL = "#F4F5F4"
READ = "#277E78"
MAP = "#2B6285"
COVERAGE = "#31866A"
VARIANT = "#BC661E"
GENOTYPE = "#775498"
TREE = "#4C718C"
REPORT = "#606B70"

rcParams.update({
    "font.family": ["Liberation Sans", "DejaVu Sans", "sans-serif"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "chikscan-metro-continuous",
    "savefig.facecolor": "white",
    "font.size": 9,
})


def rounded_path(points, radius=2.7):
    """Smooth bends without moving line endpoints or station coordinates."""
    import numpy as np
    p = [np.array(z, dtype=float) for z in points]
    vertices, codes = [p[0]], [MplPath.MOVETO]
    for i in range(1, len(p) - 1):
        u, v = p[i - 1] - p[i], p[i + 1] - p[i]
        a, b = np.linalg.norm(u), np.linalg.norm(v)
        if not a or not b:
            continue
        r = min(radius, a / 3, b / 3)
        vertices.extend([p[i] + r * u / a, p[i], p[i] + r * v / b])
        codes.extend([MplPath.LINETO, MplPath.CURVE3, MplPath.CURVE3])
    vertices.append(p[-1])
    codes.append(MplPath.LINETO)
    return MplPath(vertices, codes)


def draw():
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, W), ylim=(0, H), aspect="equal")
    ax.axis("off")

    def txt(x, y, s, *, size=9, weight="normal", color=INK,
            ha="center", va="center", **kwargs):
        return ax.text(x, y, s, fontsize=size, fontweight=weight,
                       color=color, ha=ha, va=va, linespacing=1.12,
                       zorder=7, **kwargs)

    def band(x0, x1, title, bottom=8):
        ax.add_patch(FancyBboxPatch((x0, bottom), x1 - x0, 116-bottom,
                                   boxstyle="round,pad=0,rounding_size=1.5",
                                   facecolor=PANEL, edgecolor="none",
                                   zorder=0))
        txt((x0+x1)/2, 121.1, title, size=10.0, weight="bold")

    def rail(points, color, *, lw=3.1, radius=2.7, style="-", z=2):
        ax.add_patch(PathPatch(rounded_path(points, radius), facecolor="none",
                               edgecolor=color, lw=lw, capstyle="round",
                               joinstyle="round", linestyle=style, zorder=z))

    def arrow(a, b, color, lw=1.8):
        ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>", color=color,
                                    mutation_scale=9, lw=lw, shrinkA=0,
                                    shrinkB=0, zorder=4))

    def stop(x, y, color, kind="process"):
        if kind == "input" or kind == "output":
            radius, fill, edge, lw = 1.65, color, color, 0.8
        elif kind == "join":
            radius, fill, edge, lw = 0.95, color, color, .7
        else:
            radius, fill, edge, lw = 1.58, "white", INK, 1.3
        ax.add_patch(Circle((x,y), radius, facecolor=fill,
                            edgecolor=edge, lw=lw, zorder=6))

    def label(x,y,tool,detail=None,*,side="below",ha="center",size=9):
        d=1 if side=="above" else -1
        va="bottom" if d==1 else "top"
        if detail and d==1:
            txt(x,y+2.8,detail,size=7.8,color=MUTED,va=va,ha=ha)
            txt(x,y+6.0,tool,size=size,weight="bold",va=va,ha=ha)
        else:
            txt(x,y+d*2.8,tool,size=size,weight="bold",va=va,ha=ha)
            if detail:
                txt(x,y-6.3,detail,size=7.8,color=MUTED,va="top",ha=ha)

    # Light stage fields; the map itself is continuous across them.
    band(3,67,"Read preparation",bottom=48)
    band(69,132,"Reference-guided mapping",bottom=48)
    band(134,160,"Reconstruction",bottom=48)
    band(162,230,"Genome analysis")
    band(232,267,"Batch reporting")

    # Shared backbone. Mapping and genome calling are not alternative routes.
    y=66
    rail([(10,y),(59,y)], READ)
    rail([(59,y),(127,y)], MAP)
    rail([(127,y),(148,y),(158,y)], VARIANT)
    for x,c,k in [(10,READ,"input"),(26,READ,"process"),(42,READ,"process"),
                  (59,READ,"process"),(79,MAP,"process"),(96,MAP,"process"),
                  (112,MAP,"process"),(127,MAP,"process"),(148,VARIANT,"process")]:
        stop(x,y,c,k)
    label(10,y,"FASTQ","sample sheet",size=8.5)
    label(26,y,"Validate","input",size=8.5)
    label(42,y,"Merge","lanes",size=8.5)
    label(59,y,"fastp","trimming",size=8.5)
    label(79,y,"k-mer","selection",size=8.5)
    label(96,y,"BWA-MEM","alignment",size=8.5)
    label(112,y,"SAMtools","BAM + stats",side="above",size=8.5)
    label(127,y,"SAMtools","depth",size=8.5)
    label(145.5,y,"bcftools","masked\nconsensus + VCF",size=8.5)
    arrow((66,y),(71,y),MAP)
    
    # Independent FastQC analyses; QC artefacts are collected by MultiQC.
    rail([(42,y),(42,101)], READ, lw=2)
    rail([(59,y),(59,101),(19,101)], READ, lw=2)
    stop(42,101,READ,"join")
    for x in (42,59):
        stop(x,87,READ)
    stop(19,101,READ,"output")
    label(19,101,"MultiQC","fastp + versions",side="below",size=8.5)
    txt(38.7,89.0,"FastQC",ha="right",size=8.5,weight="bold")
    txt(38.7,85.1,"raw reads",ha="right",size=7.8,color=MUTED)
    txt(55.7,89.0,"FastQC",ha="right",size=8.5,weight="bold")
    txt(55.7,85.1,"trimmed",ha="right",size=7.8,color=MUTED)
    arrow((29,101),(23,101),READ,lw=1.5)

    # Mapping reference input. GFF feeds annotation modules where required.
    rail([(121,104),(100,104),(82,104),(79,101),(79,y)], MAP,lw=2.0)
    stop(121,104,MAP,"input")
    stop(100,104,MAP)
    label(121,104,"FASTA / GFF",side="above",size=8.5)
    label(100,104,"Validate","references",side="below",size=8.5)
    arrow((79,81),(79,73),MAP,lw=1.5)

    # Depth supplies a distinct coverage route.
    rail([(127,y),(139,78),(160,99),(181,99),(220,99)], COVERAGE)
    stop(181,99,COVERAGE)
    stop(220,99,COVERAGE,"output")
    label(181,99,"Gene coverage","GFF required",side="above",size=9)
    label(220,99,"Coverage","CSV",side="above",size=8.6)

    # Variant outputs are siblings. Both originate from the bcftools VCF.
    rail([(158,y),(171,79),(181,79),(220,79)], VARIANT)
    stop(181,79,VARIANT)
    stop(220,79,VARIANT,"output")
    label(181,79,"Variant table",side="above",size=9)
    label(220,79,"Nucleotide","variants",side="above",size=8.5)
    rail([(158,y),(181,y),(220,y)], VARIANT)
    stop(181,y,VARIANT)
    stop(220,y,VARIANT,"output")
    label(181,y,"AA annotation","FASTA + GFF",side="above",size=9)
    label(220,y,"Protein","changes",side="above",size=8.5)

    # Consensus genotyping; raw classification is retained when C1 fails.
    rail([(158,y),(173,51),(181,51),(203,51),(220,51)], GENOTYPE)
    stop(181,51,GENOTYPE)
    stop(203,51,GENOTYPE)
    stop(220,51,GENOTYPE,"output")
    label(181,51,"Edlib","genotype panel",side="below",size=9)
    label(203,51,"C1","evidence screen",side="below",size=9)
    label(220,51,"Genotype","raw + reportable",side="above",size=8.5)
    
    # The tree uses a separate mean-depth screen, not C1.
    rail([(158,y),(158,40),(170,28),(181,28),(203,28),(220,28)], TREE)
    stop(181,28,TREE)
    stop(203,28,TREE)
    stop(220,28,TREE,"output")
    label(181,28,"Mean depth","inclusion filter",side="above",size=9)
    label(203,28,"UPGMA","reference panel",side="above",size=9)
    label(220,28,"Tree","metadata",side="above",size=8.5)

    # Sample summaries use BAM stats, depth, gene coverage, consensus and VCF.
    # Avoid implying that final reporting consumes variant/AA CSVs directly.
    rail([(110,16),(172,16),(190,16),(215,16),(242,16)], REPORT,lw=2.8)
    stop(110,16,REPORT,"input")
    stop(172,16,REPORT)
    stop(215,16,REPORT)
    label(110,16,"BAM, depth, coverage","consensus + VCF",side="above",size=8.4)
    label(172,16,"Sample summary",side="below",size=8.5)
    label(215,16,"Batch summary",side="below",size=8.5)

    # Shared report collector: only the outputs actually used by FINAL_REPORT.
    rail([(220,99),(238,99),(243,94),(243,20),(247,16),(260,16)],
         REPORT,lw=2.4)
    rail([(220,51),(243,51)],REPORT,lw=2.4)
    rail([(220,28),(243,28)],REPORT,lw=2.4)
    rail([(242,16),(260,16)], REPORT,lw=2.4)
    for yy in (51,28):
        stop(243,yy,REPORT,"join")
    stop(260,16,REPORT,"output")
    arrow((243,42),(243,36),REPORT,lw=1.5)
    label(264,16,"HTML / PDF","reports",side="above",ha="right",size=9)

    # Route key, separate from the data path. Color supplements direct labels.
    txt(5,42.4,"Analysis routes",weight="bold",size=9.3,ha="left")
    for x,yy,c,name in [
        (6,35,READ,"Read preparation / QC"), (6,27,MAP,"Read mapping"),
        (6,19,COVERAGE,"Coverage"), (6,11,VARIANT,"Consensus / variants"),
        (53,35,GENOTYPE,"Genotype evidence"), (53,27,TREE,"Distance tree"),
        (53,19,REPORT,"Batch reporting"),
    ]:
        rail([(x,yy),(x+6,yy)],c,lw=2.5)
        txt(x+8,yy,name,ha="left",size=8.2)
    txt(5,3.2,"Filled station: data / output  |  Open station: process  |  "
        "Default workflow; optional modules shown. Routes summarize dependencies, not schedule.",
        size=7.6,color=MUTED,ha="left")
    return fig


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--outdir",type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument("--formats",nargs="+",choices=["svg","pdf","png"],
                        default=["svg","pdf","png"])
    args=parser.parse_args()
    args.outdir.mkdir(parents=True,exist_ok=True)
    fig=draw()
    for fmt in args.formats:
        metadata=({"Date":None,"Title":"ChikScan v0.2.1 workflow metro map",
                   "Description":"A continuous schematic of ChikScan's default workflow."}
                  if fmt=="svg" else
                  {"CreationDate":None,"ModDate":None} if fmt=="pdf" else {})
        fig.savefig(args.outdir/f"chikscan_metro.{fmt}",dpi=600,metadata=metadata)
    plt.close(fig)


if __name__=="__main__":
    main()
