#!/usr/bin/env python3
# plot_tg6102_slc41a3_tracks.py
#
# 요청서: docs/data_contracts/tg6102_bulk_rnaseq_validation_request.md
#         (File 3 후속: IGV-like read mapping / coverage view)
#
# 목적
#   Slc41a3 유전자좌의 WT vs TG bulk RNA-seq 커버리지를 IGV처럼 샘플별 트랙으로
#   시각화한다. 6개 샘플 트랙 + TG-WT 차이 트랙 + gene model을 한 그림에 담아
#   "exon 1~9 상승 / exon 10~11 동등"을 직접 확인할 수 있게 한다.
#
# 입력
#   - inputs/tracks/{sample}.bw : CPM-normalized BigWig (1 bp bin)
#   - inputs/provenance.json    : library size
#   - inputs/data.csv           : exon-level mean depth / ratio
#   - GENCODE vM34 GTF          : canonical transcript 구조
#
# 출력
#   qc/slc41a3_igv_like_tracks.{png,pdf,svg}
#   qc/slc41a3_exon_depth_ratio.{png,pdf,svg}
#
# 사용법
#   /home/ngs/program/miniforge3/envs/rna-seq-pipeline/bin/python \
#     src/requests/plot_tg6102_slc41a3_tracks.py

import csv
import json
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyBigWig
from matplotlib.patches import Rectangle

GTF = (
    "/media/ngs/MainStorage/genome/mouse_GRCm39/"
    "gencode.vM34.primary_assembly.annotation.gtf"
)
TRANSCRIPT_ID = "ENSMUST00000044019.16"
CHROM = "chr6"
LOCUS_START = 90_580_000
LOCUS_END = 90_624_500
BIN_SIZE = 10

BASE = "raw_data/kyg-mouse-tg-transcriptome/slc41a3_exon_coverage/inputs"
QC_DIR = "raw_data/kyg-mouse-tg-transcriptome/slc41a3_exon_coverage/qc"

WT_SAMPLES = ["A-WT-01", "A-WT-02", "A-WT-03"]
TG_SAMPLES = ["A-TG-01", "A-TG-02", "A-TG-03"]
SAMPLES = WT_SAMPLES + TG_SAMPLES

WT_COLOR = "#2166AC"
TG_COLOR = "#B2182B"
THREE_PRIME_SHADE = "#D1E5F0"
BOUNDARY_COLOR = "#E66101"


def parse_transcript():
    exons, cds, utr = [], [], []
    with open(GTF) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if TRANSCRIPT_ID not in f[8]:
                continue
            m = re.search(r"exon_number (\d+)", f[8])
            if not m:
                continue
            rec = (int(f[3]), int(f[4]))
            if f[2] == "exon":
                exons.append((int(m.group(1)),) + rec)
            elif f[2] == "CDS":
                cds.append((int(m.group(1)),) + rec)
            elif f[2] == "UTR":
                utr.append((int(m.group(1)),) + rec)
    exons.sort()
    cds.sort()
    utr.sort()
    return exons, cds, utr


def binned_depth(bw, lib):
    vals = bw.values(CHROM, LOCUS_START, LOCUS_END, numpy=True)
    vals = np.nan_to_num(vals, nan=0.0) * lib / 1e6
    pad = (-len(vals)) % BIN_SIZE
    if pad:
        vals = np.pad(vals, (0, pad), mode="constant")
    binned = vals.reshape(-1, BIN_SIZE).mean(axis=1)
    x = LOCUS_START + (np.arange(len(binned)) + 0.5) * BIN_SIZE
    return x, binned


def add_exon_guides(ax, exons, label_side="top"):
    for _n, s, e in exons:
        ax.axvline(s / 1e6, color="0.85", lw=0.5, zorder=0)
        ax.axvline(e / 1e6, color="0.85", lw=0.5, zorder=0)


def add_region_shade(ax, exons):
    s = exons[9][1]
    e = exons[10][2]
    ax.axvspan(s / 1e6, e / 1e6, color=THREE_PRIME_SHADE, alpha=0.55, zorder=0, lw=0)


def plot_coverage(ax, x, y, color, label):
    ax.fill_between(
        x / 1e6, 0, y, step="mid", color=color, alpha=0.85, linewidth=0
    )
    ax.plot(x / 1e6, y, color=color, lw=0.4, alpha=0.9)
    ax.set_ylabel(label, rotation=0, ha="right", va="center", fontsize=7.5)
    ax.set_yticks([0, 20, 40])
    ax.tick_params(axis="y", labelsize=6, length=2, pad=1)
    ax.tick_params(axis="x", labelsize=7, length=2)
    ax.set_ylim(0, 45)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.5)
    ax.spines["bottom"].set_linewidth(0.5)
    ax.grid(axis="y", color="0.92", lw=0.5)
    ax.set_axisbelow(True)


def draw_gene_model(ax, exons, cds, utr):
    y0 = 0.45
    # intron line
    ax.plot(
        [exons[0][1] / 1e6, exons[-1][2] / 1e6],
        [y0, y0],
        color="0.35",
        lw=0.9,
        zorder=2,
    )
    # exon boxes: UTR light, CDS dark
    for _n, s, e in exons:
        ax.add_patch(
            Rectangle(
                (s / 1e6, y0 - 0.18),
                (e - s) / 1e6,
                0.36,
                facecolor="#BDBDBD",
                edgecolor="0.3",
                lw=0.4,
                zorder=3,
            )
        )
    for _n, s, e in cds:
        ax.add_patch(
            Rectangle(
                (s / 1e6, y0 - 0.26),
                (e - s) / 1e6,
                0.52,
                facecolor="#4D4D4D",
                edgecolor="0.2",
                lw=0.4,
                zorder=4,
            )
        )
    # strand arrows on introns
    for i in range(len(exons) - 1):
        mid = (exons[i][2] + exons[i + 1][1]) / 2e6
        ax.plot(
            mid, y0, marker=">", color="0.35", markersize=3.2, zorder=5
        )
    # exon numbers
    for n, s, e in exons:
        ax.text(
            (s + e) / 2e6,
            0.10,
            str(n),
            ha="center",
            va="center",
            fontsize=6,
            color="0.25",
        )
    # region brackets
    def bracket(x1, x2, y, text, color="0.35"):
        ax.plot([x1 / 1e6, x2 / 1e6], [y, y], color=color, lw=0.7)
        ax.plot([x1 / 1e6, x1 / 1e6], [y, y - 0.06], color=color, lw=0.7)
        ax.plot([x2 / 1e6, x2 / 1e6], [y, y - 0.06], color=color, lw=0.7)
        ax.text(
            (x1 + x2) / 2e6,
            y + 0.04,
            text,
            ha="center",
            va="bottom",
            fontsize=6.5,
            color="0.25",
        )

    bracket(exons[0][1], exons[8][2], 1.12, "5′ truncated passenger (Exons 1–9)")
    bracket(exons[9][1], exons[10][2], 1.12, "3′ intact (Exons 10–11)")
    ax.set_ylim(0, 1.35)
    ax.set_yticks([])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.5)
    ax.set_xlabel("chr6 position (Mb, GRCm39)", fontsize=8)


def plot_igv_like(exons, cds, utr, libs):
    x = None
    depths = {}
    for s in SAMPLES:
        bw = pyBigWig.open(os.path.join(BASE, "tracks", f"{s}.bw"))
        x, depths[s] = binned_depth(bw, libs[s])
        bw.close()

    wt_mean = np.mean([depths[s] for s in WT_SAMPLES], axis=0)
    tg_mean = np.mean([depths[s] for s in TG_SAMPLES], axis=0)
    delta = tg_mean - wt_mean

    fig = plt.figure(figsize=(13.5, 9.2))
    gs = fig.add_gridspec(
        8, 1, height_ratios=[1, 1, 1, 1, 1, 1, 1.5, 0.9], hspace=0.06
    )
    axes = []
    for i, s in enumerate(SAMPLES):
        ax = fig.add_subplot(gs[i])
        color = WT_COLOR if s in WT_SAMPLES else TG_COLOR
        plot_coverage(ax, x, depths[s], color, s)
        add_region_shade(ax, exons)
        add_exon_guides(ax, exons)
        axes.append(ax)
        if i < len(SAMPLES) - 1:
            ax.tick_params(axis="x", labelbottom=False)

    # group labels at left
    pos_wt = (axes[0].get_position().y0 + axes[2].get_position().y1) / 2
    pos_tg = (axes[3].get_position().y0 + axes[5].get_position().y1) / 2
    fig.text(
        0.025, pos_wt, "WT", rotation=90, ha="center", va="center",
        fontsize=11, fontweight="bold", color=WT_COLOR,
    )
    fig.text(
        0.025, pos_tg, "TG", rotation=90, ha="center", va="center",
        fontsize=11, fontweight="bold", color=TG_COLOR,
    )

    # delta track
    ax_d = fig.add_subplot(gs[6], sharex=axes[0])
    ax_d.fill_between(
        x / 1e6, 0, delta, where=delta >= 0, step="mid",
        color=TG_COLOR, alpha=0.55, linewidth=0,
    )
    ax_d.fill_between(
        x / 1e6, 0, delta, where=delta < 0, step="mid",
        color=WT_COLOR, alpha=0.55, linewidth=0,
    )
    ax_d.axhline(0, color="0.25", lw=0.7)
    # 50-bp moving average to guide the eye through bin-level noise
    kernel = np.ones(5) / 5
    ax_d.plot(
        x / 1e6,
        np.convolve(delta, kernel, mode="same"),
        color="0.15",
        lw=0.7,
        alpha=0.8,
    )
    ax_d.set_ylabel(
        "Δ depth\n(TG − WT)", rotation=0, ha="right", va="center", fontsize=7.5
    )
    ax_d.tick_params(axis="y", labelsize=6, length=2, pad=1)
    ax_d.tick_params(axis="x", labelbottom=False, length=2)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.spines["left"].set_linewidth(0.5)
    ax_d.spines["bottom"].set_linewidth(0.5)
    ax_d.grid(axis="y", color="0.92", lw=0.5)
    ax_d.set_axisbelow(True)
    add_region_shade(ax_d, exons)
    add_exon_guides(ax_d, exons)
    ymax = max(abs(delta.min()), abs(delta.max())) * 1.25
    ax_d.set_ylim(-ymax, ymax)
    # pooled region means from the delivered exon table
    ratio_rows = list(csv.DictReader(open(os.path.join(BASE, "data.csv"))))
    pooled = {}
    for key, ids in {
        "5p": [f"Exon_{i:02d}" for i in range(1, 10)],
        "3p": ["Exon_10", "Exon_11"],
    }.items():
        sub = [r for r in ratio_rows if r["exon_id"] in ids]
        length = sum(int(r["end"]) - int(r["start"]) + 1 for r in sub)
        wt = sum(
            float(r["mean_depth_WT"])
            * (int(r["end"]) - int(r["start"]) + 1)
            for r in sub
        ) / length
        tg = sum(
            float(r["mean_depth_TG"])
            * (int(r["end"]) - int(r["start"]) + 1)
            for r in sub
        ) / length
        pooled[key] = tg - wt
    ax_d.text(
        0.03, 0.82,
        f"Exons 1–9: Δ {pooled['5p']:+.2f}",
        transform=ax_d.transAxes, fontsize=6.5, color=TG_COLOR,
    )
    ax_d.text(
        0.98, 0.82,
        f"Exons 10–11: Δ {pooled['3p']:+.2f}",
        transform=ax_d.transAxes, fontsize=6.5, color="0.35",
        ha="right",
    )

    # gene model
    ax_g = fig.add_subplot(gs[7], sharex=axes[0])
    add_region_shade(ax_g, exons)
    add_exon_guides(ax_g, exons)
    draw_gene_model(ax_g, exons, cds, utr)

    # exon 9/10 boundary marker across tracks
    boundary = exons[9][1]
    for ax in axes + [ax_d]:
        ax.axvline(
            boundary / 1e6, color=BOUNDARY_COLOR, lw=0.9, ls=(0, (3, 2)),
            zorder=6,
        )
    axes[0].set_title(
        "Slc41a3 locus — bulk RNA-seq coverage (cortex, WT n=3 vs TG n=3)",
        fontsize=10.5,
        pad=8,
    )
    axes[0].set_xlim(LOCUS_START / 1e6, LOCUS_END / 1e6)

    fig.text(
        0.5, 0.005,
        "Coverage: BigWig CPM converted to read depth, 10-bp bins. "
        "Shaded: Exons 10–11 (3′ intact region). "
        "Orange dashed line: Exon 9/10 boundary.",
        ha="center",
        fontsize=6.5,
        color="0.35",
    )
    fig.subplots_adjust(left=0.10, right=0.98, top=0.94, bottom=0.08)

    os.makedirs(QC_DIR, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        path = os.path.join(QC_DIR, f"slc41a3_igv_like_tracks.{ext}")
        fig.savefig(path, dpi=300 if ext == "png" else None)
        print(f"[write] {path}")
    plt.close(fig)


def plot_exon_ratio():
    rows = list(csv.DictReader(open(os.path.join(BASE, "data.csv"))))
    labels = [r["exon_id"].replace("Exon_", "E") for r in rows]
    ratios = [float(r["depth_ratio"]) for r in rows]
    is_five = [r["region_type"] == "5_prime_truncated" for r in rows]
    colors = [TG_COLOR if f else "#4D4D4D" for f in is_five]

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    bars = ax.bar(range(len(rows)), ratios, color=colors, width=0.72, alpha=0.85)
    ax.axhline(1.0, color="0.25", lw=0.9, ls="--")
    ax.axhspan(1.3, 1.5, color=TG_COLOR, alpha=0.08, lw=0)
    ax.text(
        len(rows) - 0.4, 1.5, "expected 1.3–1.5",
        ha="right", va="bottom", fontsize=6.5, color=TG_COLOR,
    )
    for i, (b, v) in enumerate(zip(bars, ratios)):
        ax.text(
            b.get_x() + b.get_width() / 2,
            v + 0.06,
            f"{v:.2f}",
            ha="center",
            va="bottom",
            fontsize=6.5,
        )
    # highlight exon 7
    ax.annotate(
        "Exon 7\nreplicate variability",
        xy=(6, ratios[6]),
        xytext=(6.1, 2.4),
        fontsize=6.2,
        color="0.3",
        arrowprops=dict(arrowstyle="-", color="0.5", lw=0.6),
    )
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels(labels, fontsize=7)
    ax.set_ylabel("TG / WT mean depth ratio", fontsize=8)
    ax.set_xlabel("Slc41a3 coding exon", fontsize=8)
    ax.set_ylim(0, 3.6)
    ax.tick_params(axis="y", labelsize=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="0.92", lw=0.5)
    ax.set_axisbelow(True)
    ax.set_title("Exon-level coverage ratio (raw depth, n=3 per group)", fontsize=9.5)

    from matplotlib.patches import Patch

    ax.legend(
        handles=[
            Patch(facecolor=TG_COLOR, alpha=0.85, label="5′ truncated (Exons 1–9)"),
            Patch(facecolor="#4D4D4D", alpha=0.85, label="3′ intact (Exons 10–11)"),
        ],
        frameon=False,
        fontsize=6.5,
        loc="upper right",
    )
    fig.tight_layout()
    for ext in ("png", "pdf", "svg"):
        path = os.path.join(QC_DIR, f"slc41a3_exon_depth_ratio.{ext}")
        fig.savefig(path, dpi=300 if ext == "png" else None)
        print(f"[write] {path}")
    plt.close(fig)


def main():
    os.makedirs(QC_DIR, exist_ok=True)
    with open(os.path.join(BASE, "provenance.json")) as fh:
        libs = json.load(fh)["library_mapped_reads"]
    exons, cds, utr = parse_transcript()
    plot_igv_like(exons, cds, utr, libs)
    plot_exon_ratio()


if __name__ == "__main__":
    main()
