#!/usr/bin/env python3
"""
Heatmap of FastQC "Per base N content" for all samples x all read positions.

Reads every *_fastqc.zip under a folder (recursively) and makes one heatmap
per read (R1, R2): rows = samples, columns = raw read position (cycle),
colour = % of reads with N at that position. Also writes the matrices as TSV.

Rows are sorted by the mean N % inside the kept region (if given), otherwise
over the whole read, so the worst samples are at the top.

Example (truncLen [282, 225]; kept region ends at 27 + truncLen):
    python fastqc_n_heatmap.py /path/to/fastqc_dir -o hvtn_N \
        --keep-r1 1-309 --keep-r2 1-252

Outputs:
    hvtn_N_heatmap.png      R1 and R2 heatmaps (+ per-position mean / max line plot)
    hvtn_N_R1_matrix.tsv    samples x positions, N %
    hvtn_N_R2_matrix.tsv
Works best with FastQC --nogroup; grouped positions (e.g. "10-14") are expanded.
"""

import argparse
import re
import sys
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def read_n_content(zpath):
    with zipfile.ZipFile(zpath) as z:
        name = next(n for n in z.namelist() if n.endswith("fastqc_data.txt"))
        lines = z.read(name).decode().splitlines()
    vals, inside = {}, False
    for ln in lines:
        if ln.startswith(">>Per base N content"):
            inside = True
            continue
        if inside:
            if ln.startswith(">>END_MODULE"):
                break
            if ln.startswith("#"):
                continue
            pos, pct = ln.split("\t")[:2]
            a, _, b = pos.partition("-")
            for p in range(int(a), int(b or a) + 1):
                vals[p] = float(pct)
    return vals


def parse_range(s):
    if not s:
        return None
    a, b = s.split("-")
    return int(a), int(b)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fastqc_dir", type=Path)
    ap.add_argument("-o", "--prefix", default="N_content", help="Output prefix")
    ap.add_argument("--keep-r1", help="Raw R1 positions DADA2 keeps, e.g. 1-309")
    ap.add_argument("--keep-r2", help="Raw R2 positions DADA2 keeps, e.g. 1-252")
    ap.add_argument("--vmax", type=float, default=50,
                    help="Colour scale maximum in %% (default 50; higher values are saturated)")
    ap.add_argument("--top", type=int, default=0,
                    help="Only plot the N worst samples (0 = all)")
    a = ap.parse_args()

    zips = sorted(a.fastqc_dir.rglob("*_fastqc.zip"))
    if not zips:
        sys.exit(f"No *_fastqc.zip found under {a.fastqc_dir}")

    data = {"R1": {}, "R2": {}}
    for z in zips:
        base = z.name[: -len("_fastqc.zip")]
        m = re.search(r"_(R[12])(?:_\d{3})?$", base)
        if not m:
            print(f"skip (no R1/R2 in name): {z.name}", file=sys.stderr)
            continue
        try:
            data[m.group(1)][base[: m.start()]] = read_n_content(z)
        except Exception as e:
            print(f"skip (unreadable): {z.name}: {e}", file=sys.stderr)

    reads = [r for r in ("R1", "R2") if data[r]]
    keep = {"R1": parse_range(a.keep_r1), "R2": parse_range(a.keep_r2)}

    fig, axes = plt.subplots(2, len(reads), squeeze=False,
                             figsize=(9 * len(reads), 11),
                             gridspec_kw={"height_ratios": [4, 1]})
    for j, r in enumerate(reads):
        df = pd.DataFrame(data[r]).T.sort_index(axis=1).fillna(0)
        rng = keep[r]
        cols = df.columns[(df.columns >= rng[0]) & (df.columns <= rng[1])] if rng else df.columns
        score = df[cols].mean(axis=1)
        df = df.loc[score.sort_values(ascending=False).index]
        df.to_csv(f"{a.prefix}_{r}_matrix.tsv", sep="\t", float_format="%.2f")
        plot = df.head(a.top) if a.top else df

        ax = axes[0, j]
        x0, x1 = df.columns.min(), df.columns.max()
        im = ax.imshow(plot.values, aspect="auto", cmap="magma_r", vmin=0, vmax=a.vmax,
                       interpolation="nearest", extent=[x0 - 0.5, x1 + 0.5, len(plot), 0])
        ax.set_title(f"{r}: N content, {len(df)} samples "
                     f"(sorted by mean N % {'in kept region' if rng else 'over read'})")
        ax.set_ylabel("samples (worst at top)")
        if len(plot) <= 60:
            ax.set_yticks(np.arange(len(plot)) + 0.5)
            ax.set_yticklabels(plot.index, fontsize=6)
        else:
            ax.set_yticks([])
        if rng:
            for p in rng:
                ax.axvline(p, color="dodgerblue", lw=1, ls="--")
        fig.colorbar(im, ax=ax, label="% N (capped at vmax)", fraction=0.03)

        ax2 = axes[1, j]
        ax2.plot(df.columns, df.mean(), label="mean over samples", color="black")
        ax2.plot(df.columns, df.quantile(0.9), label="90th percentile", color="tab:orange")
        ax2.plot(df.columns, df.max(), label="max", color="tab:red", alpha=0.5)
        if rng:
            ax2.axvspan(rng[0], rng[1], color="dodgerblue", alpha=0.08, label="kept region")
        ax2.set_xlim(x0 - 0.5, x1 + 0.5)
        ax2.set_xlabel("position in raw read (cycle)")
        ax2.set_ylabel("% N")
        ax2.legend(fontsize=7, loc="upper left")

    fig.tight_layout()
    out = f"{a.prefix}_heatmap.png"
    fig.savefig(out, dpi=150)
    print(f"Wrote {out} and {', '.join(f'{a.prefix}_{r}_matrix.tsv' for r in reads)}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
