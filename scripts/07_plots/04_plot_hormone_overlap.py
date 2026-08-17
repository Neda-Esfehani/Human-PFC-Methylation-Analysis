#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.summary, sep="\t")
    if df.empty:
        print("Summary table is empty; no plot written")
        return
    pivot = df.pivot_table(
        index="cell_type",
        columns="hormone",
        values="n_unique_dmrs",
        aggfunc="sum",
        fill_value=0,
    )

    fig, ax = plt.subplots(figsize=(max(6, 0.7 * len(pivot.columns)), 4))
    im = ax.imshow(pivot.values, aspect="auto", cmap="viridis")
    ax.set_xticks(range(len(pivot.columns)), pivot.columns, rotation=45, ha="right")
    ax.set_yticks(range(len(pivot.index)), pivot.index)
    ax.set_title("Hormone DMR overlaps with top reconstructed developmental features")
    ax.set_xlabel("Hormone")
    ax.set_ylabel("Cell type")
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            ax.text(j, i, int(pivot.iat[i, j]), ha="center", va="center", color="white", fontsize=8)
    fig.colorbar(im, ax=ax, label="Unique overlapping DMRs")
    fig.tight_layout()
    fig.savefig(args.out_dir / "hormone_overlap_heatmap.png", dpi=300)
    fig.savefig(args.out_dir / "hormone_overlap_heatmap.pdf")
    print(f"Wrote hormone overlap plots to {args.out_dir}")


if __name__ == "__main__":
    main()
