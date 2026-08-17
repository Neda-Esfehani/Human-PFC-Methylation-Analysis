#!/usr/bin/env python3
"""
Add receptor peak support to hormone-DMR overlap records.

Peak files are BED/TSV files named <RECEPTOR>.bed or <RECEPTOR>.tsv with
chrom/start/end in the first three columns. The output flags each overlap record
that intersects any receptor peak.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def read_bed(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=None, comment="#")
    if df.shape[1] < 3:
        raise ValueError(f"{path} needs at least three BED columns")
    return pd.DataFrame({
        "chrom": df.iloc[:, 0].astype(str),
        "start": df.iloc[:, 1].astype(int),
        "end": df.iloc[:, 2].astype(int),
        "receptor": path.stem,
    })


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--overlaps", required=True, type=Path)
    ap.add_argument("--peak-dir", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    overlaps = pd.read_csv(args.overlaps, sep="\t")
    peaks = pd.concat(
        [read_bed(p) for p in sorted(args.peak_dir.glob("*.bed"))],
        ignore_index=True,
    )

    supported = []
    for _, row in overlaps.iterrows():
        candidates = peaks[
            (peaks["chrom"] == str(row["chrom"]))
            & (peaks["start"] < int(row["end"]))
            & (peaks["end"] > int(row["start"]))
        ]
        out = row.to_dict()
        out["receptor_peak_supported"] = not candidates.empty
        out["supporting_receptors"] = ",".join(sorted(candidates["receptor"].unique()))
        supported.append(out)

    out_df = pd.DataFrame(supported)
    out_df.to_csv(args.out_dir / "hormone_overlap_with_receptor_peak_support.tsv", sep="\t", index=False)
    summary = (
        out_df.groupby(["feature_cell_type", "hormone"], dropna=False)
        .agg(
            n_records=("hormone", "size"),
            n_peak_supported=("receptor_peak_supported", "sum"),
            receptors=("supporting_receptors", lambda x: ",".join(sorted({r for v in x for r in str(v).split(',') if r}))),
        )
        .reset_index()
        .rename(columns={"feature_cell_type": "cell_type"})
    )
    summary.to_csv(args.out_dir / "receptor_peak_support_summary.tsv", sep="\t", index=False)
    print(f"Wrote receptor support tables to {args.out_dir}")


if __name__ == "__main__":
    main()
