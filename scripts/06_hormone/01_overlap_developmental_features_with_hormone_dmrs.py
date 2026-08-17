#!/usr/bin/env python3
"""
Intersect top reconstructed developmental features with hormone-associated DMRs.

Inputs:
  --top-features: TSV from 04_reconstruction/02_test_developmental_reconstructed_features.R
  --hormone-dmrs: BED/TSV with at least chrom,start,end and optionally hormone, sex, dmr_id

Outputs:
  all_feature_hormone_dmr_overlaps.tsv
  hormone_overlap_summary.tsv
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def read_table(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in {".tsv", ".bed"} else ","
    df = pd.read_csv(path, sep=sep)
    if len(df.columns) >= 3 and not {"chrom", "start", "end"}.issubset(df.columns):
        cols = list(df.columns)
        rename = {cols[0]: "chrom", cols[1]: "start", cols[2]: "end"}
        df = df.rename(columns=rename)
    return df


def parse_feature_coordinates(features: pd.DataFrame) -> pd.DataFrame:
    if {"chrom", "start", "end"}.issubset(features.columns):
        out = features.copy()
    else:
        if "feature_id" not in features.columns:
            raise ValueError("top-features must contain feature_id or chrom/start/end")
        bare = features["feature_id"].str.replace(r"__(hypo|meth)$", "", regex=True)
        parsed = bare.str.extract(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)$")
        out = pd.concat([features.copy(), parsed], axis=1)
    out["chrom"] = out["chrom"].astype(str)
    out["start"] = out["start"].astype(int)
    out["end"] = out["end"].astype(int)
    return out


def interval_overlaps(features: pd.DataFrame, dmrs: pd.DataFrame) -> pd.DataFrame:
    hits = []
    for chrom, f_chr in features.groupby("chrom", sort=False):
        d_chr = dmrs[dmrs["chrom"].astype(str) == str(chrom)]
        if d_chr.empty:
            continue
        d_chr = d_chr.sort_values("start")
        for _, f in f_chr.iterrows():
            ov = d_chr[(d_chr["start"] < f["end"]) & (d_chr["end"] > f["start"])].copy()
            if ov.empty:
                continue
            for col in features.columns:
                ov[f"feature_{col}"] = f[col]
            ov["overlap_bp"] = (
                ov["end"].clip(upper=int(f["end"]))
                - ov["start"].clip(lower=int(f["start"]))
            )
            hits.append(ov)
    if not hits:
        return pd.DataFrame()
    return pd.concat(hits, ignore_index=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top-features", required=True, type=Path)
    ap.add_argument("--hormone-dmrs", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    features = parse_feature_coordinates(read_table(args.top_features))
    dmrs = read_table(args.hormone_dmrs)
    dmrs["chrom"] = dmrs["chrom"].astype(str)
    dmrs["start"] = dmrs["start"].astype(int)
    dmrs["end"] = dmrs["end"].astype(int)
    if "dmr_id" not in dmrs.columns:
        dmrs["dmr_id"] = dmrs["chrom"] + ":" + dmrs["start"].astype(str) + "-" + dmrs["end"].astype(str)
    if "hormone" not in dmrs.columns:
        dmrs["hormone"] = "unspecified"
    if "sex" not in dmrs.columns:
        dmrs["sex"] = "unspecified"

    overlaps = interval_overlaps(features, dmrs)
    overlaps.to_csv(args.out_dir / "all_feature_hormone_dmr_overlaps.tsv", sep="\t", index=False)

    if overlaps.empty:
        summary = pd.DataFrame(columns=["cell_type", "hormone", "sex", "n_overlap_records", "n_unique_dmrs", "n_unique_features"])
    else:
        summary = (
            overlaps.groupby(["feature_cell_type", "hormone", "sex"], dropna=False)
            .agg(
                n_overlap_records=("dmr_id", "size"),
                n_unique_dmrs=("dmr_id", "nunique"),
                n_unique_features=("feature_feature_id", "nunique"),
            )
            .reset_index()
            .rename(columns={"feature_cell_type": "cell_type"})
            .sort_values(["cell_type", "hormone", "sex"])
        )
    summary.to_csv(args.out_dir / "hormone_overlap_summary.tsv", sep="\t", index=False)
    print(f"Wrote {len(overlaps)} overlap records to {args.out_dir}")


if __name__ == "__main__":
    main()
