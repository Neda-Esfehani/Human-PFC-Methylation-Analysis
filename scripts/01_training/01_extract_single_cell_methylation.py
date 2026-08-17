#!/usr/bin/env python3
"""
extract_features_mcds.py
========================
Stage 1 of the GTM-decon-for-methylation pipeline.

Reads an MCDS (xarray-on-netCDF4 / h5netcdf) file, applies QC, and writes a
sparse integer count matrix (features × cells) plus aligned cell and feature
metadata to disk.

Outputs (under output_dir/<run_tag>/):
    counts.npz              # scipy CSC sparse, features × cells
    cells.tsv               # cell_id, cell_type, total_mc, total_cov, n_features
    features.tsv            # feature_id, chrom, start, end, n_cells_observed
                            # (for bidirectional: also `channel` column;
                            #  feature_ids end in __hypo or __meth)
    extraction_summary.json # run config + dataset shape + retention stats

Run:
    python extract_features_mcds.py --config config.yaml [--run-tag mytag]
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from datetime import datetime
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import scipy.sparse as sp
import xarray as xr
import yaml

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S", stream=sys.stdout)
log = logging.getLogger("extract_features")


def load_config(path: Path) -> dict:
    with path.open() as fh:
        cfg = yaml.safe_load(fh)
    required = [("paths", "mcds_file"), ("paths", "cell_labels_csv"),
                ("paths", "output_dir"), ("features", "feature_set"),
                ("modality", "mc_type"), ("modality", "count_mode")]
    for sect, key in required:
        if sect not in cfg or key not in cfg[sect]:
            raise KeyError(f"config: missing required key {sect}.{key}")
    return cfg


def open_mcds(path: Path) -> xr.Dataset:
    """Open an MCDS file. Handles two flavors:
       1. snmC2T-seq style: real netCDF4 dimensions, mc_type/count_type as coords.
       2. GSE130711 style: h5netcdf phony_dims, axis variables stored as data_vars.
    """
    log.info("Opening MCDS: %s", path)
    try:
        ds = xr.open_dataset(path, engine="h5netcdf", phony_dims="sort")
    except (ValueError, TypeError):
        ds = xr.open_dataset(path)
    log.info("Available data vars: %s", list(ds.data_vars))
    log.info("Available coords:    %s", list(ds.coords))
    log.info("Available dims:      %s", dict(ds.sizes))

    # Promote axis data_vars to coords, swap dims where needed.
    for axis in ("cell", "mc_type", "count_type", "chrom100k", "gene"):
        if axis in ds.data_vars and axis not in ds.coords:
            log.info("Promoting %s from data_var to coord", axis)
            ds = ds.set_coords(axis)
        if axis in ds.coords and axis not in ds.dims:
            axis_da = ds[axis]
            if axis_da.ndim == 1 and axis_da.dims[0] != axis and axis not in ds.dims:
                old_dim = axis_da.dims[0]
                log.info("Swapping dim %s → %s so .sel(%s=...) works",
                         old_dim, axis, axis)
                ds = ds.swap_dims({old_dim: axis})

    if "mc_type" in ds.coords:
        log.info("mc_types in file:    %s", ds["mc_type"].values.tolist())
    if "count_type" in ds.coords:
        log.info("count_types:         %s", ds["count_type"].values.tolist())
    return ds


def get_count_arrays(ds: xr.Dataset, feature_set: str, mc_type: str):
    """Return mc, cov, cell_ids, feat_df. Uses POSITIONAL np.take for the
    mc_type / count_type axes (not .sel()) because some MCDS files have
    coord-without-index issues that break label-based slicing.
    """
    da_name = {"chrom100k": "chrom100k_da", "gene": "gene_da"}[feature_set]
    if da_name not in ds:
        raise KeyError(f"feature_set '{feature_set}' requested but '{da_name}' not in MCDS")
    da = ds[da_name]

    mc_type_vals = np.asarray(ds["mc_type"].values).astype(str)
    count_type_vals = np.asarray(ds["count_type"].values).astype(str)
    if mc_type not in mc_type_vals:
        raise ValueError(f"mc_type '{mc_type}' not in MCDS. Available: {mc_type_vals.tolist()}")

    da_arr = da.values
    da_dims = da.dims
    log.info("da shape=%s dims=%s", da_arr.shape, da_dims)

    # Find mc_type / count_type axes by dim name first, then by length+position
    mc_axis = ct_axis = None
    for i, d in enumerate(da_dims):
        if d == "mc_type":
            mc_axis = i
        elif d == "count_type":
            ct_axis = i
    if mc_axis is None or ct_axis is None:
        n_mc = len(mc_type_vals)
        length_match = [i for i, s in enumerate(da_arr.shape) if s == n_mc]
        if len(length_match) == 2:
            # Convention: mc_type before count_type in MCDS files
            mc_axis = length_match[0]
            ct_axis = length_match[1]
        else:
            raise RuntimeError(
                f"Cannot identify mc_type/count_type axes from shape={da_arr.shape}")
    log.info("Resolved mc_axis=%d (length %d), ct_axis=%d (length %d)",
             mc_axis, da_arr.shape[mc_axis], ct_axis, da_arr.shape[ct_axis])

    mc_idx = int(np.where(mc_type_vals == mc_type)[0][0])
    mc_pos = int(np.where(count_type_vals == "mc")[0][0])
    cov_pos = int(np.where(count_type_vals == "cov")[0][0])

    sliced = np.take(da_arr, mc_idx, axis=mc_axis)
    new_ct_axis = ct_axis - 1 if ct_axis > mc_axis else ct_axis
    mc = np.take(sliced, mc_pos, axis=new_ct_axis)
    cov = np.take(sliced, cov_pos, axis=new_ct_axis)

    # Sanity: mc must always be ≤ cov. If not, the axis assignment is wrong.
    if (mc > cov).any():
        raise RuntimeError(
            "Sanity check failed: mc > cov somewhere. Axis assignment is wrong.")

    if mc.dtype.kind != "u":
        mc = mc.astype(np.int32, copy=False)
        cov = cov.astype(np.int32, copy=False)

    cell_ids = ds["cell"].values.astype(str)

    if feature_set == "chrom100k":
        if "chrom100k_chrom" in ds:
            feat_df = pd.DataFrame({
                "feature_id": [f"{c}:{s}-{e}" for c, s, e in zip(
                    ds["chrom100k_chrom"].values,
                    ds["chrom100k_bin_start"].values,
                    ds["chrom100k_bin_end"].values)],
                "chrom": ds["chrom100k_chrom"].values.astype(str),
                "start": ds["chrom100k_bin_start"].values.astype(np.int64),
                "end":   ds["chrom100k_bin_end"].values.astype(np.int64),
            })
        else:
            feat_df = pd.DataFrame({
                "feature_id": ds["chrom100k"].values.astype(str),
                "chrom": pd.NA, "start": pd.NA, "end": pd.NA,
            })
    else:
        if "gene_chrom" in ds:
            feat_df = pd.DataFrame({
                "feature_id": ds["gene"].values.astype(str),
                "chrom": ds["gene_chrom"].values.astype(str),
                "start": ds["gene_start"].values.astype(np.int64),
                "end":   ds["gene_end"].values.astype(np.int64),
            })
        else:
            feat_df = pd.DataFrame({
                "feature_id": ds["gene"].values.astype(str),
                "chrom": pd.NA, "start": pd.NA, "end": pd.NA,
            })

    log.info("Loaded mc/cov for mc_type=%s feature_set=%s: shape=%s",
             mc_type, feature_set, mc.shape)
    return mc, cov, cell_ids, feat_df


def build_counts(mc, cov, count_mode, scale_factor=100, binary_threshold=0.5,
                 min_coverage=3, chunk_size=500) -> sp.csr_matrix:
    """Build (cells × features) count matrix. Memory-friendly: float32 chunks."""
    n_cells, n_features = mc.shape
    log.info("Building counts: mode=%s scale=%d threshold=%.2f min_cov=%d "
             "chunk_size=%d (n_cells=%d, n_features=%d)",
             count_mode, scale_factor, binary_threshold, min_coverage,
             chunk_size, n_cells, n_features)

    blocks = []
    for start in range(0, n_cells, chunk_size):
        end = min(start + chunk_size, n_cells)
        mc_c = mc[start:end].astype(np.float32, copy=False)
        cov_c = cov[start:end].astype(np.float32, copy=False)
        cov_ok = cov_c >= min_coverage

        if count_mode == "mc_raw":
            counts_c = np.where(cov_ok, mc_c, 0.0)
        elif count_mode == "mc_frac_int":
            with np.errstate(divide="ignore", invalid="ignore"):
                frac = np.where(cov_ok, mc_c / np.maximum(cov_c, 1.0), 0.0)
            counts_c = np.rint(frac * scale_factor)
        elif count_mode == "mc_hypo_int":
            with np.errstate(divide="ignore", invalid="ignore"):
                frac = np.where(cov_ok, mc_c / np.maximum(cov_c, 1.0), np.float32(np.nan))
            hypo = 1.0 - frac
            np.nan_to_num(hypo, copy=False, nan=0.0)
            np.clip(hypo, 0.0, 1.0, out=hypo)
            counts_c = np.rint(hypo * scale_factor)
        elif count_mode == "binarized":
            with np.errstate(divide="ignore", invalid="ignore"):
                frac = np.where(cov_ok, mc_c / np.maximum(cov_c, 1.0), 0.0)
            counts_c = (frac >= binary_threshold).astype(np.float32)
        elif count_mode == "binarized_hypo":
            with np.errstate(divide="ignore", invalid="ignore"):
                frac = np.where(cov_ok, mc_c / np.maximum(cov_c, 1.0), 1.0)
            counts_c = (frac < binary_threshold).astype(np.float32)
        elif count_mode == "bidirectional":
            # Two channels per bin: hypo (mc/cov < threshold), meth (mc/cov > 1-threshold).
            # Output columns interleaved: 2k = bin_k hypo, 2k+1 = bin_k meth.
            # Bins with insufficient coverage contribute 0 to BOTH channels.
            with np.errstate(divide="ignore", invalid="ignore"):
                frac = np.where(cov_ok, mc_c / np.maximum(cov_c, 1.0), np.float32(np.nan))
            thr_low = binary_threshold
            thr_high = 1.0 - binary_threshold
            hypo = np.where(np.isfinite(frac) & (frac < thr_low), 1.0, 0.0)
            meth = np.where(np.isfinite(frac) & (frac > thr_high), 1.0, 0.0)
            n_chunk_cells = hypo.shape[0]
            counts_c = np.empty((n_chunk_cells, 2 * n_features), dtype=np.float32)
            counts_c[:, 0::2] = hypo
            counts_c[:, 1::2] = meth
        else:
            raise ValueError(f"unknown count_mode: {count_mode}")

        counts_c = counts_c.astype(np.int32, copy=False)
        blocks.append(sp.csr_matrix(counts_c))
        del mc_c, cov_c, cov_ok, counts_c
        if (start // chunk_size) % 5 == 0:
            log.info("  chunk %d / %d done (cells %d–%d)",
                     start // chunk_size + 1,
                     (n_cells + chunk_size - 1) // chunk_size, start, end)

    sparse = sp.vstack(blocks, format="csr")
    log.info("Counts built: shape=%s nnz=%d (%.2f%% density), median per cell=%.0f",
             sparse.shape, sparse.nnz,
             100 * sparse.nnz / (sparse.shape[0] * sparse.shape[1]),
             np.median(np.asarray(sparse.sum(axis=1)).ravel()))
    return sparse


def expand_feat_df_bidirectional(feat_df: pd.DataFrame) -> pd.DataFrame:
    """Expand single-bin feat_df to 2 rows per bin (interleaved hypo/meth)
    matching build_counts's bidirectional output column order."""
    rows = []
    for _, row in feat_df.iterrows():
        for ch in ("hypo", "meth"):
            new = row.to_dict()
            new["feature_id"] = f"{row['feature_id']}__{ch}"
            new["channel"] = ch
            rows.append(new)
    return pd.DataFrame(rows)


def apply_cell_qc(counts_cell_x_feat, cov, cell_ids, labels_csv, min_total_mc,
                  min_cells_per_type, cell_type_whitelist, label_col_arg,
                  cell_qc_downsample_to=None):
    labels = pd.read_csv(labels_csv)
    if "Cell ID" not in labels.columns:
        raise ValueError("cell_labels_csv must have a 'Cell ID' column")
    if label_col_arg not in labels.columns:
        raise ValueError(f"cell_labels_csv must have label column '{label_col_arg}'. "
                         f"Available: {list(labels.columns)}")
    labels = labels.drop_duplicates(subset="Cell ID")

    cells_df = pd.DataFrame({"Cell ID": cell_ids})
    cells_df = cells_df.merge(labels[["Cell ID", label_col_arg]], on="Cell ID", how="left")
    has_label = cells_df[label_col_arg].notna().to_numpy()
    log.info("Cells with a label: %d / %d", has_label.sum(), len(cells_df))

    cells_df["total_mc"]  = np.asarray(counts_cell_x_feat.sum(axis=1)).ravel()
    cells_df["total_cov"] = cov.sum(axis=1, dtype=np.int64)
    cells_df["n_features"] = (counts_cell_x_feat > 0).sum(axis=1)

    keep = has_label & (cells_df["total_mc"].values >= min_total_mc)
    if cell_type_whitelist:
        keep &= cells_df[label_col_arg].isin(cell_type_whitelist).to_numpy()
    type_counts = cells_df.loc[keep, label_col_arg].value_counts()
    rare = type_counts[type_counts < min_cells_per_type].index.tolist()
    if rare:
        log.info("Dropping rare types (<%d cells): %s", min_cells_per_type, rare)
        keep &= ~cells_df[label_col_arg].isin(rare).to_numpy()

    cells_df = cells_df.loc[keep].reset_index(drop=True)
    counts_cell_x_feat = counts_cell_x_feat[np.where(keep)[0], :]
    cells_df = cells_df.rename(columns={"Cell ID": "cell_id",
                                         label_col_arg: "cell_type"})

    # Optional: balance classes via downsampling
    if cell_qc_downsample_to is not None and cell_qc_downsample_to > 0:
        log.info("Downsampling each class to max %d cells (for balance)",
                 cell_qc_downsample_to)
        rng = np.random.default_rng(seed=42)
        sub_idx = []
        for ct in sorted(cells_df["cell_type"].unique()):
            ct_pos = np.where(cells_df["cell_type"].to_numpy() == ct)[0]
            if len(ct_pos) > cell_qc_downsample_to:
                chosen = rng.choice(ct_pos, size=cell_qc_downsample_to, replace=False)
            else:
                chosen = ct_pos
            sub_idx.extend(chosen.tolist())
        sub_idx = np.sort(np.array(sub_idx, dtype=np.int64))
        cells_df = cells_df.iloc[sub_idx].reset_index(drop=True)
        counts_cell_x_feat = counts_cell_x_feat[sub_idx, :]
        log.info("After downsampling: %d cells across %d types — %s",
                 len(cells_df), cells_df["cell_type"].nunique(),
                 cells_df["cell_type"].value_counts().to_dict())

    log.info("After QC: %d cells across %d types — %s",
             len(cells_df), cells_df["cell_type"].nunique(),
             cells_df["cell_type"].value_counts().to_dict())
    return counts_cell_x_feat, cells_df


def filter_features(counts_cell_x_feat, feat_df, min_cells_per_feature, top_n_variable):
    n_cells_per_feat = np.asarray((counts_cell_x_feat > 0).sum(axis=0)).ravel()
    feat_df = feat_df.copy()
    feat_df["n_cells_observed"] = n_cells_per_feat

    keep = n_cells_per_feat >= min_cells_per_feature
    log.info("Features with ≥%d cells observed: %d / %d",
             min_cells_per_feature, keep.sum(), len(feat_df))

    if top_n_variable and keep.sum() > top_n_variable:
        sub = counts_cell_x_feat[:, keep]
        log_sub = sub.copy()
        log_sub.data = np.log1p(log_sub.data)
        n = sub.shape[0]
        mean = np.asarray(log_sub.sum(axis=0)).ravel() / n
        sq = log_sub.copy(); sq.data = sq.data ** 2
        var = np.asarray(sq.sum(axis=0)).ravel() / n - mean ** 2
        order = np.argsort(-var)[:top_n_variable]
        idx_subspace = np.where(keep)[0][np.sort(order)]
        keep = np.zeros_like(keep)
        keep[idx_subspace] = True
        log.info("Restricted to top-%d most variable features", top_n_variable)

    counts_cell_x_feat = counts_cell_x_feat[:, keep]
    feat_df = feat_df.loc[keep].reset_index(drop=True)
    log.info("Final feature count: %d", counts_cell_x_feat.shape[1])
    return counts_cell_x_feat, feat_df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True, type=Path)
    ap.add_argument("--run-tag", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    if args.run_tag is None:
        ts = datetime.now().strftime("%Y%m%d_%H%M%S")
        args.run_tag = f"{ts}_{cfg['features']['feature_set']}_{cfg['modality']['mc_type']}_{cfg['modality']['count_mode']}"
    out_dir = Path(cfg["paths"]["output_dir"]) / args.run_tag
    out_dir.mkdir(parents=True, exist_ok=True)
    log.info("Run output: %s", out_dir)

    ds = open_mcds(Path(cfg["paths"]["mcds_file"]))
    mc, cov, cell_ids, feat_df = get_count_arrays(
        ds, feature_set=cfg["features"]["feature_set"],
        mc_type=cfg["modality"]["mc_type"])

    counts_cell_x_feat = build_counts(
        mc=mc, cov=cov, count_mode=cfg["modality"]["count_mode"],
        scale_factor=int(cfg["modality"].get("scale_factor", 100)),
        binary_threshold=float(cfg["modality"].get("binary_threshold", 0.5)),
        min_coverage=int(cfg["modality"].get("min_coverage", 3)))

    # Bidirectional emits 2 columns per bin — expand feat_df to match
    if cfg["modality"]["count_mode"] == "bidirectional":
        log.info("Expanding feat_df for bidirectional encoding (2x rows)")
        feat_df_orig = feat_df.copy()
        feat_df = expand_feat_df_bidirectional(feat_df)
        log.info("  %d bins → %d feature rows", len(feat_df_orig), len(feat_df))

    counts_cell_x_feat, cells_df = apply_cell_qc(
        counts_cell_x_feat=counts_cell_x_feat, cov=cov, cell_ids=cell_ids,
        labels_csv=Path(cfg["paths"]["cell_labels_csv"]),
        min_total_mc=int(cfg["cell_qc"]["min_total_mc"]),
        min_cells_per_type=int(cfg["cell_qc"]["min_cells_per_type"]),
        cell_type_whitelist=cfg["cell_qc"].get("cell_type_whitelist"),
        label_col_arg=cfg["cell_qc"].get("label_column", "MajorClass"),
        cell_qc_downsample_to=cfg["cell_qc"].get("downsample_to_per_class"))

    counts_cell_x_feat, feat_df = filter_features(
        counts_cell_x_feat=counts_cell_x_feat, feat_df=feat_df,
        min_cells_per_feature=int(cfg["features"]["min_cells_per_feature"]),
        top_n_variable=cfg["features"].get("top_n_variable"))

    counts_feat_x_cell = counts_cell_x_feat.T.tocsc()

    npz_path = out_dir / "counts.npz"
    sp.save_npz(str(npz_path), counts_feat_x_cell)
    log.info("Wrote %s", npz_path)

    cells_df.to_csv(out_dir / "cells.tsv", sep="\t", index=False)
    log.info("Wrote cells.tsv (%d cells)", len(cells_df))
    feat_df.to_csv(out_dir / "features.tsv", sep="\t", index=False)
    log.info("Wrote features.tsv (%d features)", len(feat_df))

    summary = {
        "config_file": str(args.config),
        "run_tag": args.run_tag,
        "n_cells": int(counts_feat_x_cell.shape[1]),
        "n_features": int(counts_feat_x_cell.shape[0]),
        "nnz": int(counts_feat_x_cell.nnz),
        "cells_per_type": cells_df["cell_type"].value_counts().to_dict(),
        "median_total_count_per_cell": float(
            np.median(np.asarray(counts_cell_x_feat.sum(axis=1)).ravel())),
        "config_resolved": cfg,
    }
    (out_dir / "extraction_summary.json").write_text(json.dumps(summary, indent=2))
    log.info("Done.")


if __name__ == "__main__":
    main()
