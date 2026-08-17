#!/usr/bin/env python3
"""
extract_features_bulk.py
========================
Stage 4 of the GTM-decon-for-methylation pipeline (after single-cell extraction
and CV training).

Builds a (features × samples) bulk count matrix that is bit-for-bit aligned to
the single-cell features.tsv produced by extract_features_mcds.py — same bin
order, same coordinates — so the trained phi can be applied without any
remapping.

Inputs
------
  cfg.bulk.cytosines_dir/cytosines-chr<X>.txt.orig
      Whitespace-delimited, 1 header line, 6 columns:
        chr  pos  end  strand  type  tri
      type ∈ {CpG, CHG, CHH}; tri is the trinucleotide (e.g. CGA, CAC).
  cfg.bulk.cmeth_dir/counts-meth-chr<X>.txt.orig
      Whitespace-delimited, 1 header line of N sample IDs, then N integer
      columns of methylated counts at each site.
  cfg.bulk.ctotal_dir/counts-total-chr<X>.txt.orig
      Same shape as c-meth — total coverage at each site.
  cfg.bulk.feature_alignment_tsv
      Path to features.tsv from the single-cell run we are deconvolving with.

Outputs (under cfg.bulk.output_dir/<run_tag>/)
----------------------------------------------
  per_chromosome/chr<X>.npz       intermediate (bins × samples) sparse matrix
                                  per chromosome — script is resumable: skips
                                  any chromosome whose .npz already exists
  bulk_counts.npz                 final (features × samples) sparse matrix,
                                  rows aligned to feature_alignment_tsv
  bulk_samples.tsv                sample_id, total_mc, total_cov, n_bins_observed
  bulk_extraction_summary.json    config + retention stats

Run:
  python extract_features_bulk.py --config config.yaml [--run-tag mytag]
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
import yaml


# -----------------------------------------------------------------------------
# Logging
# -----------------------------------------------------------------------------
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S",
    stream=sys.stdout,
)
log = logging.getLogger("extract_bulk")


# -----------------------------------------------------------------------------
# Config
# -----------------------------------------------------------------------------
def load_config(path: Path) -> dict:
    with path.open() as fh:
        cfg = yaml.safe_load(fh)
    required = [
        ("bulk", "cytosines_dir"),
        ("bulk", "cmeth_dir"),
        ("bulk", "ctotal_dir"),
        ("bulk", "feature_alignment_tsv"),
        ("bulk", "output_dir"),
        ("bulk", "sample_metadata_csv"),
        ("modality", "mc_type"),
        ("modality", "binary_threshold"),
    ]
    for sect, key in required:
        if sect not in cfg or key not in cfg[sect]:
            raise KeyError(f"config: missing required key {sect}.{key}")
    return cfg


# -----------------------------------------------------------------------------
# Build the bin lookup from the training features.tsv
# -----------------------------------------------------------------------------
def load_bin_index(feature_tsv: Path) -> dict[str, dict[int, int]]:
    """
    Returns
    -------
    bin_lookup : {chrom: {bin_start: bin_row_index}}
        bin_row_index points into the SAME row order as feature_tsv, so the
        final matrix is row-aligned to the training feature matrix without any
        reindexing.

    Notes
    -----
    Only bins present in the training features survive feature filtering
    (min_cells_per_feature, top_n_variable). Sites in chromosomes/bins outside
    this index are silently dropped — they do not contribute to any pseudobulk
    row, which is exactly what we want.
    """
    feats = pd.read_csv(feature_tsv, sep="\t")
    if not {"feature_id", "chrom", "start", "end"}.issubset(feats.columns):
        raise ValueError(
            f"feature_alignment_tsv missing required columns. Found: {list(feats.columns)}"
        )
    log.info("Aligning to %d training features from %s", len(feats), feature_tsv)

    bin_size = int(feats["end"].iloc[0] - feats["start"].iloc[0])
    log.info("Inferred bin size: %d bp", bin_size)

    bin_lookup: dict[str, dict[int, int]] = {}
    for row_idx, (chrom, start) in enumerate(zip(feats["chrom"], feats["start"])):
        bin_lookup.setdefault(str(chrom), {})[int(start)] = row_idx
    return bin_lookup, len(feats), bin_size, feats


# -----------------------------------------------------------------------------
# Per-chromosome streaming
# -----------------------------------------------------------------------------
def process_chromosome(
    chrom: str,
    cyt_path: Path,
    cmeth_path: Path,
    ctotal_path: Path,
    bin_lookup: dict[str, dict[int, int]],
    n_features: int,
    bin_size: int,
    n_samples: int,
    sample_keep_idx: np.ndarray,        # which columns of the c-meth/c-total file to keep
    cpg_filter: bool,
    chunk_size: int = 1_000_000,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Streams the three aligned files for one chromosome and accumulates per-bin
    sums of mc and cov, restricted to the kept samples.

    Returns
    -------
    sum_mc, sum_cov : (n_features, n_samples_kept) float64 arrays
    """
    sum_mc = np.zeros((n_features, sample_keep_idx.size), dtype=np.float64)
    sum_cov = np.zeros((n_features, sample_keep_idx.size), dtype=np.float64)

    if chrom not in bin_lookup:
        log.warning("chrom %s has no aligned training bins — skipping", chrom)
        return sum_mc, sum_cov

    chrom_bins = bin_lookup[chrom]   # {bin_start: row_idx}

    cyt_iter = pd.read_csv(
        cyt_path, sep=r"\s+", header=0,
        names=["chr", "pos", "end", "strand", "type", "tri"],
        usecols=["pos", "type", "tri"],
        dtype={"pos": np.int64, "type": "category", "tri": "category"},
        chunksize=chunk_size,
        engine="c",
    )
    cmeth_iter = pd.read_csv(
        cmeth_path, sep=r"\s+", header=0, chunksize=chunk_size,
        engine="c", dtype=np.int32,
    )
    ctotal_iter = pd.read_csv(
        ctotal_path, sep=r"\s+", header=0, chunksize=chunk_size,
        engine="c", dtype=np.int32,
    )

    rows_seen = 0
    rows_kept = 0
    for cyt_chunk, mc_chunk, cov_chunk in zip(cyt_iter, cmeth_iter, ctotal_iter):
        if not (len(cyt_chunk) == len(mc_chunk) == len(cov_chunk)):
            raise RuntimeError(
                f"Row count mismatch on {chrom}: "
                f"cyt={len(cyt_chunk)} cmeth={len(mc_chunk)} ctotal={len(cov_chunk)}"
            )
        rows_seen += len(cyt_chunk)

        if cpg_filter:
            # CpG site = trinucleotide CONTAINS "CG" (matches user spec).
            # Use pandas str ops to avoid numpy 2.x dtype strictness.
            keep_mask = cyt_chunk["tri"].astype(str).str.contains("CG", na=False)
            keep = keep_mask.to_numpy()
            if not keep.any():
                continue
            cyt_chunk = cyt_chunk.loc[keep_mask]
            mc_chunk = mc_chunk.loc[keep_mask.values]
            cov_chunk = cov_chunk.loc[keep_mask.values]

        # Restrict to the kept sample columns
        mc_arr = mc_chunk.to_numpy()[:, sample_keep_idx].astype(np.int64, copy=False)
        cov_arr = cov_chunk.to_numpy()[:, sample_keep_idx].astype(np.int64, copy=False)

        # Map each site's pos to its bin_start
        pos = cyt_chunk["pos"].to_numpy()
        bin_starts = (pos // bin_size) * bin_size

        # Resolve bin_start → training row index (vectorized via dict.get)
        # Sites whose bin isn't in the training feature set get -1 and are dropped.
        row_idx = np.fromiter(
            (chrom_bins.get(int(bs), -1) for bs in bin_starts),
            dtype=np.int64, count=len(bin_starts),
        )
        valid = row_idx >= 0
        if not valid.any():
            continue
        rows_kept += int(valid.sum())

        # Sum into per-bin accumulator. np.add.at is unbuffered (correct for
        # repeated indices, which is the whole point — many sites per bin).
        np.add.at(sum_mc,  row_idx[valid], mc_arr[valid])
        np.add.at(sum_cov, row_idx[valid], cov_arr[valid])

    log.info(
        "  %s: streamed %d rows (CpG retained: %d), bins touched: %d",
        chrom, rows_seen, rows_kept, int((sum_cov.sum(axis=1) > 0).sum()),
    )
    return sum_mc, sum_cov


# -----------------------------------------------------------------------------
# Apply binarized_hypo per (sample, bin)
# -----------------------------------------------------------------------------
def binarize_hypo(
    sum_mc: np.ndarray,
    sum_cov: np.ndarray,
    binary_threshold: float,
    min_bin_coverage: int,
) -> np.ndarray:
    """1 if (sum_mc / sum_cov) < threshold AND sum_cov >= min_bin_coverage."""
    cov_ok = sum_cov >= min_bin_coverage
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = np.where(cov_ok, sum_mc / np.maximum(sum_cov, 1), 1.0)
    counts = ((frac < binary_threshold) & cov_ok).astype(np.int32)
    return counts


# -----------------------------------------------------------------------------
# Driver
# -----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True, type=Path)
    ap.add_argument("--run-tag", default=None)
    ap.add_argument("--chromosomes", default=None,
                    help="Comma-separated list, e.g. 'chr22,chrX'. Default: all autosomes + X + Y")
    args = ap.parse_args()

    cfg = load_config(args.config)
    bcfg = cfg["bulk"]

    if args.run_tag is None:
        ts = datetime.now().strftime("%Y%m%d_%H%M%S")
        args.run_tag = f"{ts}_bulk_{cfg['modality']['mc_type']}"

    out_dir = Path(bcfg["output_dir"]) / args.run_tag
    per_chr_dir = out_dir / "per_chromosome"
    per_chr_dir.mkdir(parents=True, exist_ok=True)
    log.info("Run output: %s", out_dir)

    # 1. Bin index (defines feature alignment for the bulk matrix)
    bin_lookup, n_features, bin_size, feats = load_bin_index(
        Path(bcfg["feature_alignment_tsv"])
    )

    # 2. Sample metadata — figure out which columns to keep
    meta = pd.read_csv(bcfg["sample_metadata_csv"])
    sample_id_col = bcfg.get("sample_id_column", "sample_id_clean")
    if sample_id_col not in meta.columns:
        raise ValueError(
            f"sample_id_column '{sample_id_col}' not in metadata. "
            f"Available: {list(meta.columns)}"
        )

    # Optional sample-level filtering
    region_filter = bcfg.get("region_primary_filter")
    if region_filter:
        keep_rows = meta["region_primary"] == region_filter
        log.info("Restricting to region_primary == '%s' (%d / %d samples)",
                 region_filter, int(keep_rows.sum()), len(meta))
        meta = meta.loc[keep_rows].reset_index(drop=True)

    excluded = bcfg.get("exclude_sample_ids", []) or []
    if excluded:
        before = len(meta)
        meta = meta.loc[~meta[sample_id_col].isin(excluded)].reset_index(drop=True)
        log.info("Excluded %d samples (%s); now have %d",
                 before - len(meta), excluded, len(meta))

    wanted_ids = meta[sample_id_col].astype(str).tolist()

    # 3. Read header from a c-meth file to get column ordering
    cmeth_dir = Path(bcfg["cmeth_dir"])
    chrom_list = args.chromosomes.split(",") if args.chromosomes else (
        [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    )
    sample_header = pd.read_csv(
        cmeth_dir / f"counts-meth-{chrom_list[0]}.txt.orig",
        sep=r"\s+", header=None, nrows=1
    ).iloc[0].astype(str).tolist()
    log.info("c-meth header has %d sample columns", len(sample_header))

    # Map wanted_ids → column index in c-meth/c-total
    missing = [s for s in wanted_ids if s not in sample_header]
    if missing:
        raise ValueError(
            f"These sample IDs from metadata are NOT in the c-meth header: {missing}\n"
            f"c-meth header was: {sample_header}"
        )
    sample_keep_idx = np.array(
        [sample_header.index(s) for s in wanted_ids],
        dtype=np.int64,
    )
    n_samples = len(wanted_ids)
    log.info("Will deconvolve %d samples", n_samples)

    # 4. Per-chromosome streaming (resumable)
    cyt_dir   = Path(bcfg["cytosines_dir"])
    ctotal_dir = Path(bcfg["ctotal_dir"])
    cpg_filter = cfg["modality"]["mc_type"].startswith("HCG") or \
                 cfg["modality"]["mc_type"] == "CGN"
    log.info("CpG-only filter active: %s", cpg_filter)

    sum_mc_total = np.zeros((n_features, n_samples), dtype=np.float64)
    sum_cov_total = np.zeros((n_features, n_samples), dtype=np.float64)

    for chrom in chrom_list:
        chr_npz = per_chr_dir / f"{chrom}.npz"
        if chr_npz.exists():
            log.info("== %s already done — loading from cache", chrom)
            arr = np.load(chr_npz)
            sum_mc_total += arr["sum_mc"]
            sum_cov_total += arr["sum_cov"]
            continue

        cyt_path    = cyt_dir    / f"cytosines-{chrom}.txt.orig"
        cmeth_path  = cmeth_dir  / f"counts-meth-{chrom}.txt.orig"
        ctotal_path = ctotal_dir / f"counts-total-{chrom}.txt.orig"
        for p in (cyt_path, cmeth_path, ctotal_path):
            if not p.exists():
                log.warning("== %s: missing file %s, skipping", chrom, p)
                break
        else:
            log.info("== %s: streaming...", chrom)
            sum_mc, sum_cov = process_chromosome(
                chrom=chrom,
                cyt_path=cyt_path,
                cmeth_path=cmeth_path,
                ctotal_path=ctotal_path,
                bin_lookup=bin_lookup,
                n_features=n_features,
                bin_size=bin_size,
                n_samples=n_samples,
                sample_keep_idx=sample_keep_idx,
                cpg_filter=cpg_filter,
            )
            np.savez_compressed(chr_npz, sum_mc=sum_mc, sum_cov=sum_cov)
            sum_mc_total += sum_mc
            sum_cov_total += sum_cov

    # 5. Apply count construction per (bin, sample). Bulk supports its own
    # count_mode independent of training (bulk methylation is tighter, so
    # binarized_hypo at training threshold may give all zeros).
    bulk_count_mode = bcfg.get("count_mode", "mc_hypo_int")
    bulk_scale = int(bcfg.get("scale_factor", 100))
    min_bin_cov = int(bcfg.get("min_bin_coverage", 10))
    log.info("Bulk counts: mode=%s scale=%d min_bin_coverage=%d",
             bulk_count_mode, bulk_scale, min_bin_cov)

    cov_ok = sum_cov_total >= min_bin_cov
    if bulk_count_mode == "binarized_hypo":
        threshold = float(cfg["modality"]["binary_threshold"])
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = np.where(cov_ok, sum_mc_total / np.maximum(sum_cov_total, 1), 1.0)
        counts = ((frac < threshold) & cov_ok).astype(np.int32)
    elif bulk_count_mode == "mc_hypo_int":
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = np.where(cov_ok, sum_mc_total / np.maximum(sum_cov_total, 1), np.nan)
        hypo = 1.0 - frac
        np.nan_to_num(hypo, copy=False, nan=0.0)
        np.clip(hypo, 0.0, 1.0, out=hypo)
        counts = np.rint(hypo * bulk_scale).astype(np.int32)
    elif bulk_count_mode == "mc_frac_int":
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = np.where(cov_ok, sum_mc_total / np.maximum(sum_cov_total, 1), 0.0)
        counts = np.rint(frac * bulk_scale).astype(np.int32)
    else:
        raise ValueError(f"unknown bulk count_mode: {bulk_count_mode}")

    # 6. Write outputs
    counts_sparse = sp.csc_matrix(counts)
    npz_path = out_dir / "bulk_counts.npz"
    sp.save_npz(str(npz_path), counts_sparse)
    log.info("Wrote %s — shape %s, nnz %d (%.2f%% density)",
             npz_path, counts.shape, counts_sparse.nnz,
             100 * counts_sparse.nnz / counts.size)

    samples_df = pd.DataFrame({
        "sample_id":          wanted_ids,
        "total_mc_summed":    sum_mc_total.sum(axis=0),
        "total_cov_summed":   sum_cov_total.sum(axis=0),
        "n_bins_observed":    (sum_cov_total >= int(bcfg.get("min_bin_coverage", 10))).sum(axis=0),
        "n_bins_hypo":        counts.sum(axis=0),
    })
    samples_df.to_csv(out_dir / "bulk_samples.tsv", sep="\t", index=False)
    log.info("Wrote bulk_samples.tsv (%d samples)", len(samples_df))

    summary = {
        "config_file":   str(args.config),
        "run_tag":       args.run_tag,
        "n_features":    int(n_features),
        "n_samples":     int(n_samples),
        "nnz":           int(counts_sparse.nnz),
        "median_total_mc":    float(np.median(samples_df["total_mc_summed"])),
        "median_total_cov":   float(np.median(samples_df["total_cov_summed"])),
        "median_n_bins_hypo": float(np.median(samples_df["n_bins_hypo"])),
        "config_resolved":    cfg,
    }
    (out_dir / "bulk_extraction_summary.json").write_text(json.dumps(summary, indent=2))
    log.info("Done.")


if __name__ == "__main__":
    main()
