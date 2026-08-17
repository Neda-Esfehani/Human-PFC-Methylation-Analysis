#!/usr/bin/env python3
"""
binarize_bulk_bidirectional.py
==============================
Like binarize_bulk_per_sample.py, but produces TWO channels per bin (hypo and
meth), matching the "bidirectional" count_mode of extract_features_mcds.py.

Per sample:
  - hypo channel: 1 if bin is in the top P% most-hypomethylated for that sample
  - meth channel: 1 if bin is in the top P% most-METHYLATED for that sample

These channels go into separate feature columns (interleaved as
<bin>__hypo and <bin>__meth, matching the training feature_id format).

Run:
  python binarize_bulk_bidirectional.py \
      --old-bulk-dir <existing per-chr cache root> \
      --old-features-tsv <single-cell features.tsv used for that cache> \
      --new-features-tsv <BIDIRECTIONAL features.tsv from refilter> \
      --new-bulk-dir <output> \
      --percentile 25 --min-bin-coverage 10
"""

from __future__ import annotations
import argparse, json, logging, sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S", stream=sys.stdout)
log = logging.getLogger("binarize_bulk_bidir")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old-bulk-dir", required=True, type=Path,
                    help="Has per_chromosome/*.npz from extract_features_bulk.py")
    ap.add_argument("--old-features-tsv", required=True, type=Path,
                    help="features.tsv used during the original bulk extraction "
                         "(defines row order of per-chr arrays). NOT bidirectional.")
    ap.add_argument("--new-features-tsv", required=True, type=Path,
                    help="BIDIRECTIONAL features.tsv from extract_features_mcds.py "
                         "with feature_ids ending in __hypo or __meth")
    ap.add_argument("--new-bulk-dir", required=True, type=Path)
    ap.add_argument("--percentile", type=float, default=25)
    ap.add_argument("--min-bin-coverage", type=int, default=10)
    args = ap.parse_args()

    args.new_bulk_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load old features (defines per-chr cache ordering)
    old_feats = pd.read_csv(args.old_features_tsv, sep="\t")
    old_id_to_idx = {fid: i for i, fid in enumerate(old_feats["feature_id"])}

    # 2. Load new (bidirectional) features. Each row's feature_id ends in
    #    __hypo or __meth. Strip the suffix to get the underlying bin id,
    #    then look it up in the old (non-bidirectional) cache.
    new_feats = pd.read_csv(args.new_features_tsv, sep="\t")
    if not new_feats["feature_id"].astype(str).str.endswith(("__hypo", "__meth")).all():
        raise ValueError(
            "new-features-tsv must be a BIDIRECTIONAL features.tsv with "
            "every feature_id ending in __hypo or __meth"
        )

    # For each new feature row: figure out its bin's index in the cache,
    # and remember whether this row is the hypo or meth channel
    keep_idx_in_cache = []
    channel_per_row = []   # 'hypo' or 'meth'
    missing_bins = []
    for fid in new_feats["feature_id"].astype(str):
        if fid.endswith("__hypo"):
            channel = "hypo"
            bin_id = fid[:-len("__hypo")]
        else:
            channel = "meth"
            bin_id = fid[:-len("__meth")]
        if bin_id in old_id_to_idx:
            keep_idx_in_cache.append(old_id_to_idx[bin_id])
            channel_per_row.append(channel)
        else:
            missing_bins.append(bin_id)
            keep_idx_in_cache.append(-1)
            channel_per_row.append(channel)
    keep_idx_in_cache = np.array(keep_idx_in_cache, dtype=np.int64)
    channel_per_row = np.array(channel_per_row, dtype=object)
    log.info("New features: %d (%d hypo, %d meth)",
             len(new_feats),
             int((channel_per_row == "hypo").sum()),
             int((channel_per_row == "meth").sum()))
    log.info("Bins resolvable in old cache: %d / %d unique bins",
             int((keep_idx_in_cache >= 0).sum()),
             len(set(b for b in
                     [fid[:-6] if fid.endswith('__hypo') else fid[:-6]
                      for fid in new_feats['feature_id']])))
    if missing_bins:
        log.warning("%d bins not in old cache — those rows will be all-zero. "
                    "First few: %s", len(set(missing_bins)),
                    list(set(missing_bins))[:5])

    # 3. Sum mc and cov across per-chromosome cache, restricted to bins we
    #    care about. We need each underlying bin only once even though it
    #    appears twice in keep_idx_in_cache (once for hypo, once for meth).
    unique_cache_idx = np.array(sorted(set(int(i) for i in keep_idx_in_cache if i >= 0)),
                                dtype=np.int64)
    log.info("Unique bins to load from cache: %d", len(unique_cache_idx))

    per_chr_dir = args.old_bulk_dir / "per_chromosome"
    chr_files = sorted(per_chr_dir.glob("*.npz"))
    if not chr_files:
        raise FileNotFoundError(f"No per-chromosome files in {per_chr_dir}")
    first = np.load(chr_files[0])
    n_samples = first["sum_mc"].shape[1]
    n_unique = len(unique_cache_idx)
    sum_mc = np.zeros((n_unique, n_samples), dtype=np.float64)
    sum_cov = np.zeros((n_unique, n_samples), dtype=np.float64)
    for cf in chr_files:
        arr = np.load(cf)
        sum_mc  += arr["sum_mc"][unique_cache_idx, :]
        sum_cov += arr["sum_cov"][unique_cache_idx, :]
    log.info("Accumulated sums across %d chromosomes", len(chr_files))

    # 4. Compute hypo fraction and meth fraction per (unique_bin, sample)
    cov_ok = sum_cov >= args.min_bin_coverage
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = np.where(cov_ok, sum_mc / np.maximum(sum_cov, 1), np.nan)
    hypo_score = 1.0 - frac    # high = strongly hypomethylated
    meth_score = frac          # high = strongly methylated
    # NaN bins (low coverage) won't pass the percentile cut

    # 5. Per-sample percentile binarization per channel
    n_features_new = len(new_feats)
    counts = np.zeros((n_features_new, n_samples), dtype=np.int32)

    # Build a cache_idx → unique_idx map (fast lookup)
    cache_to_unique = {int(c): u for u, c in enumerate(unique_cache_idx)}

    for s in range(n_samples):
        h = hypo_score[:, s]
        m = meth_score[:, s]
        valid_h = ~np.isnan(h)
        valid_m = ~np.isnan(m)
        if not valid_h.any() or not valid_m.any():
            log.warning("  sample %d: no valid bins, leaving zeros", s)
            continue
        thr_h = np.percentile(h[valid_h], 100 - args.percentile)
        thr_m = np.percentile(m[valid_m], 100 - args.percentile)
        ones_h_unique = (h >= thr_h) & valid_h
        ones_m_unique = (m >= thr_m) & valid_m

        # For every new feature row, look up the underlying bin's unique index,
        # then assign the appropriate channel's flag
        for r in range(n_features_new):
            cache_i = int(keep_idx_in_cache[r])
            if cache_i < 0:
                continue
            unique_i = cache_to_unique[cache_i]
            if channel_per_row[r] == "hypo":
                counts[r, s] = int(ones_h_unique[unique_i])
            else:
                counts[r, s] = int(ones_m_unique[unique_i])

        if s < 5:
            n_h = int(ones_h_unique.sum())
            n_m = int(ones_m_unique.sum())
            log.info("  sample %d: hypo thr=%.3f → %d ones; meth thr=%.3f → %d ones",
                     s, thr_h, n_h, thr_m, n_m)

    counts_sp = sp.csc_matrix(counts)
    sp.save_npz(args.new_bulk_dir / "bulk_counts.npz", counts_sp)
    log.info("Wrote bulk_counts.npz: shape %s, nnz %d (%.2f%% density)",
             counts.shape, counts_sp.nnz,
             100 * counts_sp.nnz / counts.size)

    # 6. Samples table
    old_samples = args.old_bulk_dir / "bulk_samples.tsv"
    if old_samples.exists():
        samples_df = pd.read_csv(old_samples, sep="\t")
        samples_df["n_features_hypo"] = (
            counts[(channel_per_row == "hypo"), :].sum(axis=0)
        )
        samples_df["n_features_meth"] = (
            counts[(channel_per_row == "meth"), :].sum(axis=0)
        )
        samples_df.to_csv(args.new_bulk_dir / "bulk_samples.tsv",
                          sep="\t", index=False)

    summary = {
        "source_bulk_dir":   str(args.old_bulk_dir),
        "new_features_tsv":  str(args.new_features_tsv),
        "binarization":      f"per-sample bidirectional, top-{args.percentile}% per channel",
        "n_features_new":    int(n_features_new),
        "n_samples":         int(n_samples),
        "nnz_new":           int(counts_sp.nnz),
    }
    (args.new_bulk_dir / "binarize_summary.json").write_text(
        json.dumps(summary, indent=2))
    log.info("Done.")


if __name__ == "__main__":
    main()
