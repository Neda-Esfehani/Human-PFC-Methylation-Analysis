#!/usr/bin/env python3
"""
refilter_features_per_celltype.py
=================================
Takes an existing extraction directory (counts.npz + cells.tsv + features.tsv)
and produces a new extraction directory whose feature set is the UNION of the
top-K most cell-type-discriminative bins per cell type, rather than a global
top-N variable ranking.

Why
---
With class imbalance, global "top-N variable" ranks bins by overall variance,
which is dominated by whichever class produces the most variation. In your
data that's the glial subtypes — even though Exc+Inh make up ~90% of cells.
The result: phi columns for rare types are uniform-ish (high effective bins),
and bulk inference assigns most mass to those uniform topics.

Per-cell-type selection guarantees each topic has its own discriminative bins.
This run uses the Option C hybrid channel policy by default: Exc and Micro can
select either bidirectional channel, Astro and Oligo select hypo-only rows, and
Inh selects meth-only rows.

Score
-----
For binarized_hypo counts:
  p_in   = fraction of cells of class C with bin observed (count > 0)
  p_out  = fraction of cells NOT of class C with bin observed
  score  = log2((p_in + eps) / (p_out + eps))
A bin gets a |score| per cell type. We keep the top-K bins per cell type by
absolute score, then take the union.

Run
---
    python refilter_features_per_celltype.py \
        --in-dir  /scratch/.../dryrun_binhypo \
        --out-dir /scratch/.../dryrun_binhypo_perct \
        --top-k-per-celltype 1000
"""

from __future__ import annotations
import argparse
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S", stream=sys.stdout)
log = logging.getLogger("refilter")

HYBRID_OPTION_C_CHANNELS = {
    "Astro": {"hypo"},
    "Oligo": {"hypo"},
    "Inh": {"meth"},
    "Exc": {"hypo", "meth"},
    "Micro": {"hypo", "meth"},
}


def infer_feature_channels(feats: pd.DataFrame) -> np.ndarray:
    """Return 'hypo'/'meth' per feature row for bidirectional features."""
    if "channel" in feats.columns:
        channels = feats["channel"].astype(str).to_numpy()
    else:
        feature_ids = feats["feature_id"].astype(str)
        channels = np.where(
            feature_ids.str.endswith("__hypo"),
            "hypo",
            np.where(feature_ids.str.endswith("__meth"), "meth", ""),
        )
    valid = np.isin(channels, ["hypo", "meth"])
    if not valid.all():
        bad = feats.loc[~valid, "feature_id"].astype(str).head(5).tolist()
        raise ValueError(
            "Hybrid channel filtering requires bidirectional feature rows "
            f"ending in __hypo or __meth. First invalid rows: {bad}"
        )
    return channels


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-dir",  required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--top-k-per-celltype", type=int, default=1000,
                    help="Keep this many top-discriminative bins per cell type")
    ap.add_argument("--min-cells-per-feature", type=int, default=10,
                    help="Drop features observed in fewer cells than this "
                         "(applied BEFORE per-celltype scoring)")
    ap.add_argument("--channel-policy", choices=("hybrid_option_c", "all"),
                    default="hybrid_option_c",
                    help="Feature-channel policy used during per-cell-type "
                         "selection. hybrid_option_c keeps Astro/Oligo hypo, "
                         "Inh meth, and Exc/Micro both channels.")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load existing extraction
    counts = sp.load_npz(args.in_dir / "counts.npz")    # features × cells
    counts = counts.tocsr()                              # row-slice efficient
    cells = pd.read_csv(args.in_dir / "cells.tsv", sep="\t")
    feats = pd.read_csv(args.in_dir / "features.tsv", sep="\t")
    log.info("Loaded: %d features × %d cells, nnz=%d",
             counts.shape[0], counts.shape[1], counts.nnz)

    if cells["cell_type"].isna().any():
        raise ValueError("cells.tsv has missing cell_type values")
    cell_types = cells["cell_type"].to_numpy()
    unique_types = sorted(np.unique(cell_types))
    log.info("Cell types: %s", unique_types)

    feature_channels = infer_feature_channels(feats)
    if args.channel_policy == "hybrid_option_c":
        log.info("Using Option C hybrid channel policy: %s",
                 {k: sorted(v) for k, v in HYBRID_OPTION_C_CHANNELS.items()})
    else:
        log.info("Using all bidirectional channels for every cell type")

    # 2. Pre-filter: bins observed in too few cells overall are uninformative
    n_cells_per_feat = np.asarray((counts > 0).sum(axis=1)).ravel()
    pre_keep = n_cells_per_feat >= args.min_cells_per_feature
    log.info("Bins surviving min_cells_per_feature=%d: %d / %d",
             args.min_cells_per_feature, pre_keep.sum(), len(pre_keep))

    # 3. Per-cell-type log fold-change of "observed-in-bin" rate
    # For binarized counts, "observed" == count > 0. For mc_hypo_int, we threshold
    # at count > 0, which means "any hypomethylation present" — same idea.
    binary = (counts > 0).astype(np.float32)            # features × cells, float
    log.info("Computing per-cell-type discriminative scores...")

    eps = 1e-3
    selected_per_type = {}
    score_matrix = np.zeros((counts.shape[0], len(unique_types)),
                            dtype=np.float32)

    for k, ct in enumerate(unique_types):
        in_idx = np.where(cell_types == ct)[0]
        out_idx = np.where(cell_types != ct)[0]
        n_in, n_out = len(in_idx), len(out_idx)

        # Sum across cells per bin → number of cells where bin is observed
        in_obs = np.asarray(binary[:, in_idx].sum(axis=1)).ravel() / n_in
        out_obs = np.asarray(binary[:, out_idx].sum(axis=1)).ravel() / n_out

        # Symmetric log fold change (positive = enriched in this type;
        # negative = depleted in this type, also discriminative)
        score = np.log2((in_obs + eps) / (out_obs + eps))
        score_matrix[:, k] = score

        # Restrict to pre-filtered rows and the channel policy, then take
        # top-K by |score|. For Option C this prevents weak off-channel rows
        # from diluting cell-type-specific topic concentration.
        allowed_channels = (
            HYBRID_OPTION_C_CHANNELS.get(ct, {"hypo", "meth"})
            if args.channel_policy == "hybrid_option_c"
            else {"hypo", "meth"}
        )
        channel_keep = np.isin(feature_channels, list(allowed_channels))
        valid = pre_keep & channel_keep
        valid_idx = np.where(valid)[0]
        if valid_idx.size == 0:
            raise ValueError(f"No valid features for cell type {ct}")
        top = valid_idx[np.argsort(-np.abs(score[valid_idx]))[:args.top_k_per_celltype]]
        selected_per_type[ct] = set(top.tolist())
        top_channels = pd.Series(feature_channels[top]).value_counts().to_dict()
        log.info("  %s: allowed=%s top-%d range |score| = [%.3f, %.3f], channels=%s",
                 ct, sorted(allowed_channels), args.top_k_per_celltype,
                 abs(score[top]).min(), abs(score[top]).max(),
                 top_channels)

    # 4. Union
    all_selected = sorted(set().union(*selected_per_type.values()))
    log.info("Union across cell types: %d unique feature rows (vs %d original features)",
             len(all_selected), counts.shape[0])

    # Per-cell-type contribution
    for ct in unique_types:
        contrib = len(selected_per_type[ct] & set(all_selected))
        log.info("  %s contributes %d feature rows", ct, contrib)

    # 5. Subset and write
    keep_idx = np.array(all_selected, dtype=np.int64)
    new_counts = counts[keep_idx, :].tocsc()
    new_feats = feats.iloc[keep_idx].reset_index(drop=True)

    # Add per-cell-type score columns to features.tsv for diagnostic use
    for k, ct in enumerate(unique_types):
        new_feats[f"score_{ct}"] = score_matrix[keep_idx, k]

    sp.save_npz(args.out_dir / "counts.npz", new_counts)
    new_feats.to_csv(args.out_dir / "features.tsv", sep="\t", index=False)
    bin_only = new_feats.copy()
    bin_only["feature_id"] = (
        bin_only["feature_id"].astype(str)
        .str.replace(r"__(hypo|meth)$", "", regex=True)
    )
    bin_only = bin_only.drop(columns=["channel"], errors="ignore")
    bin_only = bin_only.drop_duplicates(subset=["feature_id", "chrom", "start", "end"])
    bin_only.to_csv(args.out_dir / "features_bin_only.tsv", sep="\t", index=False)
    cells.to_csv(args.out_dir / "cells.tsv", sep="\t", index=False)

    # Summary
    summary = {
        "source_dir": str(args.in_dir),
        "n_features_original": int(counts.shape[0]),
        "n_features_new":      int(new_counts.shape[0]),
        "n_unique_bins_new":   int(len(bin_only)),
        "n_cells":             int(counts.shape[1]),
        "nnz_original":        int(counts.nnz),
        "nnz_new":             int(new_counts.nnz),
        "top_k_per_celltype":  args.top_k_per_celltype,
        "channel_policy":      args.channel_policy,
        "channel_policy_detail": {
            ct: sorted(channels)
            for ct, channels in HYBRID_OPTION_C_CHANNELS.items()
        } if args.channel_policy == "hybrid_option_c" else "all",
        "cells_per_type":      cells["cell_type"].value_counts().to_dict(),
        "bins_per_type_top": {
            ct: len(selected_per_type[ct]) for ct in unique_types
        },
        "selected_channels_per_type": {
            ct: pd.Series(feature_channels[list(selected_per_type[ct])])
            .value_counts().to_dict()
            for ct in unique_types
        },
    }
    (args.out_dir / "extraction_summary.json").write_text(
        json.dumps(summary, indent=2)
    )
    log.info("Wrote new extraction to %s", args.out_dir)
    log.info("Done.")


if __name__ == "__main__":
    main()
