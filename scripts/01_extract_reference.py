#!/usr/bin/env python3
"""Extract and bidirectionally encode the single-cell methylation reference."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))
from config_utils import file_sha256, load_config, require_files, result_path, write_json
from mcds_utils import open_mcds, read_counts


def bidirectional_counts(
    methylated: np.ndarray,
    coverage: np.ndarray,
    threshold: float,
    minimum_coverage: int,
    chunk_size: int = 500,
) -> sp.csr_matrix:
    """Encode each bin as mutually interpretable hypo and meth binary channels."""
    blocks: list[sp.csr_matrix] = []
    for left in range(0, methylated.shape[0], chunk_size):
        right = min(left + chunk_size, methylated.shape[0])
        mc = methylated[left:right].astype(np.float32, copy=False)
        cov = coverage[left:right].astype(np.float32, copy=False)
        valid = cov >= minimum_coverage
        with np.errstate(divide="ignore", invalid="ignore"):
            fraction = np.where(valid, mc / np.maximum(cov, 1), np.nan)
        # Keep int32 to reproduce the original variance-ranking precision.
        encoded = np.zeros((right - left, 2 * methylated.shape[1]), dtype=np.int32)
        encoded[:, 0::2] = np.isfinite(fraction) & (fraction < threshold)
        encoded[:, 1::2] = np.isfinite(fraction) & (fraction > 1 - threshold)
        blocks.append(sp.csr_matrix(encoded))
    return sp.vstack(blocks, format="csr")


def expand_features(features: pd.DataFrame) -> pd.DataFrame:
    repeated = features.loc[features.index.repeat(2)].reset_index(drop=True)
    repeated["channel"] = np.tile(["hypo", "meth"], len(features))
    repeated["feature_id"] = (
        repeated["feature_id"].astype(str) + "__" + repeated["channel"]
    )
    return repeated


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    reference = config["reference"]
    output = result_path(config, "01_reference", "raw")
    output.mkdir(parents=True, exist_ok=True)
    require_files([reference["mcds_file"], reference["cell_labels_csv"]])

    dataset = open_mcds(reference["mcds_file"])
    methylated, coverage, cell_ids, base_features = read_counts(
        dataset, reference["feature_set"], reference["methylation_context"]
    )
    counts = bidirectional_counts(
        methylated,
        coverage,
        float(reference["binary_threshold"]),
        int(reference["min_feature_coverage"]),
    )
    features = expand_features(base_features)

    labels = pd.read_csv(reference["cell_labels_csv"]).drop_duplicates(
        reference["cell_id_column"]
    )
    label_map = labels.set_index(reference["cell_id_column"])[
        reference["cell_type_column"]
    ]
    cells = pd.DataFrame({"cell_id": cell_ids})
    cells["cell_type"] = cells["cell_id"].map(label_map)
    cells["total_signal"] = np.asarray(counts.sum(axis=1)).ravel()
    cells["total_coverage"] = coverage.sum(axis=1, dtype=np.int64)
    cells["n_active_features"] = np.asarray((counts > 0).sum(axis=1)).ravel()

    keep_cell = (
        cells["cell_type"].isin(reference["cell_types"])
        & (cells["total_signal"] >= int(reference["min_cell_total_signal"]))
    )
    preliminary = cells.loc[keep_cell, "cell_type"].value_counts()
    retained_types = preliminary[
        preliminary >= int(reference["min_cells_per_type"])
    ].index
    keep_cell &= cells["cell_type"].isin(retained_types)
    cells = cells.loc[keep_cell].reset_index(drop=True)
    counts = counts[np.flatnonzero(keep_cell), :]

    observed = np.asarray((counts > 0).sum(axis=0)).ravel()
    keep_feature = observed >= int(reference["min_cells_per_feature"])
    cap = reference.get("initial_feature_cap")
    if cap and keep_feature.sum() > int(cap):
        candidate_counts = counts[:, keep_feature]
        log_counts = candidate_counts.copy()
        log_counts.data = np.log1p(log_counts.data)
        n_cells = candidate_counts.shape[0]
        means = np.asarray(log_counts.sum(axis=0)).ravel() / n_cells
        squared = log_counts.copy()
        squared.data **= 2
        variances = (
            np.asarray(squared.sum(axis=0)).ravel() / n_cells - means ** 2
        )
        candidate = np.flatnonzero(keep_feature)
        selected = candidate[np.argsort(-variances)[: int(cap)]]
        keep_feature = np.zeros(counts.shape[1], dtype=bool)
        keep_feature[selected] = True

    features["n_cells_observed"] = observed
    features = features.loc[keep_feature].reset_index(drop=True)
    counts = counts[:, keep_feature].T.tocsc()
    sp.save_npz(output / "counts.npz", counts)
    cells.to_csv(output / "cells.tsv", sep="\t", index=False)
    features.to_csv(output / "features.tsv", sep="\t", index=False)
    write_json(
        output / "summary.json",
        {
            "config": str(config_path),
            "mcds_sha256": file_sha256(reference["mcds_file"]),
            "labels_sha256": file_sha256(reference["cell_labels_csv"]),
            "n_cells": int(counts.shape[1]),
            "n_features": int(counts.shape[0]),
            "nnz": int(counts.nnz),
            "cells_per_type": cells["cell_type"].value_counts().to_dict(),
            "encoding": {
                "hypo": f"methylation fraction < {reference['binary_threshold']}",
                "meth": f"methylation fraction > {1-float(reference['binary_threshold'])}",
                "minimum_coverage": int(reference["min_feature_coverage"]),
            },
        },
    )
    print(f"Wrote {counts.shape[0]} features x {counts.shape[1]} cells to {output}")


if __name__ == "__main__":
    main()
