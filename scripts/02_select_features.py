#!/usr/bin/env python3
"""Select the union of top cell-type-discriminative methylation features."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))
from config_utils import load_config, result_path, write_json


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    settings = config["reference"]
    source = result_path(config, "01_reference", "raw")
    output = result_path(config, "01_reference", "selected")
    output.mkdir(parents=True, exist_ok=True)

    counts = sp.load_npz(source / "counts.npz").tocsr()
    cells = pd.read_csv(source / "cells.tsv", sep="\t")
    features = pd.read_csv(source / "features.tsv", sep="\t")
    if counts.shape != (len(features), len(cells)):
        raise ValueError("Reference counts, cells, and features are not aligned")

    cell_types = cells["cell_type"].astype(str).to_numpy()
    binary = (counts > 0).astype(np.float32)
    observed = np.asarray(binary.sum(axis=1)).ravel()
    eligible = observed >= int(settings["feature_selection_min_cells"])
    scores = np.zeros((counts.shape[0], len(settings["cell_types"])), dtype=np.float32)
    selected: dict[str, np.ndarray] = {}
    epsilon = 1e-3

    for index, cell_type in enumerate(settings["cell_types"]):
        inside = np.flatnonzero(cell_types == cell_type)
        outside = np.flatnonzero(cell_types != cell_type)
        if not len(inside):
            raise ValueError(f"No cells found for configured type {cell_type}")
        inside_rate = np.asarray(binary[:, inside].mean(axis=1)).ravel()
        outside_rate = np.asarray(binary[:, outside].mean(axis=1)).ravel()
        score = np.log2((inside_rate + epsilon) / (outside_rate + epsilon))
        scores[:, index] = score
        allowed = settings["channel_policy"][cell_type]
        valid = eligible & features["channel"].isin(allowed).to_numpy()
        valid_indices = np.flatnonzero(valid)
        top_n = min(int(settings["top_features_per_cell_type"]), len(valid_indices))
        selected[cell_type] = valid_indices[
            np.argsort(-np.abs(score[valid_indices]))[:top_n]
        ]

    retained = np.array(
        sorted(set().union(*(set(values.tolist()) for values in selected.values()))),
        dtype=np.int64,
    )
    selected_counts = counts[retained].tocsc()
    selected_features = features.iloc[retained].reset_index(drop=True)
    for index, cell_type in enumerate(settings["cell_types"]):
        selected_features[f"score_{cell_type}"] = scores[retained, index]

    bin_features = selected_features.copy()
    bin_features["feature_id"] = bin_features["feature_id"].str.replace(
        r"__(hypo|meth)$", "", regex=True
    )
    bin_features = bin_features.drop(columns=["channel"], errors="ignore").drop_duplicates(
        ["feature_id", "chrom", "start", "end"]
    )

    sp.save_npz(output / "counts.npz", selected_counts)
    cells.to_csv(output / "cells.tsv", sep="\t", index=False)
    selected_features.to_csv(output / "features.tsv", sep="\t", index=False)
    bin_features.to_csv(output / "features_bin_only.tsv", sep="\t", index=False)
    write_json(
        output / "summary.json",
        {
            "config": str(config_path),
            "n_source_features": int(counts.shape[0]),
            "n_selected_features": int(selected_counts.shape[0]),
            "n_unique_genomic_bins": int(len(bin_features)),
            "n_cells": int(selected_counts.shape[1]),
            "nnz": int(selected_counts.nnz),
            "top_features_per_cell_type": int(settings["top_features_per_cell_type"]),
            "channel_policy": settings["channel_policy"],
            "selected_channel_counts": {
                cell_type: features.iloc[indices]["channel"].value_counts().to_dict()
                for cell_type, indices in selected.items()
            },
        },
    )
    print(
        f"Selected {selected_counts.shape[0]} feature rows from "
        f"{len(bin_features)} unique genomic bins"
    )


if __name__ == "__main__":
    main()

