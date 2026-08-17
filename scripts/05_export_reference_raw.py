#!/usr/bin/env python3
"""Export raw mc and coverage for selected bins for production-like validation."""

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
from mcds_utils import open_mcds, read_counts


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    reference = config["reference"]
    selected_dir = result_path(config, "01_reference", "selected")
    output = result_path(config, "03_validation", "raw_reference")
    output.mkdir(parents=True, exist_ok=True)

    cells = pd.read_csv(selected_dir / "cells.tsv", sep="\t")
    selected = pd.read_csv(selected_dir / "features.tsv", sep="\t")
    selected["genomic_bin"] = selected["feature_id"].str.replace(
        r"__(hypo|meth)$", "", regex=True
    )
    bins = selected[["genomic_bin", "chrom", "start", "end"]].drop_duplicates(
        "genomic_bin"
    )

    dataset = open_mcds(reference["mcds_file"])
    methylated, coverage, cell_ids, all_features = read_counts(
        dataset, reference["feature_set"], reference["methylation_context"]
    )
    cell_index = pd.Series(np.arange(len(cell_ids)), index=cell_ids)
    feature_index = pd.Series(
        np.arange(len(all_features)), index=all_features["feature_id"].astype(str)
    )
    missing_cells = cells.loc[~cells["cell_id"].isin(cell_index.index), "cell_id"]
    missing_bins = bins.loc[~bins["genomic_bin"].isin(feature_index.index), "genomic_bin"]
    if len(missing_cells) or len(missing_bins):
        raise ValueError(
            f"Cannot align MCDS: {len(missing_cells)} cells and {len(missing_bins)} bins missing"
        )

    cell_positions = cell_index.loc[cells["cell_id"]].to_numpy()
    feature_positions = feature_index.loc[bins["genomic_bin"]].to_numpy()
    raw_mc = sp.csc_matrix(methylated[np.ix_(cell_positions, feature_positions)].T)
    raw_cov = sp.csc_matrix(coverage[np.ix_(cell_positions, feature_positions)].T)
    sp.save_npz(output / "raw_mc.npz", raw_mc)
    sp.save_npz(output / "raw_cov.npz", raw_cov)
    bins.to_csv(output / "features.tsv", sep="\t", index=False)
    cells[["cell_id", "cell_type"]].to_csv(output / "cells.tsv", sep="\t", index=False)
    write_json(
        output / "summary.json",
        {
            "config": str(config_path),
            "n_bins": int(raw_mc.shape[0]),
            "n_cells": int(raw_mc.shape[1]),
            "mc_nnz": int(raw_mc.nnz),
            "coverage_nnz": int(raw_cov.nnz),
        },
    )
    print(f"Wrote raw validation matrices to {output}")


if __name__ == "__main__":
    main()
