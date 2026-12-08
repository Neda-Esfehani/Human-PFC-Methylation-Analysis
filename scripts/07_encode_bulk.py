#!/usr/bin/env python3
"""Encode real bulk methylation in the selected bidirectional feature space."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))
from config_utils import file_sha256, load_config, require_files, result_path, write_json


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    bulk = config["bulk"]
    encoding = config.get("encoding", {})
    selected_dir = result_path(config, "01_reference", "selected")
    output = result_path(config, "04_bulk", "encoded")
    output.mkdir(parents=True, exist_ok=True)

    cache_dir = Path(bulk["source_cache_dir"])
    alignment_path = Path(bulk["source_feature_alignment_tsv"])
    selected_path = selected_dir / "features.tsv"
    sample_path = cache_dir / "bulk_samples.tsv"
    contract_path = cache_dir / "cache_contract.json"
    require_files([alignment_path, selected_path, sample_path, contract_path])
    contract = json.loads(contract_path.read_text())
    chromosome_files = [
        cache_dir / "per_chromosome" / f"{chromosome}.npz"
        for chromosome in contract["chromosomes"]
    ]
    require_files(chromosome_files)
    actual_cache_files = set((cache_dir / "per_chromosome").glob("*.npz"))
    if actual_cache_files != set(chromosome_files):
        raise ValueError("Per-chromosome cache files do not match the cache contract")
    if contract["selected_bins_sha256"] != file_sha256(alignment_path):
        raise ValueError("Bulk cache and selected-bin table checksums differ")

    alignment = pd.read_csv(alignment_path, sep="\t")
    selected = pd.read_csv(selected_path, sep="\t")
    samples = pd.read_csv(sample_path, sep="\t")
    metadata = pd.read_csv(bulk["sample_metadata_csv"], dtype=str)
    sample_id_column = bulk["sample_id_column"]
    if sample_id_column not in metadata:
        raise ValueError(f"Bulk metadata lacks sample ID column: {sample_id_column}")
    excluded = {str(value) for value in bulk.get("exclude_sample_ids", [])}
    expected_sample_ids = metadata.loc[
        ~metadata[sample_id_column].isin(excluded), sample_id_column
    ].tolist()
    expected_n = int(bulk["expected_samples_after_exclusion"])
    if len(expected_sample_ids) != expected_n:
        raise ValueError(
            f"Metadata produced {len(expected_sample_ids)} retained samples; expected {expected_n}"
        )
    actual_sample_ids = samples["sample_id"].astype(str).tolist()
    if actual_sample_ids != [str(value) for value in contract["sample_ids"]]:
        raise ValueError("Bulk sample table order differs from the cache contract")
    if actual_sample_ids != expected_sample_ids:
        missing = sorted(set(expected_sample_ids).difference(actual_sample_ids))
        unexpected = sorted(set(actual_sample_ids).difference(expected_sample_ids))
        raise ValueError(
            "Bulk cache samples do not match metadata after configured exclusions. "
            f"Missing={missing}; unexpected={unexpected}; order_match=False"
        )
    cache_index = pd.Series(np.arange(len(alignment)), index=alignment["feature_id"].astype(str))
    selected["genomic_bin"] = selected["feature_id"].str.replace(
        r"__(hypo|meth)$", "", regex=True
    )
    selected["channel"] = selected["feature_id"].str.extract(r"__(hypo|meth)$")[0]
    row_to_cache = selected["genomic_bin"].map(cache_index)
    if row_to_cache.isna().any():
        missing = selected.loc[row_to_cache.isna(), "genomic_bin"].drop_duplicates()
        raise ValueError(
            f"{len(missing)} selected bins are absent from the bulk cache alignment; "
            f"first: {missing.head().tolist()}"
        )
    row_to_cache = row_to_cache.astype(int).to_numpy()
    unique_cache_rows = np.unique(row_to_cache)
    cache_to_local = {cache_row: index for index, cache_row in enumerate(unique_cache_rows)}
    row_to_local = np.array([cache_to_local[index] for index in row_to_cache])

    first = np.load(chromosome_files[0])
    n_samples = first["sum_mc"].shape[1]
    if n_samples != len(samples):
        raise ValueError("Bulk sample table is not aligned with per-chromosome cache")
    sum_mc = np.zeros((len(unique_cache_rows), n_samples), dtype=np.float64)
    sum_cov = np.zeros_like(sum_mc)
    for chromosome_file in chromosome_files:
        arrays = np.load(chromosome_file)
        sum_mc += arrays["sum_mc"][unique_cache_rows, :]
        sum_cov += arrays["sum_cov"][unique_cache_rows, :]

    minimum_coverage = int(bulk["minimum_bin_coverage"])
    percentile = float(bulk["percentile"])
    valid = sum_cov >= minimum_coverage
    with np.errstate(divide="ignore", invalid="ignore"):
        methylation = np.where(valid, sum_mc / np.maximum(sum_cov, 1), np.nan)
    counts = np.zeros((len(selected), n_samples), dtype=np.int8)
    channels = selected["channel"].to_numpy()

    threshold_rows: list[dict[str, float | str | int]] = []
    if encoding.get("bulk_mode") == "pooled_quantile":
        pooled = methylation[np.isfinite(methylation)]
        if not len(pooled):
            raise ValueError("No valid bulk methylation fractions for pooled quantiles")
        hypo_beta_threshold = float(np.quantile(pooled, percentile / 100))
        meth_beta_threshold = float(np.quantile(pooled, 1 - percentile / 100))
    else:
        hypo_beta_threshold = np.nan
        meth_beta_threshold = np.nan

    for sample_index, sample_id in enumerate(samples["sample_id"].astype(str)):
        fraction = methylation[:, sample_index]
        observed = np.isfinite(fraction)
        if not observed.any():
            threshold_rows.append(
                {"sample_id": sample_id, "hypo_threshold": np.nan, "meth_threshold": np.nan}
            )
            continue
        if encoding.get("bulk_mode") == "pooled_quantile":
            hypo_active = observed & (fraction <= hypo_beta_threshold)
            meth_active = observed & (fraction >= meth_beta_threshold)
            hypo_threshold = hypo_beta_threshold
            meth_threshold = meth_beta_threshold
        else:
            probability = 1 - percentile / 100
            hypo_threshold = np.quantile(1 - fraction[observed], probability)
            meth_threshold = np.quantile(fraction[observed], probability)
            hypo_active = observed & ((1 - fraction) >= hypo_threshold)
            meth_active = observed & (fraction >= meth_threshold)
        counts[:, sample_index] = np.where(
            channels == "hypo", hypo_active[row_to_local], meth_active[row_to_local]
        )
        threshold_rows.append(
            {
                "sample_id": sample_id,
                "hypo_threshold": float(hypo_threshold),
                "meth_threshold": float(meth_threshold),
                "n_valid_bins": int(observed.sum()),
                "n_hypo_features": int(counts[channels == "hypo", sample_index].sum()),
                "n_meth_features": int(counts[channels == "meth", sample_index].sum()),
            }
        )

    sparse_counts = sp.csc_matrix(counts)
    sp.save_npz(output / "bulk_counts.npz", sparse_counts)
    samples.to_csv(output / "samples.tsv", sep="\t", index=False)
    selected.to_csv(output / "features.tsv", sep="\t", index=False)
    pd.DataFrame(threshold_rows).to_csv(
        output / "sample_encoding_thresholds.tsv", sep="\t", index=False
    )
    write_json(
        output / "summary.json",
        {
            "config": str(config_path),
            "source_cache_dir": str(cache_dir),
            "source_alignment": str(alignment_path),
            "n_samples": int(n_samples),
            "sample_ids": actual_sample_ids,
            "excluded_sample_ids": sorted(excluded),
            "n_features": int(len(selected)),
            "nnz": int(sparse_counts.nnz),
            "bulk_encoding_mode": encoding.get("bulk_mode", "per_sample_percentile"),
            "pooled_hypo_beta_threshold": hypo_beta_threshold,
            "pooled_meth_beta_threshold": meth_beta_threshold,
            "percentile_per_channel": percentile,
            "minimum_bin_coverage": minimum_coverage,
        },
    )
    print(f"Wrote {len(selected)} features x {n_samples} samples to {output}")


if __name__ == "__main__":
    main()
