#!/usr/bin/env python3
"""Recover direct bulk CpG methylation for top reconstructed developmental bins."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from lib.config_utils import file_sha256, load_config, require_files, result_path, write_json


def join_unique(values: pd.Series) -> str:
    return ",".join(sorted({str(value) for value in values if pd.notna(value)}))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    settings = config["direct_bulk_validation"]

    trajectory_dir = result_path(config, "06_reconstructed_trajectories")
    cache_dir = result_path(config, "04_bulk", "raw_cache")
    output_dir = result_path(config, "07_direct_bulk_validation")
    output_dir.mkdir(parents=True, exist_ok=True)

    top_path = trajectory_dir / "top_reconstructed_age_features.tsv"
    selected_bin_path = Path(config["bulk"]["source_feature_alignment_tsv"])
    sample_path = cache_dir / "bulk_samples.tsv"
    contract_path = cache_dir / "cache_contract.json"
    require_files([top_path, selected_bin_path, sample_path, contract_path])

    top = pd.read_csv(top_path, sep="\t")
    top = top[
        top["rank_within_cell_type"]
        <= int(settings["top_features_per_cell_type"])
    ].copy()
    if len(top) != int(settings["top_features_per_cell_type"]) * top["cell_type"].nunique():
        raise ValueError("The expected number of top reconstructed features is not available")
    if not top["feature_space"].eq("exact_channel_features").all():
        raise ValueError("Direct-bulk validation requires exact channel features")
    if not top["channel"].isin(["meth", "hypo"]).all():
        raise ValueError("Every top feature must retain a meth or hypo channel")

    source_columns = [
        "cell_type", "feature_id", "genomic_bin", "chrom", "start", "end",
        "channel", "rank_within_cell_type", "estimate",
        "methylation_direction_estimate", "methylation_direction", "p_value",
        "fdr_cell_type", "fdr_global",
    ]
    source_hits = top[source_columns].sort_values(
        ["cell_type", "rank_within_cell_type"]
    )
    source_hits.to_csv(output_dir / "source_reconstructed_hits.tsv", sep="\t", index=False)

    annotations = (
        source_hits.groupby(["genomic_bin", "chrom", "start", "end"], as_index=False)
        .agg(
            source_cell_types=("cell_type", join_unique),
            source_channels=("channel", join_unique),
            n_source_hits=("feature_id", "size"),
            best_reconstructed_p=("p_value", "min"),
            best_reconstructed_fdr=("fdr_cell_type", "min"),
        )
        .sort_values(["chrom", "start"])
        .reset_index(drop=True)
    )

    selected_bins = pd.read_csv(selected_bin_path, sep="\t")
    if selected_bins["feature_id"].duplicated().any():
        raise ValueError("Bulk-cache source feature IDs are not unique")
    selected_bins["cache_row"] = np.arange(len(selected_bins), dtype=np.int64)
    lookup = selected_bins.set_index("feature_id")
    missing = sorted(set(annotations["genomic_bin"]).difference(lookup.index))
    if missing:
        raise ValueError(f"Top reconstructed bins are absent from the raw bulk cache: {missing[:5]}")
    annotations["cache_row"] = annotations["genomic_bin"].map(lookup["cache_row"]).astype(int)

    contract = json.loads(contract_path.read_text())
    if contract["selected_bins_sha256"] != file_sha256(selected_bin_path):
        raise ValueError("Raw bulk cache does not match the configured selected-bin table")
    samples = pd.read_csv(sample_path, sep="\t", dtype={"sample_id": str})
    retained_ids = samples["sample_id"].tolist()
    if retained_ids != contract["sample_ids"]:
        raise ValueError("Raw-cache sample table and cache contract disagree")
    expected = int(config["bulk"]["expected_samples_after_exclusion"])
    if len(retained_ids) != expected:
        raise ValueError(f"Expected {expected} direct-bulk samples, found {len(retained_ids)}")

    methylated = np.zeros((len(annotations), expected), dtype=np.float64)
    coverage = np.zeros_like(methylated)
    for chrom, chromosome_regions in annotations.groupby("chrom", sort=False):
        cache_path = cache_dir / "per_chromosome" / f"{chrom}.npz"
        require_files([cache_path])
        cache = np.load(cache_path)
        output_rows = chromosome_regions.index.to_numpy(dtype=np.int64)
        cache_rows = chromosome_regions["cache_row"].to_numpy(dtype=np.int64)
        methylated[output_rows] = cache["sum_mc"][cache_rows]
        coverage[output_rows] = cache["sum_cov"][cache_rows]

    rows: list[dict] = []
    metadata_columns = [
        "sample_id", "age", "sex", "repository", "dev_stage"
    ]
    if set(metadata_columns).difference(samples.columns):
        raise ValueError("Raw-cache sample table lacks developmental metadata")
    metadata = samples[metadata_columns].set_index("sample_id")
    for region_index, region in annotations.iterrows():
        for sample_index, sample_id in enumerate(retained_ids):
            total = float(coverage[region_index, sample_index])
            meth = float(methylated[region_index, sample_index])
            sample = metadata.loc[sample_id]
            rows.append({
                "genomic_bin": region["genomic_bin"],
                "chrom": region["chrom"],
                "start": int(region["start"]),
                "end": int(region["end"]),
                "sample_id": sample_id,
                "age": float(sample["age"]),
                "sex": sample["sex"],
                "repository": sample["repository"],
                "developmental_stage": sample["dev_stage"],
                "methylated_count": int(meth),
                "coverage": int(total),
                "bulk_methylation": meth / total if total > 0 else np.nan,
            })
    values = pd.DataFrame(rows)
    values.to_csv(output_dir / "direct_bulk_methylation_by_sample.tsv", sep="\t", index=False)

    minimum_coverage = int(settings["minimum_region_coverage"])
    coverage_summary = (
        values.groupby("genomic_bin", as_index=False)
        .agg(
            n_samples_observed=("bulk_methylation", "count"),
            minimum_coverage=("coverage", "min"),
            median_coverage=("coverage", "median"),
        )
    )
    coverage_summary["coverage_pass"] = (
        coverage_summary["n_samples_observed"].eq(expected)
        & coverage_summary["minimum_coverage"].ge(minimum_coverage)
    )
    annotations = annotations.drop(columns="cache_row").merge(
        coverage_summary, on="genomic_bin", how="left", validate="one_to_one"
    )
    annotations.to_csv(output_dir / "candidate_region_annotations.tsv", sep="\t", index=False)
    coverage_summary.to_csv(output_dir / "candidate_region_coverage.tsv", sep="\t", index=False)

    write_json(output_dir / "extraction_summary.json", {
        "config": str(config_path),
        "feature_space": "exact_channel_features",
        "selection_model": "reconstructed channel score ~ centered age + sex",
        "n_source_hits": int(len(source_hits)),
        "n_unique_genomic_bins": int(len(annotations)),
        "n_coverage_qualified_bins": int(coverage_summary["coverage_pass"].sum()),
        "n_bulk_samples": expected,
        "excluded_sample_ids": config["bulk"]["exclude_sample_ids"],
        "minimum_region_coverage": minimum_coverage,
        "context_filter": "CpG counts inherited from the validated raw bulk cache",
    })
    print(f"Prepared {len(annotations)} direct-bulk candidate regions in {output_dir}")


if __name__ == "__main__":
    main()
