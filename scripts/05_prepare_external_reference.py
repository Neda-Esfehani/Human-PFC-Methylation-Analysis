#!/usr/bin/env python3
"""Align and encode an external single-cell MCDS to the trained GTM features."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import xarray as xr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))
from config_utils import file_sha256, load_config, require_files, result_path, write_json


def map_major_type(label: str) -> str | None:
    """Map external fine labels to the five GTM major classes."""
    if label.startswith("Exc_"):
        return "Exc"
    if label.startswith("Inh_"):
        return "Inh"
    if label.startswith("NonN_Astro_"):
        return "Astro"
    if label.startswith("NonN_Oligo_"):
        return "Oligo"
    if label.startswith("NonN_Micro-Endo_"):
        return "Micro"
    return None


def normalize_external_label_id(
    cell_id: str, donor_by_age_token: dict[str, str]
) -> str:
    """Resolve documented donor-token/library differences in the GEO MCDS IDs."""
    normalized = cell_id
    for age_token, donor_id in donor_by_age_token.items():
        if f"_hs_{age_token}_" in normalized and "NDARK" in normalized:
            normalized = re.sub(r"NDARK[A-Z0-9]+", donor_id, normalized)
            break
    normalized = re.sub(r"_(FC(?:L|U)\d+)_NA_", r"_\1_", normalized)
    return normalized


def donor_from_cell_id(cell_id: str) -> str:
    match = re.search(r"UMB\d+|NDARK[A-Z0-9]+", cell_id)
    return match.group(0) if match else "unparsed"


def genomic_bins(dataset: xr.Dataset) -> pd.DataFrame:
    """Read explicit 100-kb coordinates or derive them from standard bin IDs."""
    if "chrom100k_chrom" in dataset:
        return pd.DataFrame(
            {
                "chrom": dataset["chrom100k_chrom"].values.astype(str),
                "start": dataset["chrom100k_bin_start"].values.astype(np.int64),
                "end": dataset["chrom100k_bin_end"].values.astype(np.int64),
            }
        )
    identifiers = pd.Series(dataset["chrom100k"].values.astype(str))
    parsed = identifiers.str.extract(r"^(chr[^_]+)_100k_(\d+)$")
    if parsed.isna().any().any():
        raise ValueError("Cannot derive genomic coordinates from chrom100k identifiers")
    bin_number = parsed[1].astype(np.int64)
    return pd.DataFrame(
        {
            "chrom": parsed[0],
            "start": (bin_number - 1) * 100000,
            "end": bin_number * 100000,
        }
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    settings = config["external_validation"]
    reference_dir = result_path(config, "01_reference", "selected")
    output = result_path(config, "03_external_validation", "prepared")
    output.mkdir(parents=True, exist_ok=True)
    require_files(
        [
            settings["mcds_file"],
            settings["cell_labels_csv"],
            reference_dir / "features.tsv",
            reference_dir / "cells.tsv",
        ]
    )

    model_features = pd.read_csv(reference_dir / "features.tsv", sep="\t")
    model_features["genomic_bin"] = model_features["feature_id"].str.replace(
        r"__(hypo|meth)$", "", regex=True
    )
    model_features["channel"] = model_features["feature_id"].str.extract(
        r"__(hypo|meth)$"
    )[0]
    unique_bins = model_features[
        ["genomic_bin", "chrom", "start", "end"]
    ].drop_duplicates("genomic_bin").reset_index(drop=True)

    dataset = xr.open_dataset(
        settings["mcds_file"], engine="h5netcdf", phony_dims="sort"
    )
    external_cell_ids = dataset["cell"].values.astype(str)
    contexts = dataset["mc_type"].values.astype(str)
    count_types = dataset["count_type"].values.astype(str)
    requested_context = settings["methylation_context"]
    context_aliases = {"HCGN": "CGN", "HCHN": "CHN"}
    context = requested_context
    if context not in contexts and context_aliases.get(context) in contexts:
        context = context_aliases[context]
    if context not in contexts:
        raise ValueError(f"{context} absent from external MCDS: {contexts.tolist()}")
    if not {"mc", "cov"}.issubset(count_types):
        raise ValueError("External MCDS count_type must include mc and cov")

    external_bins = genomic_bins(dataset)
    external_bins["genomic_bin"] = (
        external_bins["chrom"]
        + ":"
        + external_bins["start"].astype(str)
        + "-"
        + external_bins["end"].astype(str)
    )
    external_bin_index = pd.Series(
        np.arange(len(external_bins)), index=external_bins["genomic_bin"]
    )
    selected_positions = unique_bins["genomic_bin"].map(external_bin_index)
    if selected_positions.isna().any():
        missing = unique_bins.loc[selected_positions.isna(), "genomic_bin"]
        raise ValueError(
            f"{len(missing)} trained bins are absent from the external MCDS; "
            f"first: {missing.head().tolist()}"
        )

    data_array = dataset["chrom100k_da"]
    selected = data_array.isel(
        chrom100k=selected_positions.astype(int).to_numpy(),
        mc_type=int(np.where(contexts == context)[0][0]),
    ).values
    methylated = selected[
        ..., int(np.where(count_types == "mc")[0][0])
    ].astype(np.int32, copy=False)
    coverage = selected[
        ..., int(np.where(count_types == "cov")[0][0])
    ].astype(np.int32, copy=False)
    invalid_count = methylated > coverage
    n_invalid_excluded_chromosome_entries = 0
    if np.any(invalid_count):
        excluded_chromosomes = set(config["bulk"]["exclude_chromosomes"])
        invalid_retained = invalid_count & ~unique_bins["chrom"].isin(
            excluded_chromosomes
        ).to_numpy()[None, :]
        if np.any(invalid_retained):
            raise RuntimeError(
                "External MCDS contains methylated counts above coverage "
                "on retained chromosomes"
            )
        n_invalid_excluded_chromosome_entries = int(invalid_count.sum())
        methylated = methylated.copy()
        coverage = coverage.copy()
        methylated[invalid_count] = 0
        coverage[invalid_count] = 0

    labels = pd.read_csv(settings["cell_labels_csv"]).drop_duplicates(
        settings["cell_id_column"]
    )
    donor_by_age_token = {
        str(age): str(donor)
        for age, donor in settings.get("donor_by_age_token", {}).items()
    }
    label_map = labels.set_index(settings["cell_id_column"])[
        settings["cell_type_column"]
    ]
    cells = pd.DataFrame({"cell_id": external_cell_ids})
    cells["label_cell_id"] = cells["cell_id"].map(
        lambda cell_id: normalize_external_label_id(cell_id, donor_by_age_token)
    )
    cells["donor_id"] = cells["label_cell_id"].map(donor_from_cell_id)
    cells["fine_cell_type"] = cells["label_cell_id"].map(label_map)
    cells["cell_type"] = cells["fine_cell_type"].astype(str).map(map_major_type)
    excluded_labels = set(settings["exclude_labels"])
    keep = cells["cell_type"].notna() & ~cells["fine_cell_type"].isin(excluded_labels)
    excluded_cells = cells.loc[~keep].copy()
    cells = cells.loc[keep].reset_index(drop=True)
    methylated = methylated[np.flatnonzero(keep), :]
    coverage = coverage[np.flatnonzero(keep), :]

    training_dataset = xr.open_dataset(
        config["reference"]["mcds_file"],
        engine="h5netcdf",
        phony_dims="sort",
    )
    training_cell_ids = set(training_dataset["cell"].values.astype(str))
    overlap_ids = sorted(training_cell_ids & set(external_cell_ids))
    if overlap_ids:
        raise ValueError(
            f"External validation is not independent: {len(overlap_ids)} cell IDs overlap"
        )
    training_donors = {
        donor_from_cell_id(cell_id) for cell_id in training_cell_ids
    } - {"unparsed"}
    external_donors = set(cells["donor_id"]) - {"unparsed"}
    donor_overlap = sorted(training_donors & external_donors)
    if donor_overlap:
        raise ValueError(
            "External validation is not donor-independent: "
            + ", ".join(donor_overlap)
        )
    training_bins = genomic_bins(training_dataset)
    training_bin_ids = {
        f"{chrom}:{start}-{end}"
        for chrom, start, end in zip(
            training_bins["chrom"],
            training_bins["start"],
            training_bins["end"],
        )
    }
    full_common_bins = training_bin_ids & set(external_bins["genomic_bin"])

    minimum_coverage = int(settings["minimum_cell_bin_coverage"])
    valid = coverage >= minimum_coverage
    with np.errstate(divide="ignore", invalid="ignore"):
        fraction = np.where(valid, methylated / np.maximum(coverage, 1), np.nan)
    model_bin_index = pd.Series(
        np.arange(len(unique_bins)), index=unique_bins["genomic_bin"]
    )
    feature_to_bin = (
        model_features["genomic_bin"].map(model_bin_index).astype(int).to_numpy()
    )
    feature_fraction = fraction[:, feature_to_bin]
    feature_valid = valid[:, feature_to_bin]
    channels = model_features["channel"].to_numpy()
    threshold = float(config["reference"]["binary_threshold"])
    encoded = np.where(
        channels == "hypo",
        feature_valid & (feature_fraction < threshold),
        feature_valid & (feature_fraction > 1 - threshold),
    ).astype(np.int32)

    encoded_sparse = sp.csc_matrix(encoded.T)
    raw_mc = sp.csc_matrix(methylated.T)
    raw_cov = sp.csc_matrix(coverage.T)
    sp.save_npz(output / "encoded_counts.npz", encoded_sparse)
    sp.save_npz(output / "raw_mc.npz", raw_mc)
    sp.save_npz(output / "raw_cov.npz", raw_cov)
    cells.to_csv(output / "cells.tsv", sep="\t", index=False)
    excluded_cells.to_csv(output / "excluded_cells.tsv", sep="\t", index=False)
    model_features.to_csv(output / "features.tsv", sep="\t", index=False)
    unique_bins.to_csv(output / "raw_features.tsv", sep="\t", index=False)
    pd.DataFrame({"cell_id": overlap_ids}).to_csv(
        output / "training_external_cell_overlap.tsv", sep="\t", index=False
    )
    pd.DataFrame({"donor_id": donor_overlap}).to_csv(
        output / "training_external_donor_overlap.tsv", sep="\t", index=False
    )

    write_json(
        output / "summary.json",
        {
            "config": str(config_path),
            "external_mcds": str(Path(settings["mcds_file"]).resolve()),
            "external_labels": str(Path(settings["cell_labels_csv"]).resolve()),
            "labels_sha256": file_sha256(settings["cell_labels_csv"]),
            "n_external_cells_raw": int(len(external_cell_ids)),
            "n_external_cells_retained": int(len(cells)),
            "n_external_cells_excluded": int((~keep).sum()),
            "n_training_cells_raw": int(len(training_cell_ids)),
            "n_training_external_cell_overlap": int(len(overlap_ids)),
            "training_donors": sorted(training_donors),
            "external_donors": sorted(external_donors),
            "n_training_external_donor_overlap": int(len(donor_overlap)),
            "n_normalized_external_cell_ids": int(
                (pd.Series(external_cell_ids) !=
                 pd.Series(external_cell_ids).map(
                     lambda cell_id: normalize_external_label_id(
                         cell_id, donor_by_age_token
                     )
                 )).sum()
            ),
            "donor_by_age_token": donor_by_age_token,
            "cells_per_type": cells["cell_type"].value_counts().to_dict(),
            "cells_per_donor": cells["donor_id"].value_counts().to_dict(),
            "fine_labels_per_type": cells.groupby("cell_type")[
                "fine_cell_type"
            ].nunique().to_dict(),
            "n_model_features": int(encoded_sparse.shape[0]),
            "n_aligned_genomic_bins": int(raw_mc.shape[0]),
            "n_common_100kb_bins_full_mcds": int(len(full_common_bins)),
            "encoded_nnz": int(encoded_sparse.nnz),
            "n_masked_invalid_entries_on_excluded_chromosomes": (
                n_invalid_excluded_chromosome_entries
            ),
            "requested_methylation_context": requested_context,
            "external_methylation_context": context,
            "micro_label_caveat": (
                "External NonN_Micro-Endo_TYROBP combines microglial and "
                "endothelial cells and is mapped to the model Micro class."
            ),
        },
    )
    print(
        f"Prepared {encoded_sparse.shape[1]} independent external cells across "
        f"{encoded_sparse.shape[0]} trained features in {output}"
    )


if __name__ == "__main__":
    main()
