"""MCDS readers shared by reference extraction and held-out validation export."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr


def open_mcds(path: str | Path) -> xr.Dataset:
    """Open standard and h5netcdf/phony-dimension MCDS files."""
    try:
        dataset = xr.open_dataset(path, engine="h5netcdf", phony_dims="sort")
    except (TypeError, ValueError):
        dataset = xr.open_dataset(path)

    for axis in ("cell", "mc_type", "count_type", "chrom100k", "gene"):
        if axis in dataset.data_vars and axis not in dataset.coords:
            dataset = dataset.set_coords(axis)
        if axis in dataset.coords and axis not in dataset.dims:
            coordinate = dataset[axis]
            if coordinate.ndim == 1 and coordinate.dims[0] != axis:
                dataset = dataset.swap_dims({coordinate.dims[0]: axis})
    return dataset


def _resolve_count_axes(data_array: xr.DataArray, n_count_types: int) -> tuple[int, int]:
    methylation_axis = None
    count_axis = None
    for index, dimension in enumerate(data_array.dims):
        if dimension == "mc_type":
            methylation_axis = index
        elif dimension == "count_type":
            count_axis = index
    if methylation_axis is None or count_axis is None:
        matches = [i for i, size in enumerate(data_array.shape) if size == n_count_types]
        if len(matches) != 2:
            raise RuntimeError(f"Cannot resolve mc_type/count_type axes: {data_array.shape}")
        methylation_axis, count_axis = matches
    return methylation_axis, count_axis


def read_counts(
    dataset: xr.Dataset, feature_set: str, methylation_context: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray, pd.DataFrame]:
    """Return methylated counts, coverage, cell IDs, and genomic feature metadata."""
    array_name = {"chrom100k": "chrom100k_da", "gene": "gene_da"}[feature_set]
    if array_name not in dataset:
        raise KeyError(f"MCDS does not contain {array_name}")

    data_array = dataset[array_name]
    contexts = np.asarray(dataset["mc_type"].values).astype(str)
    count_types = np.asarray(dataset["count_type"].values).astype(str)
    if methylation_context not in contexts:
        raise ValueError(
            f"Context {methylation_context} is absent; available: {contexts.tolist()}"
        )
    if not {"mc", "cov"}.issubset(set(count_types)):
        raise ValueError("count_type must contain both 'mc' and 'cov'")

    mc_axis, count_axis = _resolve_count_axes(data_array, len(contexts))
    sliced = np.take(
        data_array.values, int(np.where(contexts == methylation_context)[0][0]),
        axis=mc_axis,
    )
    adjusted_count_axis = count_axis - 1 if count_axis > mc_axis else count_axis
    methylated = np.take(
        sliced, int(np.where(count_types == "mc")[0][0]), axis=adjusted_count_axis
    )
    coverage = np.take(
        sliced, int(np.where(count_types == "cov")[0][0]), axis=adjusted_count_axis
    )
    if np.any(methylated > coverage):
        raise RuntimeError("MCDS axis check failed: methylated counts exceed coverage")

    if feature_set == "chrom100k" and "chrom100k_chrom" in dataset:
        chromosome = dataset["chrom100k_chrom"].values.astype(str)
        start = dataset["chrom100k_bin_start"].values.astype(np.int64)
        end = dataset["chrom100k_bin_end"].values.astype(np.int64)
        feature_id = [f"{chrom}:{left}-{right}" for chrom, left, right in zip(
            chromosome, start, end
        )]
    elif feature_set == "gene" and "gene_chrom" in dataset:
        chromosome = dataset["gene_chrom"].values.astype(str)
        start = dataset["gene_start"].values.astype(np.int64)
        end = dataset["gene_end"].values.astype(np.int64)
        feature_id = dataset["gene"].values.astype(str)
    else:
        coordinate = dataset[feature_set].values.astype(str)
        chromosome = np.repeat(pd.NA, len(coordinate))
        start = np.repeat(pd.NA, len(coordinate))
        end = np.repeat(pd.NA, len(coordinate))
        feature_id = coordinate

    features = pd.DataFrame(
        {"feature_id": feature_id, "chrom": chromosome, "start": start, "end": end}
    )
    return (
        methylated.astype(np.int32, copy=False),
        coverage.astype(np.int32, copy=False),
        dataset["cell"].values.astype(str),
        features,
    )

