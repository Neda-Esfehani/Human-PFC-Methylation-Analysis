#!/usr/bin/env python3
"""Aggregate raw bulk methylation counts into the model's selected genomic bins."""

from __future__ import annotations

import argparse
import itertools
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))
from config_utils import file_sha256, load_config, require_files, result_path, write_json

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    stream=sys.stdout,
)
LOG = logging.getLogger("prepare_bulk_counts")


def read_header(path: Path) -> list[str]:
    """Read a whitespace-delimited count-matrix header without loading data rows."""
    with path.open() as handle:
        line = handle.readline()
    if not line:
        raise ValueError(f"Empty count file: {path}")
    return line.split()


def load_selected_bins(path: Path) -> tuple[pd.DataFrame, int]:
    bins = pd.read_csv(path, sep="\t")
    required = {"feature_id", "chrom", "start", "end"}
    missing = required.difference(bins.columns)
    if missing:
        raise ValueError(f"Selected-bin table lacks columns: {sorted(missing)}")
    if bins["feature_id"].duplicated().any():
        raise ValueError("Selected-bin feature IDs are not unique")
    widths = bins["end"].astype(int) - bins["start"].astype(int)
    if widths.nunique() != 1 or int(widths.iloc[0]) <= 0:
        raise ValueError("Selected bins do not have one positive, consistent width")
    return bins, int(widths.iloc[0])


def select_samples(
    config: dict, count_header: list[str]
) -> tuple[pd.DataFrame, np.ndarray]:
    bulk = config["bulk"]
    metadata = pd.read_csv(bulk["sample_metadata_csv"], dtype=str)
    id_column = bulk["sample_id_column"]
    if id_column not in metadata:
        raise ValueError(f"Metadata lacks configured sample ID column: {id_column}")
    if metadata[id_column].isna().any() or metadata[id_column].duplicated().any():
        raise ValueError("Bulk metadata sample IDs must be present and unique")

    excluded = {str(value) for value in bulk.get("exclude_sample_ids", [])}
    unknown_exclusions = excluded.difference(metadata[id_column])
    if unknown_exclusions:
        raise ValueError(
            "Excluded sample IDs are absent from metadata: "
            f"{sorted(unknown_exclusions)}"
        )
    retained = metadata.loc[~metadata[id_column].isin(excluded)].copy()
    retained_ids = retained[id_column].tolist()

    expected = int(bulk["expected_samples_after_exclusion"])
    if len(retained_ids) != expected:
        raise ValueError(
            f"Expected {expected} samples after excluding {sorted(excluded)}, "
            f"but metadata produced {len(retained_ids)}"
        )
    if len(count_header) != len(set(count_header)):
        raise ValueError("Raw count-matrix header contains duplicate sample IDs")
    missing = sorted(set(retained_ids).difference(count_header))
    if missing:
        raise ValueError(f"Retained metadata samples are absent from raw counts: {missing}")

    keep_columns = np.array(
        [count_header.index(sample) for sample in retained_ids], dtype=int
    )
    retained = retained.rename(columns={id_column: "sample_id"})
    return retained, keep_columns


def process_chromosome(
    chromosome: str,
    cytosine_path: Path,
    methylated_path: Path,
    coverage_path: Path,
    bin_rows: dict[int, int],
    n_bins: int,
    n_samples: int,
    keep_columns: np.ndarray,
    bin_size: int,
    chunk_size: int,
) -> tuple[np.ndarray, np.ndarray, int, int]:
    """Stream aligned site-level files and sum CpG counts in selected bins."""
    sum_mc = np.zeros((n_bins, n_samples), dtype=np.float64)
    sum_cov = np.zeros_like(sum_mc)
    cytosines = pd.read_csv(
        cytosine_path,
        sep=r"\s+",
        header=0,
        names=["chrom", "position", "end", "strand", "type", "trinucleotide"],
        usecols=["position", "trinucleotide"],
        dtype={"position": np.int64, "trinucleotide": "category"},
        chunksize=chunk_size,
        engine="c",
    )
    methylated = pd.read_csv(
        methylated_path,
        sep=r"\s+",
        header=0,
        dtype=np.int32,
        chunksize=chunk_size,
        engine="c",
    )
    coverage = pd.read_csv(
        coverage_path,
        sep=r"\s+",
        header=0,
        dtype=np.int32,
        chunksize=chunk_size,
        engine="c",
    )

    rows_read = 0
    rows_used = 0
    streams = itertools.zip_longest(cytosines, methylated, coverage)
    for chunk_number, chunks in enumerate(streams, start=1):
        if any(chunk is None for chunk in chunks):
            raise ValueError(f"Input files end at different rows for {chromosome}")
        cyt_chunk, mc_chunk, cov_chunk = chunks
        if not (len(cyt_chunk) == len(mc_chunk) == len(cov_chunk)):
            raise ValueError(f"Chunk {chunk_number} row counts differ for {chromosome}")
        rows_read += len(cyt_chunk)

        cpg = (
            cyt_chunk["trinucleotide"]
            .astype(str)
            .str.contains("CG", na=False)
            .to_numpy()
        )
        if not cpg.any():
            continue
        positions = cyt_chunk.loc[cpg, "position"].to_numpy(dtype=np.int64)
        mc = mc_chunk.loc[cpg].to_numpy()[:, keep_columns].astype(np.int64, copy=False)
        cov = cov_chunk.loc[cpg].to_numpy()[:, keep_columns].astype(np.int64, copy=False)
        if (mc < 0).any() or (cov < 0).any() or (mc > cov).any():
            raise ValueError(
                f"Invalid methylated/coverage counts in {chromosome}, "
                f"chunk {chunk_number}"
            )

        starts = (positions // bin_size) * bin_size
        row_indices = np.fromiter(
            (bin_rows.get(int(start), -1) for start in starts),
            dtype=np.int64,
            count=len(starts),
        )
        selected = row_indices >= 0
        if selected.any():
            np.add.at(sum_mc, row_indices[selected], mc[selected])
            np.add.at(sum_cov, row_indices[selected], cov[selected])
            rows_used += int(selected.sum())

    return sum_mc, sum_cov, rows_read, rows_used


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument(
        "--chromosomes",
        help="Optional comma-separated subset; default is chr1-chr22, chrX, chrY minus exclusions",
    )
    parser.add_argument(
        "--validate-only",
        action="store_true",
        help="Validate samples, headers, and selected bins without reading data rows",
    )
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    bulk = config["bulk"]

    selected_path = Path(bulk["source_feature_alignment_tsv"])
    metadata_path = Path(bulk["sample_metadata_csv"])
    cytosine_dir = Path(bulk["raw_cytosines_dir"])
    methylated_dir = Path(bulk["raw_methylated_dir"])
    coverage_dir = Path(bulk["raw_coverage_dir"])
    require_files([selected_path, metadata_path])

    bins, bin_size = load_selected_bins(selected_path)
    all_chromosomes = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    chromosomes = args.chromosomes.split(",") if args.chromosomes else all_chromosomes
    excluded_chromosomes = set(bulk.get("exclude_chromosomes", []))
    chromosomes = [chrom for chrom in chromosomes if chrom not in excluded_chromosomes]
    if not chromosomes:
        raise ValueError("No chromosomes remain after applying exclusions")

    paths: dict[str, tuple[Path, Path, Path]] = {}
    for chrom in chromosomes:
        paths[chrom] = (
            cytosine_dir / f"cytosines-{chrom}.txt.orig",
            methylated_dir / f"counts-meth-{chrom}.txt.orig",
            coverage_dir / f"counts-total-{chrom}.txt.orig",
        )
        require_files(list(paths[chrom]))

    first_header = read_header(paths[chromosomes[0]][1])
    retained_metadata, keep_columns = select_samples(config, first_header)
    retained_ids = retained_metadata["sample_id"].tolist()
    for chrom in chromosomes:
        mc_header = read_header(paths[chrom][1])
        cov_header = read_header(paths[chrom][2])
        if mc_header != first_header or cov_header != first_header:
            raise ValueError(f"Raw sample header/order mismatch on {chrom}")

    if args.validate_only:
        print(
            f"Validation passed: {len(retained_ids)} retained samples, "
            f"{len(bins)} selected bins, {len(chromosomes)} chromosomes"
        )
        print("Retained samples: " + ", ".join(retained_ids))
        return

    output = result_path(config, "04_bulk", "raw_cache")
    per_chromosome = output / "per_chromosome"
    per_chromosome.mkdir(parents=True, exist_ok=True)
    contract = {
        "selected_bins_sha256": file_sha256(selected_path),
        "sample_metadata_sha256": file_sha256(metadata_path),
        "sample_ids": retained_ids,
        "excluded_sample_ids": [str(value) for value in bulk.get("exclude_sample_ids", [])],
        "chromosomes": chromosomes,
        "n_bins": int(len(bins)),
        "bin_size": bin_size,
    }
    contract_path = output / "cache_contract.json"
    if contract_path.exists():
        existing = json.loads(contract_path.read_text())
        if existing != contract:
            raise ValueError(
                f"Existing cache contract differs from this run. Remove or relocate {output} first."
            )
    else:
        existing_caches = list(per_chromosome.glob("*.npz"))
        if existing_caches:
            raise ValueError("Per-chromosome caches exist without a cache contract")
        write_json(contract_path, contract)

    n_bins = len(bins)
    n_samples = len(retained_ids)
    chromosome_lookup = {
        chrom: {
            int(bins.at[index, "start"]): int(index)
            for index in bins.index[bins["chrom"].astype(str) == chrom]
        }
        for chrom in chromosomes
    }
    total_mc = np.zeros((n_bins, n_samples), dtype=np.float64)
    total_cov = np.zeros_like(total_mc)
    chromosome_stats: list[dict[str, int | str]] = []
    chunk_size = int(bulk.get("chunk_size", 1_000_000))

    LOG.info("Retaining %d samples: %s", n_samples, ", ".join(retained_ids))
    LOG.info("Aggregating %d selected %d-bp bins", n_bins, bin_size)
    for chrom in chromosomes:
        cache_path = per_chromosome / f"{chrom}.npz"
        if cache_path.exists():
            LOG.info("%s: loading completed cache", chrom)
            cached = np.load(cache_path)
            sum_mc, sum_cov = cached["sum_mc"], cached["sum_cov"]
            if sum_mc.shape != (n_bins, n_samples) or sum_cov.shape != sum_mc.shape:
                raise ValueError(f"Invalid cached array shape for {chrom}: {sum_mc.shape}")
            rows_read = int(cached["rows_read"])
            rows_used = int(cached["rows_used"])
        else:
            LOG.info("%s: streaming raw site counts", chrom)
            sum_mc, sum_cov, rows_read, rows_used = process_chromosome(
                chrom,
                *paths[chrom],
                chromosome_lookup[chrom],
                n_bins,
                n_samples,
                keep_columns,
                bin_size,
                chunk_size,
            )
            np.savez_compressed(
                cache_path,
                sum_mc=sum_mc,
                sum_cov=sum_cov,
                rows_read=np.int64(rows_read),
                rows_used=np.int64(rows_used),
            )
        total_mc += sum_mc
        total_cov += sum_cov
        chromosome_stats.append(
            {
                "chromosome": chrom,
                "rows_read": rows_read,
                "selected_cpg_rows": rows_used,
                "bins_with_coverage": int((sum_cov.sum(axis=1) > 0).sum()),
            }
        )
        LOG.info("%s: used %d CpG rows", chrom, rows_used)

    minimum_coverage = int(bulk["minimum_bin_coverage"])
    sample_table = retained_metadata.copy()
    sample_table["total_methylated_counts"] = total_mc.sum(axis=0)
    sample_table["total_coverage_counts"] = total_cov.sum(axis=0)
    sample_table["n_bins_observed"] = (total_cov >= minimum_coverage).sum(axis=0)
    sample_table.to_csv(output / "bulk_samples.tsv", sep="\t", index=False)
    inclusion_table = pd.read_csv(metadata_path, dtype=str)
    inclusion_table["included"] = ~inclusion_table[bulk["sample_id_column"]].isin(
        contract["excluded_sample_ids"]
    )
    inclusion_table["exclusion_reason"] = np.where(
        inclusion_table["included"],
        "",
        "Prespecified sample exclusion",
    )
    inclusion_table.to_csv(output / "sample_inclusion.tsv", sep="\t", index=False)
    pd.DataFrame(chromosome_stats).to_csv(
        output / "chromosome_extraction_summary.tsv", sep="\t", index=False
    )
    write_json(
        output / "summary.json",
        {
            "config": str(config_path),
            "n_metadata_samples": int(len(inclusion_table)),
            "n_samples": n_samples,
            "sample_ids": retained_ids,
            "excluded_sample_ids": contract["excluded_sample_ids"],
            "n_selected_bins": n_bins,
            "bin_size_bp": bin_size,
            "chromosomes": chromosomes,
            "context_filter": "trinucleotide contains CG",
            "minimum_bin_coverage": minimum_coverage,
            "cache_contract": str(contract_path),
        },
    )
    LOG.info("Finished raw bulk cache with %d samples in %s", n_samples, output)


if __name__ == "__main__":
    main()
