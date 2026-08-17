#!/usr/bin/env python3
"""Plot hormone trajectories using full hormone-DMR intervals.

This is a DMR-interval counterpart to the motif-centered 2-kb trajectory plots.
Candidate DMRs are still defined by receptor-motif/hormone-DMR support from
stage 14, but methylation is measured over the hormone DMR itself. Each DMR is
z-scored across bulk samples before averaging within hormone and sample.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import importlib.util
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from lib.config_utils import load_config, require_files, result_path


HORMONE_COLORS = {
    "Testosterone": "#0072B2",
    "DHEA": "#6A3D9A",
    "Cortisol": "#4D4D4D",
    "Estradiol": "#CC79A7",
    "Estrone": "#D55E00",
    "Progesterone": "#009E73",
}


def use_writable_project_paths(config: dict) -> None:
    """Map Compute Canada lustre paths to this session's writable mount."""
    results_dir = str(config["project"]["results_dir"])
    if results_dir.startswith("/lustre07/scratch/"):
        config["project"]["results_dir"] = results_dir.replace(
            "/lustre07/scratch/", "/scratch/", 1
        )
    elif results_dir.startswith("/home/nedae/scratch/"):
        config["project"]["results_dir"] = results_dir.replace(
            "/home/nedae/scratch/", "/scratch/nedae/", 1
        )


def load_stage14_helpers():
    helper_path = Path(__file__).with_name("14_prepare_hormone_motif_validation.py")
    spec = importlib.util.spec_from_file_location("hormone_stage14_helpers", helper_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load helpers from {helper_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def safe_slug(value: str) -> str:
    return "".join(char.lower() if char.isalnum() else "_" for char in value).strip("_")


def gaussian_kernel_curve(age: np.ndarray, value: np.ndarray) -> pd.DataFrame:
    observed = np.isfinite(age) & np.isfinite(value)
    age = age[observed]
    value = value[observed]
    if len(age) < 2:
        return pd.DataFrame({"age": [], "fitted": []})
    grid = np.linspace(float(np.min(age)), float(np.max(age)), 180)
    bandwidth = max((float(np.max(age)) - float(np.min(age))) / 6.0, 1.25)
    fitted = []
    for grid_age in grid:
        weight = np.exp(-0.5 * ((age - grid_age) / bandwidth) ** 2)
        fitted.append(float(np.sum(weight * value) / np.sum(weight)))
    return pd.DataFrame({"age": grid, "fitted": fitted})


def count_headers(path: Path) -> list[str]:
    with path.open() as handle:
        return handle.readline().split()


def aggregate_chromosome(
    chrom: str,
    regions: pd.DataFrame,
    config: dict,
    retained_samples: list[str],
    n_samples: int,
) -> tuple[str, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    cytosines = Path(config["bulk"]["raw_cytosines_dir"]) / f"cytosines-{chrom}.txt.orig"
    total_path = Path(config["bulk"]["raw_coverage_dir"]) / f"counts-total-{chrom}.txt.orig"
    methylated_path = Path(config["bulk"]["raw_methylated_dir"]) / f"counts-meth-{chrom}.txt.orig"
    require_files([cytosines, total_path, methylated_path])

    sub = regions[regions["chrom"] == chrom].sort_values(["start", "end"]).reset_index(drop=True)
    starts = sub["start"].to_numpy(dtype=np.int64)
    ends = sub["end"].to_numpy(dtype=np.int64)
    indices = sub["region_index"].to_numpy(dtype=np.int64)
    total_counts = np.zeros((len(sub), n_samples), dtype=np.int64)
    methylated_counts = np.zeros_like(total_counts)
    cpg_counts = np.zeros(len(sub), dtype=np.int64)
    max_end = int(ends.max())
    next_region = 0
    active: list[int] = []

    total_header = count_headers(total_path)
    methylated_header = count_headers(methylated_path)
    if total_header != methylated_header:
        raise ValueError(f"Methylated and total headers differ for {chrom}")
    selected_columns = [total_header.index(sample) for sample in retained_samples]

    with cytosines.open() as cyt_handle, total_path.open() as total_handle, methylated_path.open() as meth_handle:
        cyt_handle.readline()
        total_handle.readline()
        meth_handle.readline()
        for cyt_line, total_line, meth_line in zip(cyt_handle, total_handle, meth_handle):
            fields = cyt_line.rstrip().split("\t")
            if len(fields) < 5:
                continue
            position = int(fields[1])
            if position >= max_end and next_region == len(starts) and not active:
                break
            while next_region < len(starts) and starts[next_region] <= position:
                active.append(next_region)
                next_region += 1
            active = [index for index in active if ends[index] > position]
            if not active or fields[4] != "CG":
                continue
            total_values = np.fromstring(total_line, sep=" ", dtype=np.int64)[selected_columns]
            methylated_values = np.fromstring(meth_line, sep=" ", dtype=np.int64)[selected_columns]
            for active_index in active:
                total_counts[active_index] += total_values
                methylated_counts[active_index] += methylated_values
                cpg_counts[active_index] += 1
    print(f"Aggregated DMR methylation for {chrom}: {len(sub)} DMRs", flush=True)
    return chrom, indices, total_counts, methylated_counts, cpg_counts


def aggregate_all_chromosomes(
    unique_regions: pd.DataFrame,
    config: dict,
    retained_samples: list[str],
    workers: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    total = np.zeros((len(unique_regions), len(retained_samples)), dtype=np.int64)
    methylated = np.zeros_like(total)
    cpg_count = np.zeros(len(unique_regions), dtype=np.int64)
    futures = {}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for chrom in unique_regions["chrom"].unique():
            futures[
                executor.submit(
                    aggregate_chromosome,
                    chrom,
                    unique_regions,
                    config,
                    retained_samples,
                    len(retained_samples),
                )
            ] = chrom
        for future in as_completed(futures):
            chrom, indices, chrom_total, chrom_methylated, chrom_cpg = future.result()
            total[indices] = chrom_total
            methylated[indices] = chrom_methylated
            cpg_count[indices] = chrom_cpg
            print(f"Collected DMR methylation for {chrom}", flush=True)
    return total, methylated, cpg_count


def build_dmr_sample_values(config: dict, input_dir: Path, output_dir: Path, workers: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    overlaps = pd.read_csv(input_dir / "motif_hormone_dmr_overlaps.tsv", sep="\t")
    required = {"hormone", "receptor", "external_dmr_id", "chrom", "dmr_start", "dmr_end"}
    missing = required.difference(overlaps.columns)
    if missing:
        raise ValueError(f"Missing required DMR-overlap columns: {sorted(missing)}")

    dmrs = (
        overlaps[
            ["hormone", "receptor", "external_dmr_id", "chrom", "dmr_start", "dmr_end"]
        ]
        .drop_duplicates()
        .rename(columns={"external_dmr_id": "dmr_id", "dmr_start": "start", "dmr_end": "end"})
    )
    dmrs["start"] = dmrs["start"].astype(int)
    dmrs["end"] = dmrs["end"].astype(int)
    unique_regions = (
        dmrs[["dmr_id", "chrom", "start", "end"]]
        .drop_duplicates()
        .sort_values(["chrom", "start", "end", "dmr_id"])
        .reset_index(drop=True)
    )
    unique_regions["region_index"] = np.arange(len(unique_regions), dtype=np.int64)

    samples = pd.read_csv(result_path(config, "04_bulk", "encoded", "samples.tsv"), sep="\t", dtype=str)
    retained_samples = samples["sample_id"].tolist()
    total, methylated, cpg_count = aggregate_all_chromosomes(
        unique_regions, config, retained_samples, workers
    )

    metadata = pd.read_csv(config["bulk"]["sample_metadata_csv"], dtype=str).set_index(
        config["bulk"]["sample_id_column"]
    )
    minimum_coverage = int(config["hormone"]["minimum_window_coverage"])
    mapping = dmrs.merge(unique_regions, on=["dmr_id", "chrom", "start", "end"], how="left")
    rows = []
    for dmr in mapping.itertuples(index=False):
        region_index = int(dmr.region_index)
        for sample_index, sample_id in enumerate(retained_samples):
            coverage = int(total[region_index, sample_index])
            methylated_count = int(methylated[region_index, sample_index])
            rows.append(
                {
                    "hormone": dmr.hormone,
                    "receptor": dmr.receptor,
                    "dmr_id": dmr.dmr_id,
                    "chrom": dmr.chrom,
                    "start": int(dmr.start),
                    "end": int(dmr.end),
                    "sample_id": sample_id,
                    "sex": metadata.loc[sample_id, "sex"],
                    "age": float(metadata.loc[sample_id, "age"]),
                    "repository": metadata.loc[sample_id, "repository"],
                    "developmental_stage": metadata.loc[sample_id, "dev_stage"],
                    "cpg_count": int(cpg_count[region_index]),
                    "coverage": coverage,
                    "methylated_count": methylated_count,
                    "methylation": methylated_count / coverage if coverage >= minimum_coverage else np.nan,
                }
            )
    dmr_sample = pd.DataFrame(rows)
    dmr_sample["methylation_z"] = dmr_sample.groupby(["hormone", "dmr_id"], sort=False)[
        "methylation"
    ].transform(lambda values: (values - values.mean()) / values.std(ddof=0) if values.std(ddof=0) > 0 else np.nan)
    dmr_sample.to_csv(output_dir / "hormone_matched_dmr_methylation_by_sample.tsv", sep="\t", index=False)

    unique_hormone_dmrs = dmr_sample.drop_duplicates(["hormone", "dmr_id", "sample_id"])
    counts = (
        dmr_sample.drop_duplicates(["hormone", "dmr_id", "receptor"])
        .groupby("hormone", as_index=False)
        .agg(
            n_candidate_dmrs=("dmr_id", "nunique"),
            receptors=("receptor", lambda values: ", ".join(sorted(set(values)))),
        )
    )
    trajectory = (
        unique_hormone_dmrs.groupby(
            ["hormone", "sample_id", "sex", "age", "repository", "developmental_stage"],
            as_index=False,
        )
        .agg(
            mean_dmr_methylation_z=("methylation_z", "mean"),
            n_dmrs_observed=("methylation_z", lambda values: int(np.isfinite(values).sum())),
        )
        .merge(counts, on="hormone", how="left")
    )
    trajectory.to_csv(
        output_dir / "hormone_general_real_bulk_dmr_trajectory_values.tsv",
        sep="\t",
        index=False,
    )
    return dmr_sample, trajectory


def interval_overlaps(start: int, end: int, intervals: np.ndarray | None) -> bool:
    if intervals is None or not len(intervals):
        return False
    index = int(np.searchsorted(intervals[:, 0], end, side="left")) - 1
    return index >= 0 and int(intervals[index, 1]) > start


def merge_intervals(frame: pd.DataFrame) -> dict[str, np.ndarray]:
    merged = {}
    for chrom, sub in frame.groupby("chrom", sort=False):
        ordered = sub[["start", "end"]].drop_duplicates().sort_values(["start", "end"])
        intervals: list[list[int]] = []
        for start, end in ordered.itertuples(index=False):
            start = int(start)
            end = int(end)
            if not intervals or start > intervals[-1][1]:
                intervals.append([start, end])
            else:
                intervals[-1][1] = max(intervals[-1][1], end)
        merged[str(chrom)] = np.asarray(intervals, dtype=np.int64)
    return merged


def choose_control_region(
    row,
    forbidden: dict[str, np.ndarray],
    reserved: dict[str, list[tuple[int, int]]],
    chrom_lengths: dict[str, int],
    maximum_trials: int,
    rng: np.random.Generator,
) -> dict:
    chrom = str(row.chrom)
    length = int(row.end) - int(row.start)
    chrom_length = int(chrom_lengths[chrom])
    for trial in range(1, maximum_trials + 1):
        start = int(rng.integers(0, chrom_length - length + 1))
        end = start + length
        if interval_overlaps(start, end, forbidden.get(chrom)):
            continue
        if any(other_start < end and other_end > start for other_start, other_end in reserved.get(chrom, [])):
            continue
        return {
            "control_start": start,
            "control_end": end,
            "control_search_trials": trial,
        }
    raise RuntimeError(f"No matched control found for {row.hormone} {row.dmr_id}")


def read_chrom_lengths(fasta_path: Path) -> dict[str, int]:
    lengths = {}
    with Path(str(fasta_path) + ".fai").open() as handle:
        for line in handle:
            chrom, length = line.rstrip().split("\t")[:2]
            lengths[chrom] = int(length)
    return lengths


def build_control_regions(config: dict, input_dir: Path, dmr_sample: pd.DataFrame, output_dir: Path) -> pd.DataFrame:
    control_path = output_dir / "hormone_matched_dmr_control_regions.tsv"
    if control_path.exists():
        return pd.read_csv(control_path, sep="\t")

    candidate_dmrs = (
        dmr_sample.groupby(["hormone", "dmr_id", "chrom", "start", "end"], as_index=False)
        .agg(receptors=("receptor", lambda values: ", ".join(sorted(set(values)))))
        .sort_values(["hormone", "chrom", "start", "end", "dmr_id"])
    )
    top = pd.read_csv(input_dir / "reconstructed_regions_tested.tsv", sep="\t")[
        ["chrom", "start", "end"]
    ]
    external = pd.read_csv(input_dir / "external_significant_hormone_cpgs_long.tsv", sep="\t")[
        ["chr", "dmr_start", "dmr_end"]
    ].rename(columns={"chr": "chrom", "dmr_start": "start", "dmr_end": "end"})
    forbidden = merge_intervals(pd.concat([top, external], ignore_index=True))

    chrom_lengths = read_chrom_lengths(Path(config["hormone"]["genome_fasta"]))
    rng = np.random.default_rng(int(config["hormone"]["control_seed"]) + 101)
    reserved: dict[str, list[tuple[int, int]]] = {}
    rows = []
    for index, row in enumerate(candidate_dmrs.itertuples(index=False), start=1):
        selected = choose_control_region(
            row=row,
            forbidden=forbidden,
            reserved=reserved,
            chrom_lengths=chrom_lengths,
            maximum_trials=int(config["hormone"]["control_search_trials"]),
            rng=rng,
        )
        reserved.setdefault(str(row.chrom), []).append(
            (int(selected["control_start"]), int(selected["control_end"]))
        )
        rows.append(
            {
                "hormone": row.hormone,
                "receptors": row.receptors,
                "dmr_id": row.dmr_id,
                "control_id": f"control_{index:06d}",
                "chrom": row.chrom,
                "dmr_start": int(row.start),
                "dmr_end": int(row.end),
                "start": int(selected["control_start"]),
                "end": int(selected["control_end"]),
                **selected,
            }
        )
        if index % 50 == 0:
            print(f"Selected {index}/{len(candidate_dmrs)} DMR controls", flush=True)

    controls = pd.DataFrame(rows)
    controls.to_csv(control_path, sep="\t", index=False)
    return controls


def build_control_sample_values(
    config: dict,
    input_dir: Path,
    output_dir: Path,
    dmr_sample: pd.DataFrame,
    workers: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    sample_path = output_dir / "hormone_matched_dmr_control_methylation_by_sample.tsv"
    trajectory_path = output_dir / "hormone_general_real_bulk_dmr_control_trajectory_values.tsv"
    if sample_path.exists() and trajectory_path.exists():
        return pd.read_csv(sample_path, sep="\t"), pd.read_csv(trajectory_path, sep="\t")

    controls = build_control_regions(config, input_dir, dmr_sample, output_dir)
    unique_regions = controls[["control_id", "chrom", "start", "end"]].drop_duplicates().reset_index(drop=True)
    unique_regions["region_index"] = np.arange(len(unique_regions), dtype=np.int64)
    samples = pd.read_csv(result_path(config, "04_bulk", "encoded", "samples.tsv"), sep="\t", dtype=str)
    retained_samples = samples["sample_id"].tolist()
    total, methylated, cpg_count = aggregate_all_chromosomes(
        unique_regions, config, retained_samples, workers
    )
    metadata = pd.read_csv(config["bulk"]["sample_metadata_csv"], dtype=str).set_index(
        config["bulk"]["sample_id_column"]
    )
    minimum_coverage = int(config["hormone"]["minimum_window_coverage"])
    mapping = controls.merge(unique_regions, on=["control_id", "chrom", "start", "end"], how="left")
    rows = []
    for control in mapping.itertuples(index=False):
        region_index = int(control.region_index)
        for sample_index, sample_id in enumerate(retained_samples):
            coverage = int(total[region_index, sample_index])
            methylated_count = int(methylated[region_index, sample_index])
            rows.append(
                {
                    "hormone": control.hormone,
                    "receptors": control.receptors,
                    "dmr_id": control.dmr_id,
                    "control_id": control.control_id,
                    "chrom": control.chrom,
                    "start": int(control.start),
                    "end": int(control.end),
                    "sample_id": sample_id,
                    "sex": metadata.loc[sample_id, "sex"],
                    "age": float(metadata.loc[sample_id, "age"]),
                    "repository": metadata.loc[sample_id, "repository"],
                    "developmental_stage": metadata.loc[sample_id, "dev_stage"],
                    "cpg_count": int(cpg_count[region_index]),
                    "coverage": coverage,
                    "methylated_count": methylated_count,
                    "methylation": methylated_count / coverage if coverage >= minimum_coverage else np.nan,
                }
            )
    control_sample = pd.DataFrame(rows)
    control_sample["methylation_z"] = control_sample.groupby(["hormone", "control_id"], sort=False)[
        "methylation"
    ].transform(lambda values: (values - values.mean()) / values.std(ddof=0) if values.std(ddof=0) > 0 else np.nan)
    control_sample.to_csv(sample_path, sep="\t", index=False)

    counts = (
        controls.groupby("hormone", as_index=False)
        .agg(
            n_control_dmrs=("control_id", "nunique"),
            receptors=("receptors", lambda values: ", ".join(sorted(set(values)))),
        )
    )
    trajectory = (
        control_sample.groupby(
            ["hormone", "sample_id", "sex", "age", "repository", "developmental_stage"],
            as_index=False,
        )
        .agg(
            mean_control_methylation_z=("methylation_z", "mean"),
            n_controls_observed=("methylation_z", lambda values: int(np.isfinite(values).sum())),
        )
        .merge(counts, on="hormone", how="left")
    )
    trajectory.to_csv(trajectory_path, sep="\t", index=False)
    return control_sample, trajectory


def plot_hormone_trajectories(
    config: dict,
    trajectory: pd.DataFrame,
    figure_dir: Path,
    control_trajectory: pd.DataFrame | None = None,
) -> None:
    figure_dir.mkdir(parents=True, exist_ok=True)
    hormones = list(config["hormone"]["hormones"])
    for hormone in hormones:
        data = trajectory[trajectory["hormone"] == hormone].copy()
        if data.empty:
            continue
        data["trajectory"] = np.where(data["sex"] == "F", "Female", "Male")
        smooth = []
        for sex_label, sub in data.groupby("trajectory", sort=False):
            curve = gaussian_kernel_curve(
                sub["age"].to_numpy(float),
                sub["mean_dmr_methylation_z"].to_numpy(float),
            )
            curve["trajectory"] = sex_label
            smooth.append(curve)
        smooth_data = pd.concat(smooth, ignore_index=True) if smooth else pd.DataFrame()
        control_smooth = pd.DataFrame()
        if control_trajectory is not None:
            control_data = control_trajectory[control_trajectory["hormone"] == hormone]
            control_smooth = gaussian_kernel_curve(
                control_data["age"].to_numpy(float),
                control_data["mean_control_methylation_z"].to_numpy(float),
            )

        annotation = data[["n_candidate_dmrs", "receptors"]].drop_duplicates().iloc[0]
        fig, ax = plt.subplots(figsize=(8.2, 5.4))
        color = HORMONE_COLORS[hormone]
        female = data[data["sex"] == "F"]
        male = data[data["sex"] == "M"]
        ax.scatter(female["age"], female["mean_dmr_methylation_z"], color=color, marker="o", s=28, alpha=0.52, label="Female")
        ax.scatter(male["age"], male["mean_dmr_methylation_z"], color=color, marker="^", s=34, alpha=0.52, label="Male")
        for sex_label, linestyle in [("Female", "-"), ("Male", (0, (4.0, 3.0)))]:
            sub = smooth_data[smooth_data["trajectory"] == sex_label]
            ax.plot(sub["age"], sub["fitted"], color=color, linewidth=2.1, linestyle=linestyle, label=f"{sex_label} smooth")
        if not control_smooth.empty:
            ax.plot(
                control_smooth["age"],
                control_smooth["fitted"],
                color="#6f767c",
                linewidth=1.8,
                linestyle="-.",
                label="Matched control",
            )
        ax.axhline(0, color="#b8bec3", linewidth=0.8)
        ax.set_xlim(7.5, 22.5)
        ax.set_xlabel("Age (years)")
        ax.set_ylabel("Mean DMR methylation z-score")
        fig.suptitle(
            f"Overall {hormone} motif/DMR candidate trajectory",
            x=0.11,
            y=0.88,
            ha="left",
            fontweight="bold",
            fontsize=13,
        )
        fig.text(
            0.11,
            0.83,
            f"{annotation['receptors']}; {int(annotation['n_candidate_dmrs'])} unique matched DMRs pooled across cell-type annotations",
            ha="left",
            va="top",
            fontsize=9.5,
            color="#3f474d",
        )
        ax.grid(True, color="#e6e9eb", linewidth=0.7)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        handles, labels = ax.get_legend_handles_labels()
        fig.legend(
            handles,
            labels,
            frameon=False,
            loc="upper center",
            bbox_to_anchor=(0.5, 0.99),
            ncol=5,
            fontsize=9,
            handlelength=2.4,
            columnspacing=1.0,
        )
        fig.subplots_adjust(left=0.11, right=0.98, bottom=0.13, top=0.72)
        stem = figure_dir / f"real_bulk_general_dmr_trajectory_{safe_slug(hormone)}"
        fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
        fig.savefig(stem.with_suffix(".png"), dpi=320, bbox_inches="tight", facecolor="white")
        plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--reuse-values", action="store_true")
    parser.add_argument("--build-dmr-controls", action="store_true")
    args = parser.parse_args()
    config, _ = load_config(args.config)
    use_writable_project_paths(config)
    input_dir = result_path(config, "08_hormone_validation")
    output_dir = result_path(config, "08_hormone_validation", "results")
    figure_dir = result_path(config, "figures", "08_hormone_validation")
    require_files([input_dir / "motif_hormone_dmr_overlaps.tsv"])
    output_dir.mkdir(parents=True, exist_ok=True)
    trajectory_path = output_dir / "hormone_general_real_bulk_dmr_trajectory_values.tsv"
    dmr_sample_path = output_dir / "hormone_matched_dmr_methylation_by_sample.tsv"
    if args.reuse_values and trajectory_path.exists() and dmr_sample_path.exists():
        dmr_sample = pd.read_csv(dmr_sample_path, sep="\t")
        trajectory = pd.read_csv(trajectory_path, sep="\t")
    else:
        dmr_sample, trajectory = build_dmr_sample_values(config, input_dir, output_dir, args.workers)
    if args.build_dmr_controls:
        _, control_trajectory = build_control_sample_values(
            config, input_dir, output_dir, dmr_sample, args.workers
        )
    else:
        motif_control_path = output_dir / "hormone_general_real_bulk_trajectory_values.tsv"
        motif_control = pd.read_csv(motif_control_path, sep="\t")
        control_trajectory = motif_control[motif_control["region_class"] == "control"].rename(
            columns={
                "mean_methylation_z": "mean_control_methylation_z",
                "n_windows_observed": "n_controls_observed",
            }
        )
    plot_hormone_trajectories(config, trajectory, figure_dir, control_trajectory)
    print(f"DMR-interval hormone trajectory plots written to {figure_dir}", flush=True)


if __name__ == "__main__":
    main()
