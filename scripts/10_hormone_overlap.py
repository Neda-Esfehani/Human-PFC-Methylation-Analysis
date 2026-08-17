#!/usr/bin/env python3
"""Map reconstructed features and MDD hits to external hormone annotations."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))
from config_utils import load_config, require_files, result_path, write_json


def verify_genome_builds(config: dict) -> None:
    reference_build = str(config["reference"]["genome_build"])
    hormone = config["hormone"]
    external_build = str(hormone["external_cpg_genome_build"])
    peak_build = str(hormone["receptor_peak_genome_build"])
    builds = [reference_build, external_build, peak_build]
    unverified = any(build.upper() in {"", "UNKNOWN", "UNVERIFIED", "NONE"} for build in builds)
    mismatch = len(set(builds)) != 1
    if (unverified or mismatch) and not hormone["allow_unverified_genome_builds"]:
        raise ValueError(
            "Hormone overlap stopped because genome builds are unverified or differ: "
            f"reference={reference_build}, external CpGs={external_build}, "
            f"receptor peaks={peak_build}. Verify these resources and update config/pipeline.yaml."
        )


def read_external_cpgs(path: Path, source_sex: str, hormones: list[str]) -> pd.DataFrame:
    frame = pd.read_csv(path, low_memory=False)
    dmr_column = "DMR_ID" if "DMR_ID" in frame else "DM_ID"
    required = {"chr", "position", dmr_column}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"{path} is missing columns: {sorted(missing)}")
    tables = []
    for hormone in hormones:
        p_column = f"{hormone}_p"
        beta_column = f"{hormone}_beta"
        if p_column not in frame:
            continue
        significant = frame[p_column].astype(str).str.lower().eq("significant")
        columns = ["chr", "position", dmr_column, p_column]
        if beta_column in frame:
            columns.append(beta_column)
        subset = frame.loc[significant, columns].copy()
        subset = subset.rename(
            columns={
                dmr_column: "dmr_id",
                p_column: "source_significance",
                beta_column: "source_beta",
            }
        )
        if "source_beta" not in subset:
            subset["source_beta"] = pd.NA
        subset["hormone"] = hormone
        subset["source_sex"] = source_sex
        tables.append(subset)
    if not tables:
        return pd.DataFrame(
            columns=[
                "chr", "position", "dmr_id", "source_significance",
                "source_beta", "hormone", "source_sex",
            ]
        )
    output = pd.concat(tables, ignore_index=True)
    output["chr"] = output["chr"].astype(str)
    output["position"] = pd.to_numeric(output["position"], errors="coerce")
    return output.dropna(subset=["position"]).assign(
        position=lambda table: table["position"].astype(int)
    )


def overlap_regions(
    regions: pd.DataFrame, cpgs: pd.DataFrame, identifier_columns: list[str]
) -> pd.DataFrame:
    chromosome_groups = {chrom: group for chrom, group in cpgs.groupby("chr")}
    overlaps = []
    for region in regions.itertuples(index=False):
        candidates = chromosome_groups.get(str(region.chrom))
        if candidates is None:
            continue
        candidates = candidates[
            candidates["position"].ge(int(region.start))
            & candidates["position"].lt(int(region.end))
        ].copy()
        if candidates.empty:
            continue
        values = region._asdict()
        for column in identifier_columns:
            candidates[column] = values[column]
        overlaps.append(candidates)
    if not overlaps:
        return pd.DataFrame(columns=list(cpgs.columns) + identifier_columns)
    return pd.concat(overlaps, ignore_index=True)


def read_peak_overlaps(
    bed_path: Path, receptor: str, regions: pd.DataFrame
) -> pd.DataFrame:
    groups = {chrom: group for chrom, group in regions.groupby("chrom")}
    rows = []
    with bed_path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[0] not in groups:
                continue
            peak_start, peak_end = int(fields[1]), int(fields[2])
            candidates = groups[fields[0]]
            candidates = candidates[
                candidates["start"].lt(peak_end) & candidates["end"].gt(peak_start)
            ]
            for region in candidates.itertuples(index=False):
                rows.append(
                    {
                        "hit_id": region.hit_id,
                        "cell_type": region.cell_type,
                        "genomic_bin": region.genomic_bin,
                        "receptor": receptor,
                        "peak_chrom": fields[0],
                        "peak_start": peak_start,
                        "peak_end": peak_end,
                        "peak_name": fields[3] if len(fields) > 3 else receptor,
                    }
                )
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    verify_genome_builds(config)
    hormone = config["hormone"]
    output = result_path(config, "06_hormone")
    output.mkdir(parents=True, exist_ok=True)

    cpg_files = {
        sex: Path(path) for sex, path in hormone["external_cpg_files"].items()
    }
    receptor_dir = Path(hormone["receptor_peak_dir"])
    receptor_files = {
        receptor: receptor_dir / f"{receptor}.bed"
        for receptors in hormone["receptor_map"].values()
        for receptor in receptors
    }
    require_files(list(cpg_files.values()) + list(receptor_files.values()))
    hormones = list(hormone["hormones"])
    external = pd.concat(
        [
            read_external_cpgs(path, sex, hormones)
            for sex, path in cpg_files.items()
        ],
        ignore_index=True,
    )
    external.to_csv(output / "external_hormone_cpgs.tsv", sep="\t", index=False)

    features = pd.read_csv(
        result_path(config, "01_reference", "selected", "features.tsv"), sep="\t"
    ).rename(columns={"feature_id": "feature"})
    features["genomic_bin"] = features["feature"].str.replace(
        r"__(hypo|meth)$", "", regex=True
    )
    features = features.rename(columns={"chrom": "chrom"})
    feature_overlap = overlap_regions(
        features,
        external,
        ["feature", "genomic_bin", "channel", "chrom", "start", "end"],
    )
    feature_map = (
        feature_overlap.groupby(
            ["feature", "genomic_bin", "channel", "chrom", "start", "end",
             "source_sex", "hormone"],
            as_index=False,
        )
        .agg(n_cpgs=("position", "nunique"), n_dmrs=("dmr_id", "nunique"))
    )
    feature_map.to_csv(output / "feature_hormone_map.tsv", sep="\t", index=False)

    mdd_hits_path = result_path(config, "05_mdd", "primary_fdr_hits.tsv")
    require_files([mdd_hits_path])
    mdd_hits = pd.read_csv(mdd_hits_path, sep="\t")
    mdd_regions = (
        mdd_hits.sort_values("p_value")
        .drop_duplicates(["cell_type", "genomic_bin"])
        .rename(columns={"chrom": "chrom"})
        .copy()
    )
    mdd_regions["hit_id"] = (
        mdd_regions["cell_type"].astype(str) + "|" + mdd_regions["genomic_bin"].astype(str)
    )
    mdd_regions.to_csv(output / "mdd_regions.tsv", sep="\t", index=False)
    mdd_cpg_overlap = overlap_regions(
        mdd_regions,
        external,
        ["hit_id", "cell_type", "genomic_bin", "chrom", "start", "end"],
    )
    mdd_cpg_overlap.to_csv(
        output / "mdd_hormone_cpg_overlaps.tsv", sep="\t", index=False
    )

    peak_tables = [
        read_peak_overlaps(path, receptor, mdd_regions)
        for receptor, path in receptor_files.items()
    ]
    nonempty_peaks = [table for table in peak_tables if not table.empty]
    peak_overlap = (
        pd.concat(nonempty_peaks, ignore_index=True)
        if nonempty_peaks
        else pd.DataFrame(
            columns=[
                "hit_id", "cell_type", "genomic_bin", "receptor",
                "peak_chrom", "peak_start", "peak_end", "peak_name",
            ]
        )
    )
    peak_overlap.to_csv(output / "mdd_receptor_peak_overlaps.tsv", sep="\t", index=False)

    cpg_summary = (
        mdd_cpg_overlap.groupby(["hit_id", "source_sex", "hormone"], as_index=False)
        .agg(n_cpgs=("position", "nunique"), n_dmrs=("dmr_id", "nunique"))
        if not mdd_cpg_overlap.empty
        else pd.DataFrame(columns=["hit_id", "source_sex", "hormone", "n_cpgs", "n_dmrs"])
    )
    peak_summary = (
        peak_overlap.groupby(["hit_id", "receptor"], as_index=False)
        .agg(n_receptor_peaks=("peak_start", "size"))
        if not peak_overlap.empty
        else pd.DataFrame(columns=["hit_id", "receptor", "n_receptor_peaks"])
    )
    integrated_rows = []
    for region in mdd_regions.itertuples(index=False):
        for hormone_name in hormones:
            cpg_subset = cpg_summary[
                cpg_summary["hit_id"].eq(region.hit_id)
                & cpg_summary["hormone"].eq(hormone_name)
            ]
            receptors = hormone["receptor_map"][hormone_name]
            peak_subset = peak_summary[
                peak_summary["hit_id"].eq(region.hit_id)
                & peak_summary["receptor"].isin(receptors)
            ]
            integrated_rows.append(
                {
                    "hit_id": region.hit_id,
                    "cell_type": region.cell_type,
                    "genomic_bin": region.genomic_bin,
                    "hormone": hormone_name,
                    "matching_receptors": ",".join(receptors),
                    "n_external_cpgs": int(cpg_subset["n_cpgs"].sum()),
                    "n_external_dmrs": int(cpg_subset["n_dmrs"].sum()),
                    "n_matching_receptor_peaks": int(
                        peak_subset["n_receptor_peaks"].sum()
                    ),
                    "mdd_effect": region.effect_case_minus_control,
                    "mdd_p": region.p_value,
                    "mdd_fdr_cell_type": region.fdr_cell_type,
                    "mdd_fdr_global": region.fdr_global,
                }
            )
    integrated_columns = [
        "hit_id", "cell_type", "genomic_bin", "hormone", "matching_receptors",
        "n_external_cpgs", "n_external_dmrs", "n_matching_receptor_peaks",
        "mdd_effect", "mdd_p", "mdd_fdr_cell_type", "mdd_fdr_global",
    ]
    integrated = pd.DataFrame(integrated_rows, columns=integrated_columns)
    integrated.to_csv(output / "integrated_mdd_hormone_support.tsv", sep="\t", index=False)
    write_json(
        output / "summary.json",
        {
            "config": str(config_path),
            "genome_build": config["reference"]["genome_build"],
            "n_external_hormone_cpg_rows": int(len(external)),
            "n_features_with_hormone_overlap": int(feature_map["feature"].nunique()),
            "n_mdd_regions": int(len(mdd_regions)),
            "n_mdd_hormone_cpg_overlaps": int(len(mdd_cpg_overlap)),
            "n_mdd_receptor_peak_overlaps": int(len(peak_overlap)),
        },
    )
    print(f"Wrote hormone annotation outputs to {output}")


if __name__ == "__main__":
    main()
