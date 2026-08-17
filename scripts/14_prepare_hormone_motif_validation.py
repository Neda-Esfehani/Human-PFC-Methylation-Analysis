#!/usr/bin/env python3
"""Validate reconstructed developmental regions with receptor motifs and bulk CpG methylation."""

from __future__ import annotations

import argparse
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from lib.config_utils import load_config, require_files, result_path, write_json


@dataclass
class Motif:
    receptor: str
    motif_id: str
    name: str
    pwm: np.ndarray
    minimum: float
    maximum: float

    @property
    def width(self) -> int:
        return self.pwm.shape[1]


class IndexedFasta:
    def __init__(self, path: Path):
        self.path = path
        self.handle = path.open("rb")
        self.index: dict[str, tuple[int, int, int, int]] = {}
        with Path(str(path) + ".fai").open() as handle:
            for line in handle:
                chrom, length, offset, line_bases, line_width = line.rstrip().split("\t")[:5]
                self.index[chrom] = tuple(map(int, (length, offset, line_bases, line_width)))

    def close(self) -> None:
        self.handle.close()

    def fetch(self, chrom: str, start: int, end: int) -> str:
        length, offset, line_bases, line_width = self.index[chrom]
        start = max(0, start)
        end = min(end, length)
        start_line, start_column = divmod(start, line_bases)
        self.handle.seek(offset + start_line * line_width + start_column)
        needed = end - start
        line_count = ((start_column + needed - 1) // line_bases) + 1
        return self.handle.read(needed + line_count + 2).replace(b"\n", b"").replace(b"\r", b"")[:needed].decode().upper()


def read_motifs(directory: Path, pseudocount: float) -> dict[str, Motif]:
    motifs: dict[str, Motif] = {}
    for path in sorted(directory.glob("*.pfm")):
        with path.open() as handle:
            header = handle.readline().strip()[1:].split(maxsplit=1)
            counts = np.asarray([[float(value) for value in line.split()] for line in handle if line.strip()])
        if counts.shape[0] != 4:
            raise ValueError(f"Expected A/C/G/T rows in {path}")
        probabilities = (counts + pseudocount) / (counts + pseudocount).sum(axis=0)
        pwm = np.log2(probabilities / 0.25)
        receptor = path.name.split("_", 1)[0].upper()
        motifs[receptor] = Motif(
            receptor, header[0], header[1] if len(header) > 1 else header[0],
            pwm, float(pwm.min(axis=0).sum()), float(pwm.max(axis=0).sum()),
        )
    if not motifs:
        raise ValueError(f"No PFM files found in {directory}")
    return motifs


def encode_sequence(sequence: str) -> np.ndarray:
    lookup = np.full(256, -1, dtype=np.int8)
    for index, base in enumerate(b"ACGTacgt"):
        lookup[base] = index % 4
    return lookup[np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)]


def strand_scores(encoded: np.ndarray, motif: Motif) -> np.ndarray:
    count = len(encoded) - motif.width + 1
    if count <= 0:
        return np.empty(0)
    scores = np.zeros(count, dtype=np.float32)
    valid = np.ones(count, dtype=bool)
    for offset in range(motif.width):
        bases = encoded[offset : offset + count]
        valid &= bases >= 0
        scores += motif.pwm[np.where(bases >= 0, bases, 0), offset]
    scores[~valid] = -np.inf
    return scores


def scan_sequence(sequence: str, motif: Motif, minimum_relative_score: float) -> list[tuple[int, int, str, float]]:
    encoded = encode_sequence(sequence)
    complement = np.array([3, 2, 1, 0], dtype=np.int8)
    reverse = np.full_like(encoded, -1)
    valid = encoded >= 0
    reverse[valid] = complement[encoded[valid]]
    reverse = reverse[::-1]
    threshold = motif.minimum + minimum_relative_score * (motif.maximum - motif.minimum)
    hits: list[tuple[int, int, str, float]] = []
    for strand, values in (("+", encoded), ("-", reverse)):
        scores = strand_scores(values, motif)
        for offset in np.flatnonzero(scores >= threshold):
            start = int(offset) if strand == "+" else len(sequence) - int(offset) - motif.width
            relative = (float(scores[offset]) - motif.minimum) / (motif.maximum - motif.minimum)
            hits.append((start, start + motif.width, strand, relative))
    return hits


def load_external_cpgs(config: dict) -> pd.DataFrame:
    hormones = list(config["hormone"]["hormones"])
    rows: list[pd.DataFrame] = []
    for source_sex, filename in config["hormone"]["external_cpg_files"].items():
        data = pd.read_csv(filename, low_memory=False)
        for hormone in hormones:
            p_column = f"{hormone}_p"
            beta_column = f"{hormone}_beta"
            if p_column not in data or beta_column not in data:
                raise ValueError(f"Missing {p_column} or {beta_column} in {filename}")
            selected = data[data[p_column].astype(str).str.lower().eq("significant")].copy()
            dmr_column = "DMR_ID" if "DMR_ID" in selected else "DM_ID"
            selected = selected[["chr", "position", dmr_column, beta_column]].rename(
                columns={dmr_column: "dmr_id", beta_column: "hormone_beta_direction"}
            )
            selected["source_sex"] = source_sex
            selected["hormone"] = hormone
            rows.append(selected)
    external = pd.concat(rows, ignore_index=True)
    external["chr"] = external["chr"].astype(str)
    external["position"] = pd.to_numeric(external["position"], errors="coerce")
    external = external.dropna(subset=["position"]).copy()
    external["position"] = external["position"].astype(int)
    parsed = external["dmr_id"].astype(str).str.extract(
        r"^(?P<dmr_chrom>chr[^_]+)_(?P<dmr_start>\d+)_(?P<dmr_end>\d+)$"
    )
    if parsed.isna().any().any():
        raise ValueError("Hormone-associated DMR IDs do not consistently encode chr_start_end")
    external = pd.concat([external.reset_index(drop=True), parsed.reset_index(drop=True)], axis=1)
    external["dmr_start"] = external["dmr_start"].astype(int)
    external["dmr_end"] = external["dmr_end"].astype(int) + 1
    if not external["chr"].eq(external["dmr_chrom"]).all():
        raise ValueError("Hormone-associated CpG chromosome and DMR chromosome disagree")
    if not (
        external["position"].ge(external["dmr_start"])
        & external["position"].lt(external["dmr_end"])
    ).all():
        raise ValueError("A hormone-associated CpG lies outside its encoded DMR interval")
    receptor_map = config["hormone"]["receptor_map"]
    external["receptor"] = external["hormone"].map(lambda value: receptor_map[value])
    external = external.explode("receptor", ignore_index=True)
    external["cpg_id"] = external["chr"] + ":" + external["position"].astype(str)
    return external.drop_duplicates()


def validate_external_coordinates(external: pd.DataFrame, fasta: IndexedFasta) -> float:
    coordinates = external[["chr", "position"]].drop_duplicates()
    matched = 0
    for row in coordinates.itertuples(index=False):
        sequence = fasta.fetch(str(row.chr), int(row.position) - 2, int(row.position) + 2)
        matched += "CG" in sequence
    fraction = matched / len(coordinates)
    if fraction < 0.99:
        raise ValueError(
            f"Only {fraction:.1%} of external CpG coordinates map to CpGs in the configured FASTA"
        )
    return fraction


def scan_top_regions(top: pd.DataFrame, motifs: dict[str, Motif], fasta: IndexedFasta, threshold: float) -> pd.DataFrame:
    unique_regions = top[["genomic_bin", "chrom", "start", "end"]].drop_duplicates()
    rows: list[dict] = []
    for region_index, region in enumerate(unique_regions.itertuples(index=False), start=1):
        sequence = fasta.fetch(str(region.chrom), int(region.start), int(region.end))
        for receptor, motif in motifs.items():
            for start, end, strand, relative in scan_sequence(sequence, motif, threshold):
                rows.append({
                    "genomic_bin": region.genomic_bin,
                    "chrom": region.chrom,
                    "motif_start": int(region.start) + start,
                    "motif_end": int(region.start) + end,
                    "motif_center": int(region.start) + (start + end) // 2,
                    "strand": strand,
                    "receptor": receptor,
                    "motif_id": motif.motif_id,
                    "motif_name": motif.name,
                    "relative_score": relative,
                })
        if region_index % 50 == 0:
            print(f"Scanned {region_index}/{len(unique_regions)} reconstructed regions", flush=True)
    return pd.DataFrame(rows)


def match_external_cpgs(hits: pd.DataFrame, external: pd.DataFrame, maximum_distance: int) -> pd.DataFrame:
    rows: list[dict] = []
    grouped = {
        key: group.sort_values("position").reset_index(drop=True)
        for key, group in external.groupby(["chr", "receptor"], sort=False)
    }
    for key, hit_group in hits.groupby(["chrom", "receptor"], sort=False):
        candidates = grouped.get((str(key[0]), str(key[1])))
        if candidates is None:
            continue
        positions = candidates["position"].to_numpy()
        candidate_records = list(candidates.itertuples(index=False))
        for hit in hit_group.itertuples(index=False):
            left = np.searchsorted(
                positions, hit.motif_center - maximum_distance, side="left"
            )
            right = np.searchsorted(
                positions, hit.motif_center + maximum_distance, side="right"
            )
            for candidate_index in range(left, right):
                cpg = candidate_records[candidate_index]
                record = hit._asdict()
                record.update({
                    "source_sex": cpg.source_sex,
                    "hormone": cpg.hormone,
                    "hormone_beta_direction": cpg.hormone_beta_direction,
                    "external_cpg_id": cpg.cpg_id,
                    "external_cpg_position": int(cpg.position),
                    "external_dmr_id": cpg.dmr_id,
                    "motif_cpg_distance": abs(int(cpg.position) - int(hit.motif_center)),
                })
                rows.append(record)
    return pd.DataFrame(rows)


def match_external_dmrs(
    hits: pd.DataFrame, external: pd.DataFrame, maximum_distance: int
) -> pd.DataFrame:
    dmr_columns = [
        "chr", "dmr_start", "dmr_end", "dmr_id", "source_sex", "hormone",
        "receptor", "hormone_beta_direction",
    ]
    dmrs = external.groupby(dmr_columns, as_index=False).agg(
        n_significant_cpgs=("cpg_id", "nunique"),
        external_cpg_ids=("cpg_id", lambda values: ",".join(sorted(set(values)))),
        external_cpg_positions=(
            "position", lambda values: ",".join(map(str, sorted(set(values))))
        ),
    )
    rows: list[dict] = []
    dmr_groups = {
        key: group.sort_values("dmr_start").reset_index(drop=True)
        for key, group in dmrs.groupby(["chr", "receptor"], sort=False)
    }
    for key, hit_group in hits.groupby(["chrom", "receptor"], sort=False):
        candidate_dmrs = dmr_groups.get((str(key[0]), str(key[1])))
        if candidate_dmrs is None:
            continue
        ordered_hits = hit_group.sort_values(["motif_start", "motif_end"])
        dmr_records = list(candidate_dmrs.itertuples(index=False))
        next_dmr = 0
        active: list = []
        for hit in ordered_hits.itertuples(index=False):
            right_boundary = int(hit.motif_end) + maximum_distance
            left_boundary = int(hit.motif_start) - maximum_distance
            while next_dmr < len(dmr_records) and int(dmr_records[next_dmr].dmr_start) < right_boundary:
                active.append(dmr_records[next_dmr])
                next_dmr += 1
            active = [dmr for dmr in active if int(dmr.dmr_end) > left_boundary]
            for dmr in active:
                record = hit._asdict()
                record.update({
                    "source_sex": dmr.source_sex,
                    "hormone": dmr.hormone,
                    "hormone_beta_direction": dmr.hormone_beta_direction,
                    "external_dmr_id": dmr.dmr_id,
                    "dmr_start": int(dmr.dmr_start),
                    "dmr_end": int(dmr.dmr_end),
                    "n_significant_cpgs": int(dmr.n_significant_cpgs),
                    "external_cpg_ids": dmr.external_cpg_ids,
                    "external_cpg_positions": dmr.external_cpg_positions,
                    "evidence_class": "motif_overlaps_hormone_dmr",
                })
                rows.append(record)
    return pd.DataFrame(rows)


def merge_intervals(intervals: pd.DataFrame) -> dict[str, np.ndarray]:
    """Merge half-open intervals into sorted, non-overlapping chromosome arrays."""
    merged: dict[str, np.ndarray] = {}
    for chrom, group in intervals.groupby("chrom", sort=False):
        ordered = group[["start", "end"]].drop_duplicates().sort_values(["start", "end"])
        chrom_intervals: list[list[int]] = []
        for start, end in ordered.itertuples(index=False):
            start, end = int(start), int(end)
            if not chrom_intervals or start > chrom_intervals[-1][1]:
                chrom_intervals.append([start, end])
            else:
                chrom_intervals[-1][1] = max(chrom_intervals[-1][1], end)
        merged[str(chrom)] = np.asarray(chrom_intervals, dtype=np.int64)
    return merged


def interval_overlaps(start: int, end: int, intervals: np.ndarray | None) -> bool:
    if intervals is None or not len(intervals):
        return False
    index = int(np.searchsorted(intervals[:, 0], end, side="left")) - 1
    return index >= 0 and int(intervals[index, 1]) > start


def sequence_has_configured_motif(
    sequence: str,
    motifs: dict[str, Motif],
    threshold: float,
) -> bool:
    encoded = encode_sequence(sequence)
    complement = np.array([3, 2, 1, 0], dtype=np.int8)
    reverse = np.full_like(encoded, -1)
    valid = encoded >= 0
    reverse[valid] = complement[encoded[valid]]
    reverse = reverse[::-1]
    for motif in motifs.values():
        score_threshold = motif.minimum + threshold * (motif.maximum - motif.minimum)
        if np.any(strand_scores(encoded, motif) >= score_threshold):
            return True
        if np.any(strand_scores(reverse, motif) >= score_threshold):
            return True
    return False


def choose_control_window(
    row: pd.Series,
    forbidden: dict[str, np.ndarray],
    reserved: dict[str, list[tuple[int, int]]],
    fasta: IndexedFasta,
    motifs: dict[str, Motif],
    motif_threshold: float,
    window_size: int,
    maximum_trials: int,
    eligible_pool_size: int,
    maximum_n_fraction: float,
    rng: np.random.Generator,
) -> dict | None:
    """Select a same-chromosome, CpG-matched window outside all biological evidence."""
    chrom = str(row["chrom"])
    chrom_length = int(fasta.index[chrom][0])
    candidate_sequence = fasta.fetch(chrom, int(row["start"]), int(row["end"]))
    candidate_cpg_count = candidate_sequence.count("CG")
    eligible: list[dict] = []
    for trial in range(1, maximum_trials + 1):
        start = int(rng.integers(0, chrom_length - window_size + 1))
        end = start + window_size
        if interval_overlaps(start, end, forbidden.get(chrom)):
            continue
        if any(other_start < end and other_end > start for other_start, other_end in reserved.get(chrom, [])):
            continue
        sequence = fasta.fetch(chrom, start, end)
        if sequence.count("N") / window_size > maximum_n_fraction:
            continue
        if sequence_has_configured_motif(sequence, motifs, motif_threshold):
            continue
        control_cpg_count = sequence.count("CG")
        eligible.append({
            "start": start,
            "end": end,
            "candidate_sequence_cpg_count": candidate_cpg_count,
            "control_sequence_cpg_count": control_cpg_count,
            "control_cpg_count_difference": control_cpg_count - candidate_cpg_count,
            "control_search_trials": trial,
        })
        if len(eligible) >= eligible_pool_size:
            break
    if not eligible:
        return None
    return min(
        eligible,
        key=lambda value: (abs(value["control_cpg_count_difference"]), value["control_search_trials"]),
    )


def build_windows(
    matched: pd.DataFrame,
    top: pd.DataFrame,
    external: pd.DataFrame,
    fasta: IndexedFasta,
    motifs: dict[str, Motif],
    motif_threshold: float,
    window_size: int,
    seed: int,
    maximum_trials: int,
    eligible_pool_size: int,
    maximum_n_fraction: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    annotation = top[[
        "cell_type", "feature_id", "genomic_bin", "chrom", "start", "end", "channel",
        "rank_within_cell_type", "estimate", "methylation_direction_estimate",
        "methylation_direction", "p_value", "fdr_cell_type", "fdr_global",
    ]].rename(columns={"start": "feature_start", "end": "feature_end"})
    hit_columns = [
        "genomic_bin", "chrom", "motif_start", "motif_end", "motif_center",
        "strand", "receptor", "motif_id", "motif_name", "relative_score", "hormone",
    ]
    support = matched.groupby(hit_columns, as_index=False).agg(
        source_sexes=("source_sex", lambda values: ",".join(sorted(set(values)))),
        hormone_beta_directions=(
            "hormone_beta_direction", lambda values: ",".join(sorted(set(map(str, values))))
        ),
        external_dmr_ids=(
            "external_dmr_id", lambda values: ",".join(sorted(set(map(str, values))))
        ),
        n_supporting_dmrs=("external_dmr_id", "nunique"),
        n_supporting_sex_sets=("source_sex", "nunique"),
        n_significant_cpgs=("n_significant_cpgs", "sum"),
    )
    candidates = support.merge(annotation, on=["genomic_bin", "chrom"], how="inner")
    candidates = candidates.drop_duplicates([
        "cell_type", "feature_id", "receptor", "hormone", "motif_start", "motif_end"
    ]).reset_index(drop=True)
    half = window_size // 2
    candidates["start"] = (candidates["motif_center"] - half).clip(lower=0).astype(int)
    candidates["end"] = candidates["start"] + window_size
    candidates["region_class"] = "motif"
    candidates["pair_id"] = [f"pair_{index + 1:06d}" for index in range(len(candidates))]

    developmental_intervals = top[["chrom", "start", "end"]].copy()
    hormone_dmr_intervals = external[["chr", "dmr_start", "dmr_end"]].rename(
        columns={"chr": "chrom", "dmr_start": "start", "dmr_end": "end"}
    )
    forbidden = merge_intervals(pd.concat(
        [developmental_intervals, hormone_dmr_intervals], ignore_index=True
    ))

    rng = np.random.default_rng(seed)
    controls = []
    retained_candidates = []
    qc_rows = []
    reserved: dict[str, list[tuple[int, int]]] = {}
    for _, candidate in candidates.iterrows():
        selected = choose_control_window(
            candidate, forbidden, reserved, fasta, motifs, motif_threshold, window_size,
            maximum_trials, eligible_pool_size, maximum_n_fraction, rng,
        )
        if selected is None:
            continue
        control = candidate.copy()
        control["start"] = selected["start"]
        control["end"] = selected["end"]
        control["region_class"] = "control"
        for column, value in selected.items():
            control[column] = value
        candidate["candidate_sequence_cpg_count"] = selected["candidate_sequence_cpg_count"]
        candidate["control_sequence_cpg_count"] = selected["control_sequence_cpg_count"]
        candidate["control_cpg_count_difference"] = selected["control_cpg_count_difference"]
        candidate["control_search_trials"] = selected["control_search_trials"]
        retained_candidates.append(candidate)
        controls.append(control)
        reserved.setdefault(str(candidate["chrom"]), []).append(
            (int(selected["start"]), int(selected["end"]))
        )
        control_sequence = fasta.fetch(
            str(candidate["chrom"]), int(selected["start"]), int(selected["end"])
        )
        qc_rows.append({
            "pair_id": candidate["pair_id"],
            "chrom": candidate["chrom"],
            "candidate_start": int(candidate["start"]),
            "candidate_end": int(candidate["end"]),
            "control_start": int(selected["start"]),
            "control_end": int(selected["end"]),
            "same_chromosome": True,
            "same_length": int(candidate["end"] - candidate["start"]) == window_size,
            "overlaps_any_developmental_hit_or_hormone_dmr": interval_overlaps(
                int(selected["start"]), int(selected["end"]), forbidden.get(str(candidate["chrom"]))
            ),
            "contains_any_configured_receptor_motif": sequence_has_configured_motif(
                control_sequence, motifs, motif_threshold
            ),
            **{key: selected[key] for key in (
                "candidate_sequence_cpg_count", "control_sequence_cpg_count",
                "control_cpg_count_difference", "control_search_trials",
            )},
        })
    control_table = pd.DataFrame(controls)
    candidate_table = pd.DataFrame(retained_candidates)
    qc = pd.DataFrame(qc_rows)
    if len(qc) and (
        (~qc["same_chromosome"]).any()
        or (~qc["same_length"]).any()
        or qc["overlaps_any_developmental_hit_or_hormone_dmr"].any()
        or qc["contains_any_configured_receptor_motif"].any()
    ):
        raise AssertionError("At least one matched control failed the exclusion policy")
    return pd.concat([candidate_table, control_table], ignore_index=True), qc


def reconstructed_candidate_values(windows: pd.DataFrame, config: dict, output_dir: Path) -> None:
    value_path = result_path(
        config, "06_reconstructed_trajectories", "top_reconstructed_feature_values.tsv"
    )
    require_files([value_path])
    links = windows[windows["region_class"] == "motif"][
        ["pair_id", "cell_type", "feature_id", "genomic_bin", "channel", "receptor", "hormone"]
    ].drop_duplicates()
    values = pd.read_csv(value_path, sep="\t")
    selected = links.merge(values, on=["cell_type", "feature_id", "genomic_bin", "channel"], how="inner")
    if selected["sample_id"].nunique() != int(config["bulk"]["expected_samples_after_exclusion"]):
        raise ValueError("Reconstructed hormone candidates do not contain all 27 samples")
    selected["reconstructed_feature_z"] = selected.groupby(
        ["cell_type", "feature_id"], sort=False
    )["reconstructed_channel_score"].transform(
        lambda values: (values - values.mean()) / (values.std() if values.std() > 0 else 1.0)
    )
    selected.to_csv(
        output_dir / "reconstructed_hormone_candidate_values_by_sample.tsv",
        sep="\t", index=False,
    )
    unique_feature_values = selected.drop_duplicates(
        ["cell_type", "feature_id", "receptor", "hormone", "sample_id"]
    )
    group_columns = [
        "cell_type", "receptor", "hormone", "sample_id", "sex", "age",
        "repository", "developmental_stage",
    ]
    grouped = unique_feature_values.groupby(group_columns, as_index=False).agg(
        n_features=("feature_id", "nunique"),
        mean_reconstructed_feature_z=("reconstructed_feature_z", "mean"),
    )
    grouped.to_csv(
        output_dir / "reconstructed_hormone_group_values_by_sample.tsv",
        sep="\t", index=False,
    )


def count_headers(path: Path) -> list[str]:
    with path.open() as handle:
        return handle.readline().split()


def aggregate_chromosome(
    chrom: str,
    windows: pd.DataFrame,
    config: dict,
    retained_samples: list[str],
    total_counts: np.ndarray,
    methylated_counts: np.ndarray,
    cpg_counts: np.ndarray,
) -> None:
    cytosines = Path(config["bulk"]["raw_cytosines_dir"]) / f"cytosines-{chrom}.txt.orig"
    total_path = Path(config["bulk"]["raw_coverage_dir"]) / f"counts-total-{chrom}.txt.orig"
    methylated_path = Path(config["bulk"]["raw_methylated_dir"]) / f"counts-meth-{chrom}.txt.orig"
    require_files([cytosines, total_path, methylated_path])

    sub = windows[windows["chrom"] == chrom].sort_values(["start", "end"])
    starts = sub["start"].to_numpy(dtype=np.int64)
    ends = sub["end"].to_numpy(dtype=np.int64)
    indices = sub["window_index"].to_numpy(dtype=np.int64)
    maximum_end = int(ends.max())
    next_window = 0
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
            if position >= maximum_end and next_window == len(starts) and not active:
                break
            while next_window < len(starts) and starts[next_window] <= position:
                active.append(next_window)
                next_window += 1
            active = [index for index in active if ends[index] > position]
            if not active or fields[4] != "CG":
                continue
            total_values = np.fromstring(total_line, sep=" ", dtype=np.int64)[selected_columns]
            meth_values = np.fromstring(meth_line, sep=" ", dtype=np.int64)[selected_columns]
            for active_index in active:
                output_index = indices[active_index]
                total_counts[output_index] += total_values
                methylated_counts[output_index] += meth_values
                cpg_counts[output_index] += 1
    print(f"Aggregated direct CpG methylation for {chrom}: {len(sub)} windows", flush=True)


def direct_bulk_methylation(windows: pd.DataFrame, config: dict, output_dir: Path) -> None:
    samples = pd.read_csv(result_path(config, "04_bulk", "encoded", "samples.tsv"), sep="\t", dtype=str)
    retained = samples["sample_id"].tolist()
    unique_windows = windows[["chrom", "start", "end"]].drop_duplicates().sort_values(["chrom", "start", "end"]).reset_index(drop=True)
    unique_windows["window_index"] = np.arange(len(unique_windows))
    total = np.zeros((len(unique_windows), len(retained)), dtype=np.int64)
    methylated = np.zeros_like(total)
    cpg_count = np.zeros(len(unique_windows), dtype=np.int64)
    for chrom in unique_windows["chrom"].unique():
        aggregate_chromosome(chrom, unique_windows, config, retained, total, methylated, cpg_count)

    metadata = pd.read_csv(config["bulk"]["sample_metadata_csv"], dtype=str).set_index(config["bulk"]["sample_id_column"])
    mapping = windows.merge(unique_windows, on=["chrom", "start", "end"], how="left")
    rows = []
    minimum_coverage = int(config["hormone"]["minimum_window_coverage"])
    for link in mapping.itertuples(index=False):
        index = int(link.window_index)
        for sample_index, sample_id in enumerate(retained):
            coverage = int(total[index, sample_index])
            methylated_count = int(methylated[index, sample_index])
            rows.append({
                "pair_id": link.pair_id,
                "region_class": link.region_class,
                "cell_type": link.cell_type,
                "feature_id": link.feature_id,
                "channel": link.channel,
                "genomic_bin": link.genomic_bin,
                "receptor": link.receptor,
                "hormone": link.hormone,
                "motif_start": int(link.motif_start),
                "motif_end": int(link.motif_end),
                "external_dmr_ids": link.external_dmr_ids,
                "source_sexes": link.source_sexes,
                "chrom": link.chrom,
                "start": int(link.start),
                "end": int(link.end),
                "sample_id": sample_id,
                "sex": metadata.loc[sample_id, "sex"],
                "age": float(metadata.loc[sample_id, "age"]),
                "repository": metadata.loc[sample_id, "repository"],
                "developmental_stage": metadata.loc[sample_id, "dev_stage"],
                "cpg_count": int(cpg_count[index]),
                "coverage": coverage,
                "methylated_count": methylated_count,
                "methylation": methylated_count / coverage if coverage >= minimum_coverage else np.nan,
            })
    window_sample = pd.DataFrame(rows)
    window_sample.to_csv(output_dir / "direct_motif_window_methylation_by_sample.tsv", sep="\t", index=False)
    group_columns = ["cell_type", "receptor", "hormone", "region_class", "sample_id", "sex", "age", "repository", "developmental_stage"]
    grouped = window_sample.groupby(group_columns, as_index=False).agg(
        n_windows=("pair_id", "nunique"),
        cpg_count=("cpg_count", "sum"),
        coverage=("coverage", "sum"),
        methylated_count=("methylated_count", "sum"),
    )
    grouped["methylation"] = grouped["methylated_count"] / grouped["coverage"].where(grouped["coverage"] >= minimum_coverage)
    grouped.to_csv(output_dir / "direct_motif_group_methylation_by_sample.tsv", sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    hormone = config["hormone"]
    reference_build = str(config["reference"]["genome_build"]).lower()
    external_build = str(hormone["external_cpg_genome_build"]).lower()
    if external_build != reference_build and not hormone["allow_unverified_genome_builds"]:
        raise ValueError(
            "External hormone-CpG genome build is unverified or differs from the trained feature build. "
            "Set hormone.external_cpg_genome_build to the verified build before running this stage."
        )

    output_dir = result_path(config, "08_hormone_validation")
    output_dir.mkdir(parents=True, exist_ok=True)
    top_path = result_path(config, "06_reconstructed_trajectories", "top_reconstructed_age_features.tsv")
    fasta_path = Path(hormone["genome_fasta"])
    motif_dir = Path(hormone["motif_dir"])
    require_files([top_path, fasta_path, Path(str(fasta_path) + ".fai"), *map(Path, hormone["external_cpg_files"].values())])

    top_features = pd.read_csv(top_path, sep="\t")
    required_top_columns = {
        "feature_space", "cell_type", "feature_id", "genomic_bin", "chrom", "start", "end",
        "channel", "rank_within_cell_type", "estimate", "methylation_direction_estimate",
        "methylation_direction", "p_value", "fdr_cell_type", "fdr_global",
    }
    missing_top_columns = required_top_columns.difference(top_features.columns)
    if missing_top_columns:
        raise ValueError(f"Top reconstructed-feature table is missing: {sorted(missing_top_columns)}")
    top_features = top_features[
        top_features["rank_within_cell_type"]
        <= int(hormone["top_reconstructed_features_per_cell_type"])
    ].copy()
    if not top_features["feature_space"].eq("exact_channel_features").all():
        raise ValueError("Hormone prioritization requires exact direction-specific reconstructed features")
    if not top_features["channel"].isin(["meth", "hypo"]).all():
        raise ValueError("Every hormone-prioritization feature must retain a meth or hypo channel")
    suffix_matches = np.fromiter(
        (
            str(feature_id).endswith(f"__{channel}")
            for feature_id, channel in zip(top_features["feature_id"], top_features["channel"])
        ),
        dtype=bool,
        count=len(top_features),
    )
    if not suffix_matches.all():
        raise ValueError("Exact reconstructed feature IDs do not match their meth/hypo channels")

    # Motifs are genomic, so a cell type/bin represented by both channels is
    # scanned once using its strongest direction-specific feature. The chosen
    # feature ID and channel remain attached to every downstream candidate.
    top = (
        top_features.sort_values(["cell_type", "p_value", "rank_within_cell_type"])
        .drop_duplicates(["cell_type", "genomic_bin"], keep="first")
        .copy()
    )
    motifs = read_motifs(motif_dir, float(hormone["motif_pseudocount"]))
    external = load_external_cpgs(config)
    fasta = IndexedFasta(fasta_path)
    try:
        external_cpg_reference_match = validate_external_coordinates(external, fasta)
        hits = scan_top_regions(top, motifs, fasta, float(hormone["motif_relative_score"]))
    finally:
        fasta.close()
    print(f"Detected {len(hits)} receptor motif hits", flush=True)
    matched = match_external_dmrs(
        hits, external, int(hormone["motif_dmr_max_distance"])
    )
    print(f"Detected {len(matched)} strict motif-DMR overlaps", flush=True)
    proximal_matches = match_external_cpgs(
        hits, external, int(hormone["motif_cpg_max_distance"])
    )
    print(f"Detected {len(proximal_matches)} motif-CpG proximity sensitivity matches", flush=True)
    fasta = IndexedFasta(fasta_path)
    try:
        windows, control_qc = build_windows(
            matched=matched,
            top=top,
            external=external,
            fasta=fasta,
            motifs=motifs,
            motif_threshold=float(hormone["motif_relative_score"]),
            window_size=int(hormone["motif_window_size"]),
            seed=int(hormone["control_seed"]),
            maximum_trials=int(hormone["control_search_trials"]),
            eligible_pool_size=int(hormone["control_eligible_pool_size"]),
            maximum_n_fraction=float(hormone["control_maximum_n_fraction"]),
        )
    finally:
        fasta.close()
    print(f"Constructed {windows['pair_id'].nunique() if len(windows) else 0} matched candidate/control pairs", flush=True)
    if windows.empty:
        raise ValueError("No receptor-matched motif/hormone-DMR candidates with matched controls were found")

    top_features.to_csv(output_dir / "reconstructed_features_tested.tsv", sep="\t", index=False)
    top.to_csv(output_dir / "reconstructed_regions_tested.tsv", sep="\t", index=False)
    hits.to_csv(output_dir / "receptor_motif_hits.tsv", sep="\t", index=False)
    external.to_csv(output_dir / "external_significant_hormone_cpgs_long.tsv", sep="\t", index=False)
    matched.to_csv(output_dir / "motif_hormone_dmr_overlaps.tsv", sep="\t", index=False)
    proximal_matches.to_csv(
        output_dir / "motif_hormone_cpg_proximity_sensitivity.tsv", sep="\t", index=False
    )
    windows.to_csv(output_dir / "motif_and_matched_control_windows.tsv", sep="\t", index=False)
    control_qc.to_csv(output_dir / "control_selection_qc.tsv", sep="\t", index=False)
    direct_bulk_methylation(windows, config, output_dir)
    reconstructed_candidate_values(windows, config, output_dir)
    write_json(output_dir / "summary.json", {
        "config": str(config_path),
        "genome_build": reference_build,
        "external_cpg_reference_match_fraction": external_cpg_reference_match,
        "n_direction_specific_features": int(len(top_features)),
        "n_cell_type_regions_after_within_cell_bin_collapse": int(len(top)),
        "n_unique_genomic_bins_scanned": int(top["genomic_bin"].nunique()),
        "feature_space": "exact_channel_features",
        "duplicate_bin_policy": "within each cell type, retain the lowest-p exact channel feature per genomic bin for motif scanning",
        "n_motif_hits": int(len(hits)),
        "n_external_significant_cpg_records": int(len(external)),
        "primary_candidate_definition": "receptor motif physically overlaps a receptor-matched hormone-associated DMR",
        "n_motif_hormone_dmr_overlaps": int(len(matched)),
        "n_proximal_cpg_sensitivity_matches": int(len(proximal_matches)),
        "n_paired_candidates": int(windows["pair_id"].nunique()),
        "control_definition": "same-chromosome and same-length genomic windows outside all selected developmental intervals and all supplied hormone DMRs, negative for every configured receptor motif, and selected to minimize sequence CpG-count difference",
        "control_seed": int(hormone["control_seed"]),
        "n_bulk_samples": int(config["bulk"]["expected_samples_after_exclusion"]),
        "interpretation": "targeted candidate characterization using direct real-bulk CpG methylation and reconstructed cell-type feature scores; motif occurrence does not establish receptor occupancy",
    })
    print(f"Hormone motif validation inputs and direct methylation written to {output_dir}")


if __name__ == "__main__":
    main()
