#!/usr/bin/env python3
"""Extract the iteration-level GTM ELBO trace from the final training log."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))
from config_utils import load_config, result_path, write_json


ELBO_PATTERN = re.compile(
    r"Iter:\s*(\d+)\s*\|\|\s*ELBO:\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)"
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument(
        "--log",
        default=None,
        help="Training log; defaults to <project.root>/logs/04_train_final_gtm.log",
    )
    args = parser.parse_args()
    config, config_path = load_config(args.config)
    log_path = (
        Path(args.log)
        if args.log
        else Path(config["project"]["root"]) / "logs" / "04_train_final_gtm.log"
    )
    if not log_path.exists():
        raise FileNotFoundError(f"Training log not found: {log_path}")

    text = log_path.read_text(errors="replace")
    matches = ELBO_PATTERN.findall(text)
    if not matches:
        raise ValueError(f"No 'Iter: ... || ELBO: ...' records found in {log_path}")

    trace = pd.DataFrame(matches, columns=["iteration", "elbo"]).astype(
        {"iteration": int, "elbo": float}
    )
    # SpaTM prints the final iteration twice; retain the last value per iteration.
    trace = trace.drop_duplicates("iteration", keep="last").sort_values("iteration")
    trace["delta_elbo"] = trace["elbo"].diff()
    trace["absolute_delta_elbo"] = trace["delta_elbo"].abs()

    output_dir = result_path(config, "02_training", "final_model")
    output_dir.mkdir(parents=True, exist_ok=True)
    trace.to_csv(output_dir / "convergence_trace.tsv", sep="\t", index=False)

    maximum_configured = int(config["training"]["max_iterations"])
    maximum_observed = int(trace["iteration"].max())
    stopped_at_maximum = maximum_observed >= maximum_configured
    summary = {
        "config": str(config_path),
        "training_log": str(log_path.resolve()),
        "n_recorded_iterations": int(len(trace)),
        "first_iteration": int(trace["iteration"].min()),
        "last_iteration": maximum_observed,
        "initial_elbo": float(trace.iloc[0]["elbo"]),
        "final_elbo": float(trace.iloc[-1]["elbo"]),
        "total_elbo_gain": float(trace.iloc[-1]["elbo"] - trace.iloc[0]["elbo"]),
        "configured_max_iterations": maximum_configured,
        "stopped_at_configured_maximum": stopped_at_maximum,
        "log_reports_max_iteration_reached": "Max Iteration Reached" in text,
    }
    write_json(output_dir / "convergence_summary.json", summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

