"""Shared configuration and table utilities for the methylation pipeline."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import yaml


def load_config(path: str | Path) -> tuple[dict[str, Any], Path]:
    config_path = Path(path).expanduser().resolve()
    with config_path.open() as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError(f"Configuration is not a mapping: {config_path}")
    for section in (
        "project",
        "reference",
        "training",
        "validation",
        "bulk",
        "reconstruction",
        "mdd",
        "hormone",
    ):
        if section not in config:
            raise KeyError(f"Missing required configuration section: {section}")
    return config, config_path


def result_path(config: dict[str, Any], *parts: str) -> Path:
    return Path(config["project"]["results_dir"]).expanduser().resolve().joinpath(*parts)


def require_files(paths: list[str | Path]) -> None:
    missing = [str(Path(path)) for path in paths if not Path(path).exists()]
    if missing:
        raise FileNotFoundError("Missing required input files:\n  " + "\n  ".join(missing))


def file_sha256(path: str | Path, block_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while block := handle.read(block_size):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: str | Path, payload: dict[str, Any]) -> None:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
