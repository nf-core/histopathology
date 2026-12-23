#!/usr/bin/env python3
"""Compare tissue masks on their original detection grid."""

import json
from importlib.metadata import version
from itertools import combinations
from pathlib import Path

import numpy as np


def tissue_agreement(sample, paths):
    masks = {}
    grid = None
    for path in paths:
        with np.load(path) as record:
            method = str(record["method"])
            mask = record["mask"].astype(bool)
            calibration = mask.shape, tuple(record["slide_shape"]), float(record["mpp"])
        if grid is not None and calibration != grid:
            raise ValueError("Tissue masks must share a detection grid and slide calibration.")
        if method in masks:
            raise ValueError(f"Duplicate tissue mask for {method}.")
        grid = calibration
        masks[method] = mask

    counts = {method: np.count_nonzero(mask) for method, mask in masks.items()}
    rows = {}
    for left, right in combinations(sorted(masks), 2):
        total = counts[left] + counts[right]
        overlap = np.count_nonzero(masks[left] & masks[right])
        rows[f"{sample} · {left} vs {right}"] = {"Dice": 2 * overlap / total if total else 1.0}
    if not rows:
        raise ValueError("Tissue agreement requires at least two masks.")
    return rows


if __name__ == "__main__":
    payload = {
        "id": "histopathology_tissue_agreement",
        "parent_id": "histopathology_tissue",
        "parent_name": "Tissue masks",
        "section_name": "Pairwise tissue agreement",
        "description": "Dice overlap ranges from 0 to 1. Two empty masks score 1.",
        "plot_type": "table",
        "pconfig": {
            "id": "histopathology_tissue_agreement_plot",
            "title": "Pairwise tissue agreement",
            "no_violin": True,
        },
        "headers": {"Dice": {"title": "Dice", "format": "{:.4g}", "min": 0, "max": 1}},
        "data": tissue_agreement("${meta.id}", Path("masks").glob("*.npz")),
    }
    Path("${prefix}.tissue_agreement_mqc.json").write_text(json.dumps(payload, allow_nan=False))
    Path("versions.yml").write_text(json.dumps({"${task.process}": {"numpy": version("numpy")}}) + chr(10))
