#!/usr/bin/env python3
"""Summarize one slide. Shared section IDs let MultiQC merge slides by metric."""

import json
from importlib.metadata import version
from itertools import combinations
from pathlib import Path

import numpy as np
import shapely
import zarr
from scipy import ndimage
from spatialdata import read_zarr

SECTIONS = {
    "tissue": "Tissue masks",
    "slide_qc": "GrandQC artifacts",
    "tile_qc": "Tile QC",
    "pathprofilerqc": "PathProfilerQC",
    "normalization": "Stain normalization",
}
# LazySlide's artifact detector excludes the background and normal tissue classes.
ARTIFACTS = ("Fold", "Dark spot & Foreign Object", "PenMarking", "Edge & Air Bubble", "Out of Focus")
SCORERS = {"tileqc": "Image metrics", "focuslitenn": "FocusLiteNN", "pathprofilerqc": "PathProfilerQC"}


def write_plot(prefix, section, metric, title, data, description, plot_type="table"):
    identifier = f"histopathology_{section}_{metric}"
    config = {"id": f"{identifier}_plot", "title": title}
    if plot_type == "table":
        config["no_violin"] = True
    else:
        config["ylab"] = title
    payload = {
        "id": identifier,
        "parent_id": f"histopathology_{section}",
        "parent_name": SECTIONS[section],
        "section_name": title,
        "description": description,
        "plot_type": plot_type,
        "data": data,
        "pconfig": config,
    }
    if plot_type == "table":
        # MultiQC's default one decimal place can round small nonzero areas to zero.
        payload["headers"] = {
            column: {"title": column, "format": "{:,.0f}" if isinstance(value, int) else "{:.4g}"}
            for column, value in next(iter(data.values())).items()
        }
    Path(f"{prefix}.{section}_{metric}_mqc.json").write_text(
        json.dumps(payload, allow_nan=False), encoding="utf-8"
    )


def boxplot(prefix, sample, section, metric, title, values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not values.size:
        return
    stats = dict(
        zip(("min", "q1", "median", "q3", "max"), np.percentile(values, [0, 25, 50, 75, 100]).tolist())
    )
    stats["mean"] = float(values.mean())
    write_plot(
        prefix,
        section,
        metric,
        title,
        {sample: stats},
        "Boxes show the median and quartiles of finite tile scores. Whiskers span the minimum and maximum.",
        "boxplot",
    )


def mask_metrics(mask, slide_mm2):
    fraction = float(mask.mean())
    # Complementary connectivity prevents a diagonal contact from joining both regions and holes.
    regions = ndimage.label(mask, structure=np.ones((3, 3)))[1]
    holes = ndimage.label(np.pad(~mask, 1, constant_values=True))[1] - 1
    return {
        "Tissue (mm²)": slide_mm2 * fraction,
        "Non-tissue (mm²)": slide_mm2 * (1 - fraction),
        "Tissue (%)": 100 * fraction,
        "Regions": regions,
        "Holes": holes,
    }


def report_masks(prefix, sample, paths):
    if not paths:
        raise ValueError("Expected at least one tissue detection mask.")
    masks = {}
    rows = {}
    detection_grid = None
    for path in paths:
        with np.load(path) as record:
            method = str(record["method"])
            mask = record["mask"].astype(bool)
            height, width = map(int, record["slide_shape"])
            mpp = float(record["mpp"])
        grid = mask.shape, height, width, mpp
        if detection_grid is not None and detection_grid != grid:
            raise ValueError("Tissue masks must share a detection grid and slide calibration.")
        detection_grid = grid
        masks[method] = mask
        rows[f"{sample} · {method}"] = mask_metrics(mask, height * width * (mpp / 1000) ** 2)
    write_plot(
        prefix,
        "tissue",
        "metrics",
        "Tissue coverage and topology",
        rows,
        "Areas scale the detection mask to the calibrated slide. Regions use 8-connected tissue and holes are enclosed 4-connected background.",
    )
    pairs = {}
    for (left, a), (right, b) in combinations(sorted(masks.items()), 2):
        total = np.count_nonzero(a) + np.count_nonzero(b)
        dice = 2 * np.count_nonzero(a & b) / total if total else 1.0
        pairs[f"{sample} · {left} vs {right}"] = {"Dice": dice}
    if pairs:
        write_plot(
            prefix,
            "tissue",
            "agreement",
            "Pairwise tissue agreement",
            pairs,
            "Dice overlap ranges from 0 to 1. Two empty masks score 1.",
        )
    return height, width, mpp


def artifact_metrics(regions, height, width, mpp):
    slide = shapely.box(0, 0, width, height)
    metrics = {}
    for category in ARTIFACTS:
        area = 0.0
        if regions is not None:
            shapes = regions.loc[regions["class"] == category, "geometry"]
            if len(shapes):
                area = shapely.union_all(shapely.make_valid(shapes.to_numpy())).intersection(slide).area
        metrics[f"{category} (mm²)"] = area * (mpp / 1000) ** 2
        metrics[f"{category} (%)"] = 100 * area / slide.area
    return metrics


def report_scores(prefix, sample, paths, calibration):
    tile_counts = {}
    for path in paths:
        store = read_zarr(path)
        if "grandqc" in store.attrs:
            count = store.attrs["grandqc"]["tile_count"]
            row = {"Tiles evaluated": count}
            row.update(artifact_metrics(store.shapes.get("artifacts"), *calibration))
            write_plot(
                prefix,
                "slide_qc",
                "areas",
                "Artifact area by class",
                {sample: row},
                "Union of each class within the slide bounds, as area and percentage of the full slide. Zero evaluated tiles means no assessment.",
            )
            continue

        qc = store.attrs["tile_qc"]
        tiles = store.shapes.get("tiles")
        method = qc["method"]
        tile_counts[SCORERS[method]] = len(tiles) if tiles is not None else 0
        section = "pathprofilerqc" if method == "pathprofilerqc" else "tile_qc"
        for metric in qc["metrics"]:
            boxplot(prefix, sample, section, metric, metric.replace("_", " ").capitalize(), tiles[metric])
    if tile_counts:
        write_plot(
            prefix,
            "tile_qc",
            "counts",
            "Tiles scored",
            {sample: tile_counts},
            "Reference tiles submitted to each scoring method. Empty slides have no boxplots.",
        )


def stain_difference(original, normalized, bounds, block_size=2048):
    """Mean absolute RGB change across the slide and each (possibly overlapping) tile."""
    if original.shape != normalized.shape:
        raise ValueError("Original and normalized slide dimensions differ.")
    channels, height, width = original.shape
    x0, y0, x1, y1 = np.rint(bounds).astype(np.int64).T
    if np.any((x0 < 0) | (y0 < 0) | (x1 > width) | (y1 > height) | (x1 <= x0) | (y1 <= y0)):
        raise ValueError("Reference tiles must lie inside the slide.")
    total = 0
    sums = np.zeros(len(bounds), dtype=np.int64)
    for y in range(0, height, block_size):
        for x in range(0, width, block_size):
            right, bottom = min(x + block_size, width), min(y + block_size, height)
            block = np.s_[:, y:bottom, x:right]
            delta = np.abs(np.subtract(original[block], normalized[block], dtype=np.int16))
            total += int(delta.sum())
            hit = (x0 < right) & (y0 < bottom) & (x1 > x) & (y1 > y)
            if not hit.any():
                continue
            # A summed-area table accounts for tiles crossing shard boundaries without rereading pixels.
            integral = np.pad(delta.sum(axis=0), ((1, 0), (1, 0)))
            integral.cumsum(axis=0, out=integral)
            integral.cumsum(axis=1, out=integral)
            left = np.maximum(x0[hit] - x, 0)
            top = np.maximum(y0[hit] - y, 0)
            r = np.minimum(x1[hit], right) - x
            b = np.minimum(y1[hit], bottom) - y
            sums[hit] += integral[b, r] + integral[top, left] - integral[top, r] - integral[b, left]
    return total / (height * width * channels), sums / ((x1 - x0) * (y1 - y0) * channels)


def level_zero(store):
    image = store["images/wsi"]
    metadata = image.attrs.get("ome", image.attrs)
    return image[metadata["multiscales"][0]["datasets"][0]["path"]]


def report_normalization(prefix, sample):
    normalized = zarr.open_group("normalized.zarr", mode="r")
    applied = "skip_reason" not in normalized.attrs["normalization"]
    row = {"Applied": int(applied), "Tiles": 0, "Mean absolute RGB change": None}
    if applied:
        original = zarr.open_group("original.zarr", mode="r")
        tiles = read_zarr("tiles.zarr").shapes.get("tiles")
        bounds = tiles.geometry.bounds.to_numpy() if tiles is not None else np.empty((0, 4))
        mean, changes = stain_difference(level_zero(original), level_zero(normalized), bounds)
        row.update({"Mean absolute RGB change": mean, "Tiles": len(changes)})
        boxplot(prefix, sample, "normalization", "tiles", "Mean absolute RGB change per tile", changes)
    write_plot(
        prefix,
        "normalization",
        "slide",
        "Slide color change",
        {sample: row},
        "Mean absolute channel difference over all level-0 pixels (0–255). Applied is 0 when normalization was skipped.",
    )


if __name__ == "__main__":
    prefix = "${prefix}"
    sample = "${meta.id}"
    inputs = Path("qc")
    calibration = report_masks(prefix, sample, sorted(inputs.glob("*.npz")))
    report_scores(prefix, sample, sorted(inputs.glob("*.zarr")), calibration)
    if Path("normalized.zarr").exists():
        report_normalization(prefix, sample)
    versions = {name: version(name) for name in ("spatialdata", "numpy", "scipy", "shapely", "zarr")}
    Path("versions.yml").write_text(json.dumps({"${task.process}": versions}) + chr(10))
