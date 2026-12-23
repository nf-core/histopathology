#!/usr/bin/env python3

import json
import os
from importlib.metadata import version
from math import ceil
from pathlib import Path

os.environ.setdefault("HF_HOME", str(Path(".huggingface").resolve()))
os.environ.setdefault("HF_HUB_DISABLE_XET", "1")

import datashader as ds
import matplotlib
import numpy as np
import torch
import zarr
from lazyslide import open_wsi, tl
from lazyslide_models import MODEL_REGISTRY
from lazyslide_models.tile_prediction.cv_features import (
    Brightness,
    Contrast,
    CVCompose,
    Saturation,
    Sharpness,
)
from matplotlib.figure import Figure
from spatialdata import read_zarr
from spatialdata._io import write_shapes
from xarray import DataTree
from zarr.storage import FsspecStore

matplotlib.use("Agg")


def tile_model(method):
    if method == "tileqc":
        return CVCompose(Brightness(), Contrast(), Sharpness(), Saturation())

    return MODEL_REGISTRY[method]()


def score_tiles(wsi, tiles, method):
    wsi.shapes["tiles"] = tiles.shapes["tiles"]
    wsi.attrs["tile_spec"] = tiles.attrs["tile_spec"]
    torch.set_num_threads(int("${task.cpus}"))
    tl.tile_prediction(
        wsi, tile_model(method), tile_key="tiles", device="cpu", pbar=False
    )
    return wsi.shapes["tiles"]


def plot_scores(wsi, tiles, scores):
    metrics = tiles[scores].replace([np.inf, -np.inf], np.nan).dropna(axis="columns", how="all")
    if metrics.empty:
        return None

    height, width = wsi.properties.shape
    image = wsi.images["wsi"]
    levels = (
        [node.image for node in image.children.values()]
        if isinstance(image, DataTree)
        else [image]
    )
    level = next(
        (level for level in levels if max(level.sizes["y"], level.sizes["x"]) <= 640),
        levels[-1],
    )
    step = ceil(max(level.sizes["y"], level.sizes["x"]) / 640)
    preview = (
        level.isel(y=slice(None, None, step), x=slice(None, None, step))
        .transpose("y", "x", "c")
        .data.compute()
    )
    canvas = ds.Canvas(
        plot_width=preview.shape[1],
        plot_height=preview.shape[0],
        x_range=(0, width),
        y_range=(0, height),
    )
    heatmaps = canvas.polygons(
        tiles[["geometry"]].join(metrics),
        geometry="geometry",
        agg=ds.summary(**{metric: ds.mean(metric) for metric in metrics}),
    )

    cols = min(len(metrics.columns), 3)
    rows = ceil(len(metrics.columns) / cols)
    figure = Figure(figsize=(4 * cols, 4 * rows), layout="constrained")
    axes = figure.subplots(rows, cols, squeeze=False).ravel()
    for ax in axes:
        ax.set_axis_off()
    for ax, (metric, values) in zip(axes, metrics.items()):
        ax.imshow(preview, interpolation="nearest")
        title = metric.replace("_", " ").capitalize()
        low, high = values.min(), values.max()
        display = ax.imshow(
            heatmaps[metric],
            cmap="viridis",
            vmin=low,
            vmax=high if high > low else low + 1,
            alpha=0.8,
            interpolation="nearest",
        )
        ax.set_title(title if high > low else f"{title} ({low:.3g})")
        if high > low:
            figure.colorbar(display, ax=ax, shrink=0.7)
    return figure


method = "${method}"
wsi = open_wsi(read_zarr("source.zarr"), image_key="wsi")
prefix = "${prefix}"
tiles = read_zarr("tiles.zarr")
metrics = []
if "tiles" in tiles.shapes and len(tiles.shapes["tiles"]):
    original_columns = tiles.shapes["tiles"].columns
    scored = score_tiles(wsi, tiles, method)
    tiles.shapes["tiles"] = scored
    metrics = scored.columns.difference(original_columns).tolist()
    figure = plot_scores(wsi, scored, metrics)
    if figure is not None:
        figure.savefig(f"{prefix}.{method}.jpg", dpi=110, pil_kwargs={"quality": 85, "optimize": True})
tiles.attrs["tile_qc"] = {"method": method, "metrics": metrics}
output_path = Path(f"{prefix}.{method}.zarr")
zarr_store = FsspecStore.from_url(str(output_path.resolve()), storage_options={"auto_mkdir": True})
root = zarr.create_group(store=zarr_store, zarr_format=3)
tiles.write_attrs(zarr_group=root)
for shape_name, output_shapes in tiles.shapes.items():
    shape_path = f"shapes/{shape_name}"
    root.require_group(shape_path)
    # SpatialData requires a local group handle for the GeoParquet sidecar.
    write_shapes(output_shapes, zarr.open_group(output_path / shape_path, mode="r+"))
zarr.consolidate_metadata(zarr_store)

versions = {
    name: version(name)
    for name in (
        "datashader",
        "lazyslide",
        "lazyslide-models",
        "matplotlib",
        "spatialdata",
        "wsidata",
    )
}
Path("versions.yml").write_text(json.dumps({"${task.process}": versions}) + chr(10))
