#!/usr/bin/env python3

import json
import os
from importlib.metadata import version
from pathlib import Path

os.environ.setdefault("HF_HOME", str(Path(".huggingface").resolve()))
os.environ.setdefault("HF_HUB_DISABLE_XET", "1")

import matplotlib
import matplotlib.pyplot as plt
import torch
import zarr
from lazyslide import open_wsi, pl, seg
from lazyslide_models.segmentation import GrandQCArtifact
from spatialdata import SpatialData, read_zarr
from spatialdata._io import write_shapes
from zarr.storage import FsspecStore

matplotlib.use("Agg")


def detect_artifacts(wsi, tiles, variant):
    wsi.shapes["tiles"] = tiles.shapes["tiles"]
    wsi.attrs["tile_spec"] = tiles.attrs["tile_spec"]
    torch.set_num_threads(int("${task.cpus}"))
    seg.artifact(
        wsi,
        tile_key="tiles",
        model=GrandQCArtifact(variant=variant),
        variant=variant,
        device="cpu",
        pbar=False,
    )
    return wsi.shapes.get("artifacts")


def plot_artifacts(wsi, artifact_regions, variant):
    figure, ax = plt.subplots(figsize=(6, 5), layout="constrained")
    viewer = pl.WSIViewer(
        wsi, in_bounds=False, img_bytes_limit=640 * 640 * 3, target_dpi=110
    )
    viewer.add_image()
    viewer.title = f"GrandQC {variant}"
    if artifact_regions is not None and not artifact_regions.empty:
        viewer.add_polygons("artifacts", color_by="class", alpha=0.55, linewidth=0)
    viewer.show(ax=ax, axis="off")
    return figure


variant = "${variant}"
wsi = open_wsi(read_zarr("source.zarr"), image_key="wsi")
tiles = read_zarr("tiles.zarr")
tile_grid = tiles.shapes.get("tiles")
tile_count = len(tile_grid) if tile_grid is not None else 0
shapes = {}
counts = {}
if tile_count:
    artifacts = detect_artifacts(wsi, tiles, variant)
    if artifacts is not None:
        shapes["artifacts"] = artifacts
        counts = artifacts["class"].value_counts().to_dict()

attrs = {
    "tile_grid": tiles.attrs.get("tile_grid"),
    "grandqc": {
        "variant": variant,
        "tile_count": tile_count,
        "artifact_regions": counts,
    }
}
spatial_data = SpatialData(shapes=shapes, attrs=attrs)
output_path = Path("${prefix}.grandqc.zarr")
zarr_store = FsspecStore.from_url(str(output_path.resolve()), storage_options={"auto_mkdir": True})
root = zarr.create_group(store=zarr_store, zarr_format=3)
spatial_data.write_attrs(zarr_group=root)
for shape_name, output_shapes in spatial_data.shapes.items():
    shape_path = f"shapes/{shape_name}"
    root.require_group(shape_path)
    # SpatialData requires a local group handle for the GeoParquet sidecar.
    write_shapes(output_shapes, zarr.open_group(output_path / shape_path, mode="r+"))
zarr.consolidate_metadata(zarr_store)

figure = plot_artifacts(wsi, shapes.get("artifacts"), variant)
figure.savefig("${prefix}.grandqc.jpg", dpi=110, pil_kwargs={"quality": 85, "optimize": True})

versions = {
    name: version(name)
    for name in (
        "lazyslide",
        "lazyslide-models",
        "matplotlib",
        "spatialdata",
        "wsidata",
    )
}
Path("versions.yml").write_text(json.dumps({"${task.process}": versions}) + chr(10))
