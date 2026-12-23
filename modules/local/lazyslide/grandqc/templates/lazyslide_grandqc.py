#!/usr/bin/env python3

import json
import os
from importlib.metadata import version
from pathlib import Path

os.environ.setdefault("HF_HOME", str(Path(".huggingface").resolve()))
os.environ.setdefault("HF_HUB_DISABLE_XET", "1")

import matplotlib
import matplotlib.pyplot as plt
import shapely
import zarr
from spatialdata import SpatialData, read_zarr
from spatialdata._io import write_shapes
from zarr.storage import FsspecStore

matplotlib.use("Agg")


def detect_artifacts(wsi, tiles, variant):
    import torch
    from lazyslide import seg
    from lazyslide_models.segmentation import GrandQCArtifact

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
    from lazyslide import pl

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


# LazySlide's artifact detector excludes the background and normal tissue classes.
ARTIFACTS = ("Fold", "Dark spot & Foreign Object", "PenMarking", "Edge & Air Bubble", "Out of Focus")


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


def report_artifacts(prefix, sample, regions, tile_count, height, width, mpp):
    areas = artifact_metrics(regions, height, width, mpp)
    parent = {"parent_id": "histopathology_slide_qc", "parent_name": "GrandQC artifacts"}
    coverage = {
        **parent,
        "id": "histopathology_slide_qc_coverage",
        "section_name": "Artifact coverage",
        "description": "Classes can overlap. Percentages refer to the full slide and need not add up to 100%.",
        "plot_type": "bargraph",
        "pconfig": {
            "id": "histopathology_slide_qc_coverage_plot",
            "title": "Artifact coverage",
            "hide_zero_cats": False,
            "ylab": "Slide area (%)",
            "stacking": "group",
            "cpswitch": False,
        },
        "data": {sample: {category: areas[f"{category} (%)"] for category in ARTIFACTS}},
    }
    table = {
        **parent,
        "id": "histopathology_slide_qc_areas",
        "section_name": "Artifact area by class",
        "description": "Overlapping regions of the same class count once within the slide bounds. Zero evaluated tiles means no assessment.",
        "plot_type": "table",
        "pconfig": {
            "id": "histopathology_slide_qc_areas_plot",
            "title": "Artifact area by class",
            "no_violin": True,
        },
        "headers": {
            "Tiles evaluated": {"title": "Tiles evaluated", "format": "{:,.0f}"},
            **{column: {"title": column, "format": "{:.4g}"} for column in areas},
        },
        "data": {sample: {"Tiles evaluated": tile_count, **areas}},
    }
    Path(f"{prefix}.slide_qc_coverage_mqc.json").write_text(json.dumps(coverage, allow_nan=False))
    Path(f"{prefix}.slide_qc_areas_mqc.json").write_text(json.dumps(table, allow_nan=False))


if __name__ == "__main__":
    from lazyslide import open_wsi

    variant = "${variant}"
    slide = read_zarr("source.zarr")
    wsi = open_wsi(slide, image_key="wsi")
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

    report_artifacts(
        "${prefix}",
        "${meta.id}",
        shapes.get("artifacts"),
        tile_count,
        *wsi.properties.shape,
        float(slide.attrs["ingestion"]["mpp"]),
    )
    figure = plot_artifacts(wsi, shapes.get("artifacts"), variant)
    figure.savefig("${prefix}.grandqc.png", dpi=110)

    versions = {
        name: version(name)
        for name in (
            "lazyslide",
            "lazyslide-models",
            "matplotlib",
            "shapely",
            "spatialdata",
            "wsidata",
        )
    }
    Path("versions.yml").write_text(json.dumps({"${task.process}": versions}) + chr(10))
