#!/usr/bin/env python3

import json
from dataclasses import asdict
from importlib.metadata import version
from math import ceil
from pathlib import Path

import dask
import matplotlib
import numpy as np
import zarr
from matplotlib.figure import Figure
from spatialdata import SpatialData, read_zarr
from spatialdata._io import write_image
from xarray import DataTree
from zarr.storage import FsspecStore

matplotlib.use("Agg")

PREVIEW_EDGE = 640


def thumbnail(image):
    levels = (
        [node.image for node in image.children.values()]
        if isinstance(image, DataTree)
        else [image]
    )
    edge = next(
        (
            level
            for level in levels
            if max(level.sizes["y"], level.sizes["x"]) <= PREVIEW_EDGE
        ),
        levels[-1],
    )
    step = ceil(max(edge.sizes["y"], edge.sizes["x"]) / PREVIEW_EDGE)
    return (
        edge.isel(y=slice(None, None, step), x=slice(None, None, step))
        .transpose("y", "x", "c")
        .data.compute()
    )


IMAGE = "wsi"
TISSUE = "wsi_tissue"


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


def report_normalization(prefix, sample, applied, normalized):
    parent = {"parent_id": "histopathology_normalization", "parent_name": "Stain normalization"}
    row = {"Applied": int(applied), "Tiles": 0, "Mean absolute RGB change": None}
    if applied:
        original = zarr.open_group("source.zarr", mode="r")
        tiles = read_zarr("tiles.zarr").shapes.get("tiles")
        bounds = tiles.geometry.bounds.to_numpy() if tiles is not None else np.empty((0, 4))
        mean, changes = stain_difference(level_zero(original), level_zero(normalized), bounds)
        row.update({"Mean absolute RGB change": mean, "Tiles": len(changes)})
        if changes.size:
            stats = dict(
                zip(
                    ("min", "q1", "median", "q3", "max"),
                    np.percentile(changes, [0, 25, 50, 75, 100]).tolist(),
                )
            )
            stats["mean"] = float(changes.mean())
            tile_plot = {
                **parent,
                "id": "histopathology_normalization_tiles",
                "section_name": "Mean absolute RGB change per tile",
                "plot_type": "boxplot",
                "pconfig": {
                    "id": "histopathology_normalization_tiles_plot",
                    "title": "Mean absolute RGB change per tile",
                    "ylab": "Mean absolute RGB change",
                },
                "data": {sample: stats},
            }
            Path(f"{prefix}.normalization_tiles_mqc.json").write_text(json.dumps(tile_plot, allow_nan=False))
    slide_table = {
        **parent,
        "id": "histopathology_normalization_slide",
        "section_name": "Slide color change",
        "description": "Mean absolute channel difference over all level-0 pixels (0–255). Applied is 0 when normalization was skipped.",
        "plot_type": "table",
        "pconfig": {
            "id": "histopathology_normalization_slide_plot",
            "title": "Slide color change",
            "no_violin": True,
        },
        "headers": {
            "Applied": {"title": "Applied", "format": "{:.0f}"},
            "Tiles": {"title": "Tiles", "format": "{:,.0f}"},
            "Mean absolute RGB change": {"title": "Mean absolute RGB change", "format": "{:.4g}"},
        },
        "data": {sample: row},
    }
    Path(f"{prefix}.normalization_slide_mqc.json").write_text(json.dumps(slide_table, allow_nan=False))


if __name__ == "__main__":
    from squidpy.experimental import im

    slide = read_zarr("source.zarr")
    mask = read_zarr("tissue.zarr")
    slide.labels[TISSUE] = mask.labels[TISSUE]
    has_tissue = mask.attrs["tissue_detection"]["has_tissue"]
    method = "${method}"
    prefix = "${prefix}"
    fit_reference = json.loads("${fit_reference}")

    with dask.config.set(scheduler="threads", num_workers=int("${task.cpus}")):
        if fit_reference:
            if not has_tissue:
                raise ValueError(
                    "The reference slide '${sample_id}' has no detected tissue."
                )
            fit = im.fit_stain_reference(slide, image_key=IMAGE, method=method)
            record = {"reference_sample": "${sample_id}", "fit": asdict(fit)}
            Path(f"{prefix}.stain_reference.json").write_text(
                json.dumps(record, default=np.ndarray.tolist, allow_nan=False) + chr(10)
            )
        else:
            record = json.loads(Path("reference.json").read_text())
            fit = im.StainFit(**record["fit"])
            if fit.method != method:
                raise ValueError(
                    f"The reference was fitted for {fit.method}, expected {method}."
                )
            original = slide.images[IMAGE]
            image = original
            if has_tissue:
                fit.transform(
                    slide,
                    image_key=IMAGE,
                    image_key_added="normalized",
                    output_dtype=np.uint8,
                )
                image = slide.images["normalized"]
            else:
                record["skip_reason"] = "no_tissue"
            attrs = {**slide.attrs, "normalization": {"method": method, **record}}
            output = f"{prefix}.normalized.zarr"
            output_path = Path(output)
            zarr_store = FsspecStore.from_url(str(output_path.resolve()), storage_options={"auto_mkdir": True})
            root = zarr.create_group(store=zarr_store, zarr_format=3)
            SpatialData(attrs=attrs).write_attrs(zarr_group=root)
            # SpatialData.write() does not expose raster storage options.
            write_image(
                image,
                root.require_group(f"images/{IMAGE}"),
                IMAGE,
                storage_options={"chunks": (256, 256), "shards": (2048, 2048)},
            )
            zarr.consolidate_metadata(zarr_store)
            report_normalization(prefix, "${sample_id}", has_tissue, root)
            original_preview = thumbnail(original)
            normalized_preview = (
                thumbnail(read_zarr(output_path).images[IMAGE]) if has_tissue else original_preview
            )
            figure = Figure(figsize=(9, 4.5), layout="constrained")
            axes = figure.subplots(1, 2)
            labels = (
                "Original",
                f"Normalized ({method})" if has_tissue else "Original retained",
            )
            for ax, preview, title in zip(
                axes, (original_preview, normalized_preview), labels
            ):
                ax.imshow(preview)
                ax.set_title(title)
                ax.set_axis_off()
            figure.savefig(f"{prefix}.normalized.png", dpi=110)

    versions = {name: version(name) for name in ("matplotlib", "numpy", "squidpy", "spatialdata", "zarr")}
    Path("versions.yml").write_text(json.dumps({"${task.process}": versions}) + chr(10))
