#!/usr/bin/env python3

import argparse
import base64
import json
import os
import shlex
from html import escape
from importlib.metadata import version
from io import BytesIO
from pathlib import Path

os.environ.setdefault("HF_HOME", str(Path(".huggingface").resolve()))
os.environ.setdefault("ALHENA_CACHE", str(Path(os.environ["HF_HOME"]) / "alhena"))
os.environ.setdefault("HF_HUB_DISABLE_XET", "1")
os.environ.setdefault("MPLBACKEND", "Agg")

import torch
import zarr
from anndata.io import write_elem
from lazyslide import open_wsi, tl
from lazyslide_models.cell_annotation import CytoFormer
from matplotlib import colormaps
from matplotlib.figure import Figure
from matplotlib.patches import Patch
from shapely.geometry import box
from spatialdata import read_zarr
from spatialdata._io import write_shapes
from spatialdata._io.format import CurrentTablesFormat
from spatialdata.models import TableModel, get_table_keys
from zarr.storage import FsspecStore


def plot_classes(wsi, instances, classes, label_column):
    center = instances.geometry.iloc[len(instances) // 2].representative_point()
    slide_height, slide_width = wsi.properties.shape
    width, height = min(512, slide_width), min(512, slide_height)
    x = max(0, min(int(center.x) - width // 2, slide_width - width))
    y = max(0, min(int(center.y) - height // 2, slide_height - height))
    positions = instances.sindex.query(
        box(x, y, x + width, y + height), predicate="intersects"
    )
    visible = instances.iloc[positions]
    if len(classes) > 20:
        cmap = colormaps["gist_rainbow"].resampled(len(classes))
        palette = cmap(range(len(classes)))
    else:
        palette = colormaps["tab20" if len(classes) > 10 else "tab10"].colors
    colors = dict(zip(classes, palette))

    figure = Figure(figsize=(5, 5), layout="constrained")
    ax = figure.subplots()
    ax.imshow(
        wsi.reader.get_region(x, y, width, height),
        extent=(x, x + width, y + height, y),
        interpolation="nearest",
    )
    if not visible.empty:
        visible_labels = visible[label_column]
        visible.plot(
            ax=ax, color=[colors[label] for label in visible_labels], linewidth=0, alpha=0.45
        )
        ax.legend(
            handles=[
                Patch(facecolor=colors[label], label=label)
                for label in sorted(visible_labels.unique())
            ],
            loc="upper center",
            bbox_to_anchor=(0.5, -0.02),
            ncols=2,
            frameon=False,
        )
    ax.set(xlim=(x, x + width), ylim=(y + height, y))
    ax.set_axis_off()

    output = BytesIO()
    figure.savefig(output, format="jpeg", dpi=110, pil_kwargs={"quality": 85})
    return base64.b64encode(output.getvalue()).decode("ascii")


def write_multiqc(prefix, sample, source_model, classifier, title, count, classified, image):
    name = f"{sample} · {source_model} · {title}"
    if image is None:
        html = "<p>No instances classified.</p>" if count else "<p>No instances detected.</p>"
    else:
        alt = escape(f"Cell types for {name}", quote=True)
        html = (
            '<div class="mqc-custom-content-image">'
            f'<img src="data:image/jpeg;base64,{image}" alt="{alt}" /></div>'
            f"<p>{classified:,} of {count:,} instances classified slide-wide.</p>"
        )
    payload = {
        "id": f"{prefix}.{classifier}",
        "parent_id": "histopathology_cell_types",
        "parent_name": "Cell type segmentation",
        "parent_description": "Instance masks colored by predicted cell type on crops of the original slides.",
        "section_name": name,
        "plot_type": "image" if image is not None else "html",
        "data": html,
    }
    Path(f"{prefix}.{classifier}_mqc.json").write_text(json.dumps(payload), encoding="utf-8")


def write_output(segmentation, output_path):
    zarr_store = FsspecStore.from_url(
        str(output_path.resolve()), storage_options={"auto_mkdir": True}
    )
    root = zarr.create_group(store=zarr_store, zarr_format=3)
    segmentation.write_attrs(zarr_group=root)
    for shape_name, output_shapes in segmentation.shapes.items():
        shape_path = f"shapes/{shape_name}"
        root.require_group(shape_path)
        # SpatialData requires a local group handle for the GeoParquet sidecar.
        write_shapes(output_shapes, zarr.open_group(output_path / shape_path, mode="r+"))
    for table_name, table in segmentation.tables.items():
        tables_group = root.require_group("tables")
        write_elem(tables_group, table_name, table)
        region, region_key, instance_key = (
            get_table_keys(table) if TableModel.ATTRS_KEY in table.uns else (None, None, None)
        )
        tables_group[table_name].attrs.update(
            {
                "spatialdata-encoding-type": "ngff:regions_table",
                "region": region,
                "region_key": region_key,
                "instance_key": instance_key,
                "version": CurrentTablesFormat().spatialdata_format_version,
            }
        )
    zarr.consolidate_metadata(zarr_store)


def main():
    classifier = "${classifier}"
    tissue = json.loads(${groovy.json.JsonOutput.toJson(groovy.json.JsonOutput.toJson(tissue))})
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-size", type=int, default=16)
    if classifier == "alhena":
        parser.add_argument("--axis", choices=("lineage_v1", "compartment_v1"), default="lineage_v1")
    args = vars(parser.parse_args(shlex.split(${groovy.json.JsonOutput.toJson(task.ext.args ?: '')})))
    method_options = json.loads(${groovy.json.JsonOutput.toJson(groovy.json.JsonOutput.toJson(method_options))})
    if unknown := method_options.keys() - args.keys():
        parser.error(f"Unsupported {classifier} options: {', '.join(sorted(unknown))}.")
    options = args | method_options
    batch_size = options.pop("batch_size")
    if type(batch_size) is not int or batch_size < 1:
        parser.error(f"{classifier} batch_size must be a positive integer.")
    if classifier == "alhena" and options["axis"] not in ("lineage_v1", "compartment_v1"):
        parser.error("ALHENA axis must be lineage_v1 or compartment_v1.")

    prefix = "${prefix}"
    segmentation = read_zarr("${instances}")
    source_model = segmentation.attrs["segmentation"]["model"]
    shape_key = "nuclei" if "nuclei" in segmentation.shapes else "cells"
    instances = segmentation.shapes.get(shape_key)
    count = len(instances) if instances is not None else 0
    device = "${task.accelerator ? 'cuda' : 'cpu'}"
    table_key = "cell_annotation"
    label_column = f"{classifier}_cell_type"
    is_cytoformer = classifier == "cytoformer"
    method_name = "CytoFormer" if is_cytoformer else "ALHENA"
    method_label = f"{method_name} ({tissue})" if is_cytoformer else f"{method_name} ({tissue}, {options['axis']})"
    typing = {
        "model": classifier,
        "display_name": method_label,
        "device": device,
        "instance_count": count,
        **({"organ": tissue, "checkpoint_revision": CytoFormer.checkpoint_revision}
           if is_cytoformer else {"tissue": tissue, "axis": options["axis"]}),
    }
    if method_options:
        typing["method_options"] = method_options

    image = None
    classified = 0
    if count:
        if device == "cuda" and not torch.cuda.is_available():
            raise RuntimeError(f"{method_name} requested CUDA, but no CUDA device is visible.")
        torch.set_num_threads(int("${task.cpus}"))
        wsi = open_wsi(read_zarr("original.zarr"), image_key="wsi")
        wsi.shapes[shape_key] = instances
        tl.annotate_cells(
            wsi,
            classifier,
            shapes_key=shape_key,
            key_added=table_key,
            device=device,
            batch_size=batch_size,
            model_kwargs={"organ": tissue} if is_cytoformer else {"tissue": tissue, **options},
        )
        table = wsi.tables[table_key]
        segmentation.tables[table_key] = table
        typing["table"] = table_key
        labels = table.obs.set_index("instance_id").reindex(instances.index)
        if is_cytoformer:
            # Keep CytoFormer's original fields for consumers that read the shapes.
            instances[label_column] = labels["label"].astype(object)
            instances["cytoformer_probability"] = labels["score"]
        annotated = labels["label"].notna()
        classified = int(annotated.sum())
        if classified:
            preview = instances.loc[annotated].assign(**{label_column: labels.loc[annotated, "label"]})
            classes = table.uns["cell_annotation"]["classes"]
            image = plot_classes(wsi, preview, classes, label_column)

    segmentation.attrs["cell_typing"] = typing
    write_output(segmentation, Path(f"{prefix}.{classifier}.zarr"))
    write_multiqc(prefix, "${meta.id}", source_model, classifier, method_label, count, classified, image)
    packages = ("lazyslide", "lazyslide-models", "torch", "spatialdata")
    versions = {name: version(name) for name in packages}
    if is_cytoformer:
        versions["CytoFormer"] = CytoFormer.checkpoint_revision
    else:
        versions["alhena"] = version("alhena")
    Path("versions.yml").write_text(json.dumps({"${task.process}": versions}) + chr(10))


if __name__ == "__main__":
    main()
