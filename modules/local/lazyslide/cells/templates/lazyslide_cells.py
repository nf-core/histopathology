#!/usr/bin/env python3

import base64
import json
import os
from html import escape
from importlib.metadata import version
from inspect import signature
from io import BytesIO
from pathlib import Path

os.environ.setdefault("HF_HOME", str(Path(".huggingface").resolve()))
os.environ.setdefault("HF_HUB_DISABLE_XET", "1")
os.environ.setdefault("HF_HUB_DISABLE_IMPLICIT_TOKEN", "0")
os.environ.setdefault("CELLPOSE_LOCAL_MODELS_PATH", str(Path(".cellpose").resolve()))

import matplotlib
import torch
import zarr
from lazyslide import open_wsi, seg
from lazyslide_models import MODEL_REGISTRY
from matplotlib.figure import Figure
from matplotlib.patches import Patch
from shapely.geometry import box
from spatialdata import SpatialData, read_zarr
from spatialdata._io import write_shapes
from zarr.storage import FsspecStore

matplotlib.use("Agg")

CELLPOSE_MODELS = {"cellpose", "classpose"}


def write_multiqc(
    filename, *, kind, section, description, sample, figure=None, note=""
):
    html = ""
    if figure is not None:
        output = BytesIO()
        figure.savefig(
            output, format="jpeg", dpi=110, pil_kwargs={"quality": 85, "optimize": True}
        )
        image = base64.b64encode(output.getvalue()).decode("ascii")
        alt = escape(f"{section} for {sample}", quote=True)
        html = (
            '<div class="mqc-custom-content-image">'
            f'<img src="data:image/jpeg;base64,{image}" alt="{alt}" /></div>'
        )
    if note:
        html += f"<p>{escape(note)}</p>"
    payload = {
        "id": Path(filename).stem.removesuffix("_mqc"),
        "parent_id": f"histopathology_{kind}",
        "parent_name": section,
        "parent_description": description,
        "section_name": sample,
        "plot_type": "image" if figure is not None else "html",
        "data": html,
    }
    Path(filename).write_text(json.dumps(payload), encoding="utf-8")


class InferenceOptions(torch.nn.Module):
    """Pass options to a checkpoint while keeping LazySlide's segment() implementation."""

    def __init__(self, checkpoint, options):
        super().__init__()
        self.checkpoint = checkpoint
        self.options = options

    def forward(self, image):
        return self.checkpoint(image, **self.options)


class DeviceCellpose(MODEL_REGISTRY["cellpose"]):
    """Set device and precision before Cellpose loads its weights."""

    def __init__(self, device, **options):
        from cellpose.models import CellposeModel

        self.model = CellposeModel(device=device, use_bfloat16=device.type == "cpu")
        self.eval_kwargs = options


class CudaNuLite(MODEL_REGISTRY["nulite"]):
    """Move the exported graph's device constants before converting it to a module."""

    def __init__(self, device, variant="H", magnification="20x"):
        from huggingface_hub import hf_hub_download
        from torch.export.passes import move_to_device_pass

        weights = hf_hub_download(
            "RendeiroLab/LazySlide-models", f"NuLite/NuLite_{variant}_exported.pt2"
        )
        self.model = move_to_device_pass(torch.export.load(weights), device).module()
        self.magnification = magnification


def check_options(name, options, accepted):
    if unknown := options.keys() - accepted:
        raise ValueError(
            f"Unsupported {name} options: {', '.join(sorted(unknown))}. "
            f"Accepted options: {', '.join(sorted(accepted))}."
        )


def load_model(name, device, options):
    if managed := options.keys() & {"device", "model_path", "token"}:
        raise ValueError(f"Segmentation options managed by the pipeline: {', '.join(sorted(managed))}.")

    if name == "instanseg" and options:
        # LazySlide 0.13 only passes keyword arguments to the constructor.
        segmenter = MODEL_REGISTRY[name]()
        arguments = {arg.name for arg in segmenter.model.forward.schema.arguments}
        reserved = {"self", "x", "args", "target_segmentation", "precomputed_seeds"}
        check_options(name, options, arguments - reserved)
        segmenter.model = InferenceOptions(segmenter.model, options)
        return segmenter

    if name == "cellpose":
        from cellpose.models import CellposeModel

        arguments = signature(CellposeModel.eval).parameters.keys()
        check_options(name, options, arguments - {"self", "x", "batch_size", "kwargs"})
        # The registry requests GPU placement and uses BF16 by default.
        if device.type == "cpu":
            override = torch.cuda.is_available() or torch.backends.mps.is_available()
        else:
            override = not torch.cuda.is_bf16_supported(including_emulation=False)
        if override:
            return DeviceCellpose(device, **options)

    if name == "nulite" and device.type == "cuda":
        return CudaNuLite(device, **options)

    return MODEL_REGISTRY[name](**options)


def instance_crop(wsi, shapes):
    # Center the crop on a detected instance so sparse slides still show a mask.
    center = shapes.geometry.iloc[len(shapes) // 2].representative_point()
    slide_height, slide_width = wsi.properties.shape
    width, height = min(512, slide_width), min(512, slide_height)
    x = max(0, min(int(center.x) - width // 2, slide_width - width))
    y = max(0, min(int(center.y) - height // 2, slide_height - height))
    indices = shapes.sindex.query(
        box(x, y, x + width, y + height), predicate="intersects"
    )
    return (
        wsi.reader.get_region(x, y, width, height),
        (x, x + width, y + height, y),
        shapes.iloc[indices],
        f"{len(shapes):,} instances slide-wide. Crop origin: x={x:,}, y={y:,} (level 0 pixels).",
    )


def plot_instances(image, extent, instances, class_colors=None):
    figure = Figure(figsize=(5, 5), layout="constrained")
    ax = figure.subplots()
    ax.imshow(
        image,
        extent=extent,
        origin="upper",
        interpolation="nearest",
    )
    if class_colors is None:
        palette = matplotlib.colormaps["tab20"].colors
        colors = [palette[index % len(palette)] for index in range(len(instances))]
    else:
        labels = instances["class"].astype("string").fillna("Unclassified")
        visible = {
            label: class_colors.get(label, "#757575") for label in sorted(set(labels))
        }
        colors = [visible[label] for label in labels]
        ax.legend(
            handles=[
                Patch(facecolor=color, label=label) for label, color in visible.items()
            ],
            loc="upper center",
            bbox_to_anchor=(0.5, -0.02),
            ncols=2,
            frameon=False,
        )
    instances.plot(ax=ax, color=colors, linewidth=0, alpha=0.45)
    ax.set(xlim=extent[:2], ylim=extent[2:])
    ax.set_axis_off()
    return figure


name = "${model}"
method_options = json.loads(${groovy.json.JsonOutput.toJson(groovy.json.JsonOutput.toJson(model_options))})
device = torch.device("${task.accelerator ? 'cuda' : 'cpu'}")
shape_key = "cells" if name in CELLPOSE_MODELS else "nuclei"
grid = read_zarr("tiles.zarr")
tile_spec = grid.attrs["tile_spec"].get("tiles")
shapes = {}

if tile_spec or method_options:
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError(
            "Segmentation requested CUDA, but no CUDA device is visible to the task."
        )
    torch.set_num_threads(int("${task.cpus}"))
    segmenter = load_model(name, device, method_options)

if tile_spec:
    slide = read_zarr("source.zarr")
    slide.shapes["tiles"] = grid.shapes["tiles"]
    tissue_key = tile_spec["tissue_name"]
    slide.shapes[tissue_key] = grid.shapes[tissue_key]
    slide.attrs["tile_spec"] = grid.attrs["tile_spec"]
    wsi = open_wsi(slide, image_key="wsi")
    seg.cells(
        wsi,
        model=segmenter,
        batch_size=1,
        device=device,
        amp=False,
        pbar=False,
        overlap_ownership=True,
        key_added=shape_key,
    )
    if shape_key in wsi.shapes:
        shapes[shape_key] = wsi.shapes[shape_key]

segmentation = {
    "model": name,
    "device": device.type,
    "weight_source": "cellpose" if name == "cellpose" else "lazyslide_registry",
    "instance_type": "model_defined" if shape_key == "cells" else "nucleus",
    "instance_count": len(shapes[shape_key]) if shapes else 0,
    "tile_spec": tile_spec,
}
if method_options:
    segmentation["method_options"] = method_options
spatial_data = SpatialData(shapes=shapes, attrs={"segmentation": segmentation})
output_path = Path("${prefix}.${model}.cells.zarr")
zarr_store = FsspecStore.from_url(str(output_path.resolve()), storage_options={"auto_mkdir": True})
root = zarr.create_group(store=zarr_store, zarr_format=3)
spatial_data.write_attrs(zarr_group=root)
for shape_name, output_shapes in spatial_data.shapes.items():
    shape_path = f"shapes/{shape_name}"
    root.require_group(shape_path)
    # SpatialData requires a local group handle for the GeoParquet sidecar.
    write_shapes(output_shapes, zarr.open_group(output_path / shape_path, mode="r+"))
zarr.consolidate_metadata(zarr_store)

instances = shapes.get(shape_key)
figure, note = (None, "No instances detected.")
if instances is not None and not instances.empty:
    original = open_wsi(read_zarr("original.zarr"), image_key="wsi")
    image, extent, cropped, note = instance_crop(original, instances)
    figure = plot_instances(image, extent, cropped)
    if "class" in cropped and instances["class"].notna().any():
        class_names = [
            label for label in segmenter.classes if label.casefold() != "background"
        ]
        palette = matplotlib.colormaps["tab20"].colors
        class_colors = dict(zip(class_names, (*palette[::2], *palette[1::2])))
        write_multiqc(
            "${prefix}.${model}.cell_types_mqc.json",
            kind="cell_types",
            section="Cell type segmentation",
            description="Instance masks colored by predicted cell type on crops of the original slides.",
            sample="${meta.id}" + f" · {name}",
            figure=plot_instances(image, extent, cropped, class_colors),
            note=note,
        )
write_multiqc(
    "${prefix}.${model}.cells_mqc.json",
    kind="segmentation",
    section="Segmentation masks",
    description="Cell or nucleus masks overlaid on detail crops from the original slides.",
    sample="${meta.id}" + f" · {name}",
    figure=figure,
    note=note,
)

packages = [
    "geopandas",
    "lazyslide",
    "lazyslide-models",
    "matplotlib",
    "spatialdata",
    "torch",
    "wsidata",
]
if name in CELLPOSE_MODELS:
    packages.append("cellpose")
versions = {package: version(package) for package in packages}
Path("versions.yml").write_text(json.dumps({"${task.process}": versions}) + chr(10))
