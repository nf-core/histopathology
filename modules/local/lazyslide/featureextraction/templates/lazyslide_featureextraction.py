#!/usr/bin/env python3

import json
import os
from importlib.metadata import version
from inspect import Parameter, signature
from pathlib import Path

# LazySlide's named loaders request the default branch. Resolve it to our
# pinned files in a task-local Hub cache before importing any Hub clients.
source = json.loads(r"""${source_json}""")
if source:
    hub = Path(".huggingface/hub").resolve()
    repo = hub / ("models--" + source["repo"].replace("/", "--"))
    (repo / "refs").mkdir(parents=True)
    (repo / "refs/main").write_text(source["revision"])
    (repo / "snapshots").mkdir()
    (repo / "snapshots" / source["revision"]).symlink_to(Path("weights").resolve(), target_is_directory=True)
    os.environ.update(
        HF_HOME=str(hub.parent),
        HF_HUB_CACHE=str(hub),
        HF_HUB_OFFLINE="1",
        TRANSFORMERS_OFFLINE="1",
        HF_HUB_DISABLE_IMPLICIT_TOKEN="1",
    )
else:
    os.environ.setdefault("HF_HOME", str(Path(".huggingface").resolve()))
os.environ.setdefault("HF_HUB_DISABLE_XET", "1")
os.environ.setdefault("HF_HUB_DISABLE_IMPLICIT_TOKEN", "0")
os.environ.setdefault("TORCH_HOME", str(Path(".torch").resolve()))

import torch
import zarr
from anndata.io import write_elem
from lazyslide import open_wsi, tl
from lazyslide_models import MODEL_REGISTRY, list_models
from spatialdata import SpatialData, read_zarr
from spatialdata._io import write_shapes
from spatialdata._io.format import CurrentTablesFormat
from spatialdata.models import TableModel, get_table_keys
from zarr.storage import FsspecStore

name = "${model}"
device = "${task.accelerator ? 'cuda' : 'cpu'}"
method_options = json.loads(r"""${options_json}""")
managed = {
    "wsi", "model", "model_path", "model_name", "jit", "token", "transform", "device",
    "tile_key", "key_added", "return_features", "dense",
}
accepted = {
    name for name, param in signature(tl.feature_extraction).parameters.items()
    if param.kind in (Parameter.POSITIONAL_OR_KEYWORD, Parameter.KEYWORD_ONLY)
} - managed
if unknown := method_options.keys() - accepted:
    raise ValueError(f"Unsupported tile embedding options for {name}: {', '.join(sorted(unknown))}.")
options = {"batch_size": int("${batch}"), "pbar": False, **method_options}
if type(options["batch_size"]) is not int or options["batch_size"] < 1:
    raise ValueError("Tile embedding batch_size must be a positive integer.")
encoder_class = MODEL_REGISTRY.get(name)
if name != "resnet50" and (
    name not in list_models("vision") + list_models("multimodal")
    or not callable(getattr(encoder_class, "encode_image", None))
):
    raise ValueError(f"Unsupported tile embedding model: {name}")
grid = read_zarr("tiles.zarr")
tile_count = len(grid.shapes.get("tiles", ()))
tables = {}

if tile_count:
    slide = read_zarr("source.zarr")
    slide.shapes.update(grid.shapes)
    slide.attrs["tile_spec"] = grid.attrs["tile_spec"]
    wsi = open_wsi(slide, image_key="wsi")
    torch.set_num_threads(int("${task.cpus}"))
    encoder = "resnet50.a1_in1k" if name == "resnet50" else name
    key = f"{name}_tiles"
    # Hugging Face reads HF_TOKEN from the task environment. Passing it to
    # the timm-backed registry models would save it to disk via login().
    tl.feature_extraction(
        wsi,
        model=encoder,
        tile_key="tiles",
        key_added=key,
        device=device,
        **options,
    )
    tables[key] = wsi.tables[key]

attrs = {
    **grid.attrs,
    "tile_embeddings": {
        "model": name,
        "weight_source": "timm" if name == "resnet50" else "lazyslide_registry",
        "device": device,
        "tile_count": tile_count,
    },
}
if source:
    attrs["tile_embeddings"]["source"] = source
if method_options:
    attrs["tile_embeddings"]["method_options"] = method_options
spatial_data = SpatialData(shapes=dict(grid.shapes), tables=tables, attrs=attrs)
output_path = Path("${prefix}.${model}.embeddings.zarr")
zarr_store = FsspecStore.from_url(str(output_path.resolve()), storage_options={"auto_mkdir": True})
root = zarr.create_group(store=zarr_store, zarr_format=3)
spatial_data.write_attrs(zarr_group=root)
for shape_name, output_shapes in spatial_data.shapes.items():
    shape_path = f"shapes/{shape_name}"
    root.require_group(shape_path)
    # SpatialData requires a local group handle for the GeoParquet sidecar.
    write_shapes(output_shapes, zarr.open_group(output_path / shape_path, mode="r+"))
for table_name, output_table in spatial_data.tables.items():
    tables_group = root.require_group("tables")
    write_elem(tables_group, table_name, output_table)
    table_region, table_region_key, table_instance_key = (
        get_table_keys(output_table) if TableModel.ATTRS_KEY in output_table.uns else (None, None, None)
    )
    tables_group[table_name].attrs.update(
        {
            "spatialdata-encoding-type": "ngff:regions_table",
            "region": table_region,
            "region_key": table_region_key,
            "instance_key": table_instance_key,
            "version": CurrentTablesFormat().spatialdata_format_version,
        }
    )
zarr.consolidate_metadata(zarr_store)

packages = ("lazyslide", "lazyslide-models", "spatialdata", "timm", "torch", "wsidata")
versions = {package: version(package) for package in packages}
Path("versions.yml").write_text(json.dumps({"${task.process}": versions}) + chr(10))
