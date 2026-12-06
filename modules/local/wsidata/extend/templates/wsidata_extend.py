#!/usr/bin/env python3
"""Extend an ingested slide while preserving its on-disk image pyramid."""

import json
from importlib.metadata import version
from pathlib import Path
from shutil import copytree

import anndata as ad
import numpy as np
import pandas as pd
import zarr
from anndata.io import read_elem, write_elem
from spatialdata._io import write_table
from spatialdata.models import TableModel

ELEMENTS = ("images", "labels", "points", "shapes", "tables")


def relink_table(table, names):
    region = table.attrs.get("region")
    if region is None:
        return

    renamed_region = (
        names[region] if isinstance(region, str) else [names[name] for name in region]
    )
    column = table["obs"][table.attrs["region_key"]]
    if column.attrs.get("encoding-type") == "categorical":
        write_elem(
            column,
            "categories",
            np.array([names[name] for name in read_elem(column["categories"])]),
        )
    else:
        write_elem(
            table["obs"],
            table.attrs["region_key"],
            np.array([names[name] for name in read_elem(column)]),
        )
    write_elem(table["uns"][TableModel.ATTRS_KEY], "region", renamed_region)
    table.attrs["region"] = renamed_region


def reserve_name(used, name, source):
    if name.casefold() in used:
        raise ValueError(f"{source} would overwrite the slide element {name!r}.")
    used.add(name.casefold())


def extend_spatial_store(output, source, namespace, kind, used, tile_specs):
    incoming = zarr.open_group(source, mode="r", use_consolidated=False)
    if incoming.metadata.zarr_format != 3:
        raise ValueError(f"Expected a SpatialData Zarr v3 store at {source}.")
    attrs = incoming.attrs.asdict()
    parts = {
        group: [name for name, _ in incoming[group].groups()]
        for group in ELEMENTS
        if group in incoming
    }
    names = {
        name: name if kind == "tiles" else f"{name}__{namespace}"
        for elements in parts.values()
        for name in elements
    }

    for group, elements in parts.items():
        dest = output.require_group(group)
        for name in elements:
            target = names[name]
            reserve_name(used, target, source)
            copytree(source / group / name, Path(output.store.root) / group / target)
            if group == "tables":
                relink_table(dest[target], names)

    for name, spec in attrs.get("tile_spec", {}).items():
        if name in names:
            spec = spec.copy()
            tissue = spec.get("tissue_name")
            if tissue in names:
                spec["tissue_name"] = names[tissue]
            tile_specs[names[name]] = spec
    return {
        "attributes": attrs,
        "elements": {
            group: {name: names[name] for name in elements}
            for group, elements in parts.items()
        },
    }


def extend_slide(original, destination, sample, sources):
    copytree(original, destination)
    output = zarr.open_group(destination, mode="r+", use_consolidated=False)
    if output.metadata.zarr_format != 3 or "images/wsi" not in output:
        raise ValueError(
            "Expected an ingested Zarr v3 slide with an images/wsi pyramid."
        )

    used = {
        name.casefold()
        for group in ELEMENTS
        if group in output
        for name in output[group]
    }
    tile_specs = output.attrs.get("tile_spec", {}).copy()
    provenance = {}
    for entry in sources:
        source = Path(entry["path"])
        kind = entry["kind"]
        namespace = source.stem.removeprefix(f"{sample}.")
        if source.name in provenance:
            raise ValueError(f"Multiple products named {source.name!r} for {sample}.")

        if source.suffix == ".zarr":
            details = extend_spatial_store(
                output, source, namespace, kind, used, tile_specs
            )
        else:
            reserve_name(used, namespace, source)
            if source.suffix == ".h5ad":
                table = ad.read_h5ad(source)
            elif source.suffix == ".csv":
                rows = pd.read_csv(source, keep_default_na=False, na_values=[""])
                rows.index = rows.index.astype(str)
                table = ad.AnnData(obs=rows)
            else:
                raise ValueError(f"Unsupported slide product: {source}.")
            write_table(
                table,
                output.require_group("tables"),
                namespace,
                convert_strings_to_categoricals=True,
            )
            details = {"elements": {"tables": {source.name: namespace}}}

        provenance[source.name] = {"kind": kind, **details}

    if tile_specs:
        output.attrs["tile_spec"] = tile_specs
    output.attrs["pipeline_outputs"] = provenance
    zarr.consolidate_metadata(output.store)


if __name__ == "__main__":
    ad.settings.allow_write_nullable_strings = True
    extend_slide(
        Path("original.zarr"),
        Path("${prefix}.zarr"),
        "${meta.id}",
        json.loads(r"""${source_spec}"""),
    )
    versions = {name: version(name) for name in ("spatialdata", "anndata", "zarr")}
    Path("versions.yml").write_text(json.dumps({"${task.process}": versions}) + chr(10))
