# nf-core/histopathology: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of nf-core/histopathology, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- [#7](https://github.com/nf-core/histopathology/issues/7) Resolve tile grids from a bundled model registry, share matching grids across stages, and record each grid in the slide metadata. Segmentation and tile embedding options now accept per-model grid overrides.
- [#9](https://github.com/nf-core/histopathology/issues/9) Download each supported tile encoder revision once per run. Reuse saved weights with `--model_dir`, export new downloads with `--save_model_dir` and require local tile encoder weights with `--offline`.

### `Changed`

- [#8](https://github.com/nf-core/histopathology/issues/8) Compare tissue masks, GrandQC artifact areas, tile score distributions, and stain changes across slides with MultiQC bar charts, tables, and boxplots. PNG previews, including tissue domain maps, now live in `02_quality_control/previews/`.
- H-optimus, QuiltNet and ResNet50 use 224 px tiles by default. Set `grid.tile_px` to 256 for these encoders to recover the previous field of view.

### `Fixed`

### `Dependencies`

### `Deprecated`
