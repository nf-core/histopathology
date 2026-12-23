# nf-core/histopathology: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/histopathology/usage](https://nf-co.re/histopathology/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

<!-- TODO nf-core: Add documentation about anything specific to running your pipeline. For general topics, please point to (and add to) the main nf-core website. -->

## Samplesheet input

Pass a CSV file to `--input` with one row per slide. Give each slide a unique sample ID.

| Column   | Description                                                                                                      |
| -------- | ---------------------------------------------------------------------------------------------------------------- |
| `sample` | Sample ID used to name the output files.                                                                         |
| `slide`  | Path to a TIFF, Aperio SVS, JPEG, or Zeiss CZI slide.                                                            |
| `scene`  | Zero-based scene index for a CZI. Leave it blank for TIFF, SVS, JPEG, or a single-scene CZI.                     |
| `mpp`    | Pixel size in microns. Supply it for JPEG. For TIFF, SVS, and CZI, leave it blank to use the source calibration. |

See the [example samplesheet](../assets/samplesheet.csv).

The pipeline uses WSIData to read CZI with pylibCZI, TIFF and SVS with TiffSlide, and JPEG with Bio-Formats. Set `--save_intermediates` to publish a self-contained `<sample>.zarr` to `<OUTDIR>/01_preprocessing/slides/`. The store contains the RGB image under the `wsi` key. Its attributes record the pixel calibration and the original CZI scene origin when applicable. The pylibCZI reader fills gaps in a CZI scene with black pixels.

Set `--export_qupath` to generate a native QuPath project under `<OUTDIR>/09_qupath/`. Open `project.qpproj` in QuPath 0.7 to review the slides with the spatial results already loaded. This option works independently of `--save_intermediates` and adds an OME-TIFF copy of each exported image. See the [QuPath output description](output.md#qupath-project).

When normalization and `--save_intermediates` are enabled, the pipeline publishes `<sample>.normalized.zarr` to `<OUTDIR>/01_preprocessing/normalized_slides/`. Reopen either slide store with WSIData. Ingested images, tissue masks, and normalized images use 2048 × 2048 pixel Zarr v3 shards with 256 × 256 pixel chunks. Use a fresh `--outdir` when replacing older, unsharded outputs.

```python
from spatialdata import read_zarr
from wsidata import open_wsi

wsi = open_wsi(read_zarr("sample.normalized.zarr"), image_key="wsi")
```

## Stain normalization

To enable stain normalization, set `--stain_reference` to a sample ID from the samplesheet. Omit it to skip normalization. Reinhard is the default method. Set `--stain_normalization macenko` or `--stain_normalization vahadane` to use another method.

By default, LazySlide detects tissue once per slide using Otsu thresholding on color saturation. Tiling and stain normalization use the resulting binary `wsi_tissue` label. Set `--save_intermediates` to publish the Otsu mask to `<OUTDIR>/01_preprocessing/tissue_masks/<sample>.tissue.zarr`.

The pipeline fits the selected reference slide once and uses it to normalize every slide in the samplesheet, including the reference itself. Squidpy uses the precomputed masks to estimate stain statistics from tissue and preserve the background. Each normalized Zarr records the method, reference sample, and fitted statistics in its attributes. Slides with no detected tissue retain their original pixels.

## Tiling and quality control

Set `--tissue_segmentation_method` to one or more comma-separated methods. Choose `otsu` (the default), `entropy`, `grandqc-tissue`, `hest-tissue-segmentation`, or `pathprofiler`. The first method supplies the mask for normalization, tiling, and downstream analysis. MultiQC compares coverage, region counts, and holes for every selected method. Selecting two or more methods also enables pairwise Dice comparisons. Inspect the [PNG previews](output.md#slide-previews) in `<OUTDIR>/02_quality_control/previews/`. The learned methods use the slide's pixel size from the file metadata or samplesheet.

Tile QC, stain change measurements, and QuPath share a reference grid. It defaults to 256 × 256 pixels at the slide's native resolution with no overlap. Change this grid with `--tile_px`, `--tile_mpp`, and `--tile_overlap`. With `--save_intermediates`, the pipeline publishes only the reference grid to `<OUTDIR>/01_preprocessing/tiles/<sample>.tiles.zarr`.

The pipeline reads the [model requirements](../assets/model_requirements.json) before scheduling tasks. For each slide it builds each distinct combination of tile size, resolution, overlap and maximum background fraction once, even across stages. Native resolution stays distinct from an explicit MPP. The default background limit for reference, segmentation and embedding grids is 30% (`--tile_background_fraction 0.3`). GrandQC allows 100% background. Supply slides calibrated at the finest requested resolution or finer. For example, 0.25 µm/px slides can supply 0.5 µm/px tiles, but the reverse requires upsampling.

The pipeline measures brightness, contrast, sharpness, and saturation on the original slide tiles. The [MultiQC report](output.md#multiqc) summarizes tile score distributions, GrandQC artifact areas, and the change in RGB values when normalization runs. With `--save_intermediates`, find `<sample>.tileqc.zarr`, `<sample>.focuslitenn.zarr`, and `<sample>.pathprofilerqc.zarr` in `<OUTDIR>/02_quality_control/tiles/`. The same flag publishes `<sample>.grandqc.zarr` to `<OUTDIR>/02_quality_control/slides/`. FocusLiteNN, PathProfilerQC, and GrandQC load their default model weights through LazySlide.

GrandQC defaults to `7x`. Use `--grandqc_variant` to select `5x`, `7x`, or `10x`. GrandQC uses 512 × 512 tiles with 50% overlap at 2 µm/px for `5x`, 1.5 µm/px for `7x`, or 1 µm/px for `10x`.

## Nucleus and cell segmentation

Set `--segmentation_model instanseg` to segment nuclei. Segmentation uses the normalized slides when you supply a stain reference and the ingested slides when you omit it. Use a comma-separated list such as `--segmentation_model instanseg,nulite` to run several methods on each slide. The default is `none`.

| Model       | Instance polygons                           | Tile size    |
| ----------- | ------------------------------------------- | ------------ |
| `instanseg` | Nuclei                                      | 512 × 512 px |
| `cellpose`  | Objects detected by the Cellpose checkpoint | 256 × 256 px |
| `classpose` | Instances with cell-type labels             | 256 × 256 px |
| `nulite`    | Nuclei with cell-type labels                | 256 × 256 px |
| `histoplus` | Nuclei with cell-type labels                | 224 × 224 px |

The registry defaults to 0.5 µm/px with 12.5% overlap for these models. Set `--segmentation_mpp` to change the resolution for all selected segmenters. A [per-model grid](#overriding-a-model-grid) takes precedence over that setting. Choose a grid compatible with the checkpoint. For example, `--tile_px 512 --tile_mpp 0.5 --tile_overlap 0.125` shares the grid between InstanSeg and tile QC at the default segmentation resolution.

InstanSeg, Cellpose, Classpose, and NuLite load public weights on the compute worker. By default, Classpose uses the CoNIC checkpoint, which expects 0.5 µm/px.

For HistoPLUS, request access on the [model page](https://huggingface.co/Owkin-Bioptimus/histoplus) and store a Hugging Face read token with access to the repository as the `HF_TOKEN` [Nextflow secret](https://docs.seqera.io/nextflow/secrets). By default, LazySlide downloads the 20× checkpoint on the compute worker.

For AWS Batch, launch through Seqera Platform with the secret configured in the workspace.

Find results in `<OUTDIR>/03_segmentation/<sample>.<model>.cells.zarr`. The `nuclei` or `cells` shapes are in the slide coordinate system. Each store records the model, weight source, device, tile specification, and instance count. A slide with zero detections has an instance count of zero and no shapes layer.

### GPU acceleration

Add the `gpu` profile to your container profile, for example `-profile docker,gpu`. The segmentation process requests one NVIDIA GPU and uses the CUDA 13.0 environment. Use a compatible NVIDIA driver on the execution host. On AWS Batch, configure a GPU-capable queue for processes with the `process_gpu` label.

### CytoFormer cell typing

Set `--cytoformer_organ` to classify the instances produced by each selected segmentation model. For example, `--segmentation_model instanseg --cytoformer_organ breast` classifies InstanSeg nuclei with the breast model head. Select the organ that applies to all slides in the run. CytoFormer crops a 56 µm field of view around each instance centroid on the original H&E image.

To restrict cell typing to specific segmenters, pass a comma-separated subset of `--segmentation_model` to `--annotate_segmentations`. For example, `--segmentation_model instanseg,nulite,histoplus --cytoformer_organ heart --annotate_segmentations instanseg` runs all three segmenters and applies CytoFormer only to InstanSeg detections.

Request access on Hugging Face and set the `HF_TOKEN` Nextflow secret to a read token with access. By default, each task with detected instances downloads the 2.7 GB checkpoint. Set `HF_HOME` to a shared cache visible and writable from the tasks to reuse the download. Add the `gpu` profile for CUDA inference. [CytoFormer checkpoint](https://huggingface.co/zhihuanglab/CytoFormer)

### Cell-type neighborhoods

Set `--cell_neighborhood_radius_um` to enable Squidpy neighborhood enrichment for each slide and model. For example, `--segmentation_model classpose --cell_neighborhood_radius_um 30` connects classified instances whose centroids are within 30 µm. Choose a radius that matches the spatial scale of your analysis. CytoFormer predictions, when enabled, produce a separate result for each source segmenter.

Squidpy shuffles the predicted labels across the fixed graph. Set `--cell_neighborhood_permutations` to change the default of 1,000 shuffles.

The prebuilt neighborhood container targets AMD64. The module also provides a locked ARM64 environment.

### Spatial cell niches

Set `--cell_niche_radius_um` to map local mixes of predicted cell types. For example, `--segmentation_model nulite --cell_niche_radius_um 30` clusters cells by the types of their neighbors within 30 µm. The analysis runs independently for each slide and cell-typing method. It supports native Classpose, NuLite, and HistoPLUS classes and runs separately on CytoFormer predictions when enabled. Set `--cell_niche_resolution` to adjust the Leiden clustering resolution from its default of 0.5.

## Tile embeddings

Set `--embedding_model resnet50` to generate one feature vector per tissue tile. To run several encoders, pass a comma-separated list such as `--embedding_model uni,uni2,gigapath-flash`. Embedding extraction is disabled by default and can run independently of cell segmentation.

Standalone encoders use non-overlapping tiles at 0.5 µm/px by default. The registry specifies the following extraction sizes.

| Tile encoders                                                                                           | Tile size    |
| ------------------------------------------------------------------------------------------------------- | ------------ |
| `h-optimus-0`, `h-optimus-1`, `h0-mini`, `quiltnet-b16`, `quiltnet-b16-pmb`, `quiltnet-b32`, `resnet50` | 224 × 224 px |
| `conceptclip`, `musk`                                                                                   | 384 × 384 px |
| `conch_v1.5`, `medsiglip`, `titan`                                                                      | 448 × 448 px |
| Other supported tile encoders                                                                           | 256 × 256 px |

H-optimus, QuiltNet and ResNet50 previously used 256 px. Changing the extraction size changes the field of view and can change tile counts and embeddings. To reproduce the previous grid, set `grid.tile_px` to 256 for the affected encoder. Model preprocessing still runs after extraction. In particular, ResNet50 A1 resizes and center-crops even when given a 224 px tile.

Embedding extraction uses the normalized slide when you supply a stain reference and the ingested slide when you omit it. Set `--embedding_batch_size` to change the default batch size of 16. Add the `gpu` profile for CUDA inference.

ResNet50 A1 loads through timm. Other encoders use [LazySlide’s model registry](https://lazyslide.readthedocs.io/en/v0.13.0/avail_models.html). For gated weights, request access to the model and set the `HF_TOKEN` [Nextflow secret](https://docs.seqera.io/nextflow/secrets) for downloads.

Registry keys supported by `--embedding_model`:

- **Vision** — `chief`, `conch-madeleine`, `crisp`, `crown`, `ctranspath`, `genbio-pathfm`, `gigapath`, `gigapath-flash`, `gpfm`, `h-optimus-0`, `h-optimus-1`, `h0-mini`, `hibou-b`, `hibou-l`, `lunit-bt`, `lunit-dino-s8`, `lunit-dino-s8-moozy`, `lunit-dino-s16`, `lunit-mocov2`, `lunit-swav`, `mascaret`, `midnight`, `mstar`, `open-midnight`, `path_orchestra`, `phaet`, `phikon`, `phikonv2`, `rudolfv2`, `rudolfv2-b`, `rudolfv2-s`, `uni`, `uni2`, `virchow`, `virchow2`.
- **Image branches of multimodal encoders** — `biomedclip`, `conceptclip`, `conch`, `conch_v1.5`, `keep`, `medsiglip`, `musk`, `omiclip`, `plip`, `quiltnet-b16`, `quiltnet-b16-pmb`, `quiltnet-b32`, `titan`.

Set `--save_intermediates` to publish tile embeddings to `<OUTDIR>/05_embeddings/tiles/<sample>.<model>.embeddings.zarr`. Each store contains the tile geometries and a linked AnnData table named `<model>_tiles`. The table contains one row per tile, with a `tile_id` that identifies its geometry. Slides without eligible tiles produce a store with a tile count of zero.

### Reusing tile encoder weights

The pipeline downloads each [pinned tile encoder revision](../assets/model_requirements.json) once and shares its files across slides. This includes `resnet50`, `uni`, `uni2`, `virchow`, `virchow2`, `gigapath`, `gigapath-flash`, `h-optimus-0`, `h-optimus-1`, `h0-mini`, `mstar`, `path_orchestra` and all six `lunit-*` encoders. The two `lunit-dino-s8` variants share a checkpoint but apply different preprocessing. Other tile encoders still use LazySlide's online loaders and may download weights per slide.

To save new downloads outside the analysis results, choose a directory accessible only to users allowed to use those weights.

```bash
nextflow run nf-core/histopathology -profile docker --input slides.csv --outdir results \
    --embedding_model resnet50,lunit-bt --save_model_dir /shared/models
```

On subsequent runs, point `--model_dir` at the library. The pipeline reads `<model>/<revision>/` and checks the required filenames and byte sizes. A missing revision triggers a download. An incomplete directory produces an error. Use `--offline` to require local weights for every selected tile encoder, including those selected by learned slide methods.

```bash
nextflow run nf-core/histopathology -profile docker --input more-slides.csv --outdir more-results \
    --embedding_model resnet50,lunit-bt --model_dir /shared/models --offline
```

Only the selected files enter each extraction task. Adding a sibling model or revision leaves existing extraction inputs unchanged for `-resume`. Keep the same input paths when resuming. Switching from downloaded files in the work directory to a saved copy changes their paths.

Prepared tile encoders run without a Hugging Face token or network access during extraction. The pipeline option `--offline` covers tile encoder weights only. Other stages, including GrandQC, learned slide aggregation and cell annotation, can still require network access or credentials. Nextflow's separate `-offline` option controls Nextflow itself.

## Slide embeddings

Set `--slide_embedding_method` to one or more comma-separated methods. For example, `--embedding_model resnet50 --slide_embedding_method mean,median,max` pools each feature across the slide's tiles. Aggregation is disabled by default.

Learned methods select their paired tile encoder and non-overlapping grid automatically. For example, `--slide_embedding_method mean,titan` produces both a mean-pooled and a TITAN embedding from the same CONCH v1.5 tile features. Pooling runs on all tile encoders selected by either flag.

| Learned method | Paired tile encoder   | Tile size | Resolution |
| -------------- | --------------------- | --------- | ---------- |
| `chief`        | `chief`               | 256 px    | 1.0 µm/px  |
| `madeleine`    | `conch-madeleine`     | 256 px    | 1.0 µm/px  |
| `moozy`        | `lunit-dino-s8-moozy` | 224 px    | 0.5 µm/px  |
| `prism`        | `virchow`             | 224 px    | 0.5 µm/px  |
| `titan`        | `titan` (CONCH v1.5)  | 512 px    | 0.5 µm/px  |

When you select a paired tile encoder explicitly as well, the pipeline extracts its features once at the learned method's grid settings. Request access to any gated tile or slide models and set the `HF_TOKEN` Nextflow secret. Slide aggregation runs on CPU.

## Method-specific options

To tune individual methods, add their keyword arguments to the corresponding options map in a YAML file and pass it with `-params-file`. Select the methods with the existing pipeline parameters.

```yaml
segmentation_options:
  instanseg:
    seed_threshold: 0.45
    min_size: 12
  classpose:
    cellprob_threshold: -0.2
classification_options:
  cytoformer:
    batch_size: 8
tile_embedding_options:
  resnet50:
    batch_size: 32
  uni:
    batch_size: 4
slide_embedding_options:
  titan:
    compile: true
```

- **Segmentation** uses the loaded checkpoint's inference keywords for InstanSeg, Cellpose evaluation keywords for Cellpose, and LazySlide model constructor keywords for Classpose, NuLite, and HistoPLUS.
- **Classification** uses `classification_options.cytoformer.batch_size` (default 16). If you previously set `--batch-size` through `ext.args`, move that value to your params file as shown above.
- **Tile embedding** uses [LazySlide feature extraction keywords](https://lazyslide.readthedocs.io/en/stable/api/_autogen/lazyslide.tl.feature_extraction.html). Use `load_kws` for encoder-loading options accepted by the backend. The method's `batch_size` overrides `--embedding_batch_size`.
- **Slide embedding** uses [LazySlide feature aggregation keywords](https://lazyslide.readthedocs.io/en/stable/api/_autogen/lazyslide.tl.feature_aggregation.html), such as `compile` for a learned encoder. The mean, median, and max pooling methods take no options.

The pipeline manages task inputs, outputs, device, and credentials. Each inference task receives only its own method's keyword arguments and records them in its output metadata. When resuming, a change to one method's options invalidates that method's tasks and downstream tasks that consume the changed outputs.

### Overriding a model grid

Set `grid` under a selected model in `segmentation_options` or `tile_embedding_options`. Supply any subset of `tile_px` (positive integer), `mpp` (positive µm/px), `overlap` (0 to less than 1) and `background_fraction` (0 to 1 inclusive). Omitted fields retain their defaults. The pipeline removes `grid` before passing the other options to the model.

This params file shares a 512 px grid between InstanSeg and ResNet50 while keeping QuiltNet on its default grid.

```yaml
segmentation_model: instanseg
segmentation_options:
  instanseg:
    grid:
      mpp: 0.5
embedding_model: resnet50,quiltnet-b32
tile_embedding_options:
  resnet50:
    grid:
      tile_px: 512
      overlap: 0.125
    batch_size: 8
```

A learned slide encoder fixes the grid for its paired tile encoder. For example, `--slide_embedding_method titan` selects 512 px even if you also request `--embedding_model titan`. A conflicting override fails before tiling. Pooling uses each encoder's selected grid.

### Sources for the model requirements

The [registry](../assets/model_requirements.json) stores extraction settings separately from model transforms. The [registry schema](../assets/schema_model_requirements.json) is checked by pre-commit and CI.

- [H-optimus-0](https://huggingface.co/bioptimus/H-optimus-0) specifies 224 px at 0.5 µm/px. The [H-optimus family](https://github.com/rendeirolab/lazyslide-models/blob/v0.1.0/src/lazyslide_models/vision/h_optimus.py) and [QuiltNet variants](https://github.com/rendeirolab/lazyslide-models/blob/v0.1.0/src/lazyslide_models/multimodal/quiltnet.py) use 224 px transforms. [ResNet50 A1](https://huggingface.co/timm/resnet50.a1_in1k/blob/main/config.json) uses a 224 px input and a crop fraction of 0.95. The 0.5 µm/px setting for QuiltNet and ResNet50 is a pipeline default.
- The [LazySlide Models multimodal registrations](https://github.com/rendeirolab/lazyslide-models/tree/v0.1.0/src/lazyslide_models/multimodal) specify minimum sizes for ConceptCLIP, MUSK, MedSigLIP and the TITAN/CONCH v1.5 aliases. The remaining standalone encoders retain the pipeline's 256 px fallback.
- Learned slide pairings follow the [vision](https://github.com/rendeirolab/lazyslide-models/tree/v0.1.0/src/lazyslide_models/vision) and [multimodal](https://github.com/rendeirolab/lazyslide-models/tree/v0.1.0/src/lazyslide_models/multimodal) registrations. Their extraction grids preserve the [pipeline's paired encoder settings](https://github.com/nf-core/histopathology/blob/d4f839d64ff4553aed87aa1b73a9204e7c66967c/workflows/histopathology.nf#L225-L241).
- The segmenters retain the [pipeline's default checkpoint sizes and overlap](https://github.com/nf-core/histopathology/blob/d4f839d64ff4553aed87aa1b73a9204e7c66967c/subworkflows/local/segmentation/main.nf#L19-L30). Check the [segmentation implementations](https://github.com/rendeirolab/lazyslide-models/tree/v0.1.0/src/lazyslide_models/segmentation) before switching checkpoint variants. [LazySlide's artifact detector](https://github.com/rendeirolab/LazySlide/blob/v0.13.0/src/lazyslide/segmentation/_artifact.py) defines the GrandQC resolutions. Its overlap and background limit follow the [pipeline QC settings](https://github.com/nf-core/histopathology/blob/d4f839d64ff4553aed87aa1b73a9204e7c66967c/subworkflows/local/qc/main.nf#L26-L29).

## Tissue domain maps

Set `--tissue_domain_resolution` to enable tissue domain maps. For example, `--embedding_model resnet50 --tissue_domain_resolution 0.3` clusters the ResNet50 tile embeddings for each slide. The pipeline maps every selected tile encoder, including encoders selected by learned slide aggregation methods. Higher Leiden resolutions generally produce finer partitions.

## Tissue regions and cell features

Set `--cell_region_domain_model` to select one of the tile encoders used for tissue domain mapping. The pipeline merges adjacent tiles from the same domain into regions and clips them to the primary tissue mask. The following settings also measure the NuLite nuclei and summarize their composition within each region.

```bash
--embedding_model resnet50 --tissue_domain_resolution 0.3 --cell_region_domain_model resnet50 --segmentation_model nulite
```

Set `--cell_features` with at least one segmentation model to measure instance morphology on its own. With tissue regions enabled, morphology and regional composition run for every segmentation model and for each enabled CytoFormer classification. If spatial cell niches are also enabled, the regional summaries include niche counts and densities for the corresponding predictions.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/histopathology --input ./samplesheet.csv --stain_reference example_tiff --outdir ./results -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/histopathology -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/histopathology
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/histopathology releases page](https://github.com/nf-core/histopathology/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

For CPU runs from a local checkout, use the generated config for your container engine to select prebuilt ARM64 images where available.

```bash
nextflow -c conf/containers_docker_arm64.config run . -profile docker --input samplesheet.csv --outdir results
```

For Singularity or Apptainer, use `-c conf/containers_singularity_https_arm64.config` with `-profile singularity` or `-profile apptainer`.
Omit these configs when using the `gpu` profile because they override the CUDA images with CPU images.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
