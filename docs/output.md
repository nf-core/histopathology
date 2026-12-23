# nf-core/histopathology: Output

## Output directories

Paths are relative to `--outdir`. The report and slide previews are published by default. Set `--save_intermediates` to also publish the stores in `01_preprocessing/`, `02_quality_control/`, and `05_embeddings/tiles/`. Nextflow still writes these stores to its work directory for use during the run. If you reuse an output directory, files from earlier runs remain in their original locations.

| Directory                             | Contents                                                                       |
| ------------------------------------- | ------------------------------------------------------------------------------ |
| `01_preprocessing/slides/`            | Ingested whole-slide images                                                    |
| `01_preprocessing/tissue_masks/`      | Tissue masks for each selected method                                          |
| `01_preprocessing/normalized_slides/` | Stain-normalized slides                                                        |
| `01_preprocessing/tiles/`             | Reference grids for tile QC and QuPath                                         |
| `02_quality_control/previews/`        | PNG overlays, score maps, and detail crops for visual review                   |
| `02_quality_control/slides/`          | GrandQC artifact maps                                                          |
| `02_quality_control/tiles/`           | Image metrics, FocusLiteNN, and PathProfilerQC scores                          |
| `03_segmentation/`                    | Segmented nuclei or cells and agreement scores                                 |
| `04_cell_types/`                      | CytoFormer classifications, composition, density, enrichment, and niches       |
| `05_embeddings/tiles/`                | Tile embeddings for each encoder                                               |
| `05_embeddings/slides/`               | Aggregated slide embeddings                                                    |
| `06_tissue_mapping/domains/`          | Tissue domain labels for each tile encoder                                     |
| `06_tissue_mapping/regions/`          | Connected regions from the selected domain map                                 |
| `07_cell_features/`                   | Cell or nucleus morphology and regional composition                            |
| `08_multiqc/`                         | MultiQC report, data, and plots                                                |
| `09_qupath/`                          | QuPath project with slides and preloaded objects when `--export_qupath` is set |
| `10_wsidata/`                         | One self-contained WSIData Zarr per slide                                      |
| `pipeline_info/`                      | Nextflow execution reports and run metadata                                    |

### Per-slide WSIData

The `slides` workflow output emits one `[meta, slide]` pair per sample. Each `slide` is a WSIData store published as `10_wsidata/<sample>.zarr`.

The store contains the original calibrated pyramid under `images["wsi"]` and results from the stages enabled for that slide, such as tissue masks, QC, nuclei, cell annotations, niches, morphology, embeddings, and tissue regions. Slide-level CSVs become tables with the CSV rows in `obs`, and slide embeddings keep their AnnData contents.

```python
from spatialdata import read_zarr
from wsidata import open_wsi

wsi = open_wsi(read_zarr("results/10_wsidata/<sample>.zarr"), image_key="wsi")
```

The merger reads the images, labels, points, shapes and tables present in each SpatialData fragment. The regular grid from `<sample>.tiles.zarr` keeps its `tiles` key. Other layers use names such as `nuclei__instanseg.cells` and `tiles__resnet50.embeddings`. Tables refer to the renamed layers and retain their instance IDs.

Look up a fragment by filename in `attrs["pipeline_outputs"]`. Its `elements` map records the original and merged layer names. For Zarr fragments, `attributes` also preserves the original store metadata.

The reference grid, tile QC, GrandQC, segmentation and tile embedding fragments record their requested `tile_grid` even if no tiles passed the tissue filter. The fields are `tile_px`, `mpp` (null for native resolution), `overlap` and `background_fraction`. The WSIData `tile_spec` describes the resulting grid when tiles exist. Tile IDs are local to each grid. Use the matching geometries for each embedding table.

```python
outputs = wsi.attrs["pipeline_outputs"]
grid = outputs["sample-1.resnet50.embeddings.zarr"]["attributes"]["tile_grid"]
```

### QuPath project

With `--export_qupath`, open `09_qupath/project.qpproj` in QuPath 0.7. The project includes one entry per input slide and an additional entry when stain normalization runs. Both entries show the same spatial results. The `images/` directory contains calibrated pyramidal OME-TIFFs, and `data/` contains the saved QuPath objects. Keep the whole directory together when sharing or moving it. If QuPath prompts to update the image paths after a move, accept its suggested paths.

Each slide includes the polygons from every selected segmentation model, tissue masks, GrandQC artifacts, tile QC, and tissue domains and regions when those stages produced results. The project groups detections by segmentation model. When CytoFormer runs, its predictions become the displayed classes, and the original classifications are stored in object metadata. Object measurements include available morphology, confidence, and QC scores. Niche and region assignments are available in object metadata. The `layers/` directory records object counts per slide and layer.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `08_multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

Use the [MultiQC](https://multiqc.info) report to compare slides and spot outliers. The report groups results by metric across slides. MultiQC exports the bar chart values, tables, and boxplot statistics as text files and in `multiqc_data/multiqc_data.json`.

- **Tissue masks** shows a stacked bar for each slide and method. Switch between area in mm² and percentage of the slide to compare tissue and background. The table also lists distinct regions and holes. Areas scale the detection grid to the calibrated slide dimensions. Diagonally touching tissue pixels form one region. Holes are enclosed background regions connected along pixel edges.
- **Pairwise tissue agreement** appears when you select two or more methods. It reports the Dice coefficient for each pair on the original detection grid. A score of 0 means no overlap and 1 means identical masks. Two empty masks score 1.
- **GrandQC artifacts** shows grouped bars for the percentage of the slide covered by each artifact class. The table gives the corresponding areas in mm² and percentages for folds, dark spots and foreign objects, pen markings, edges and air bubbles, and out-of-focus regions. Overlaps within a class count once. Classes can overlap, so percentages need not sum to 100%. Check the number of evaluated tiles. Zero tiles means GrandQC could not assess the slide.
- **Tile QC** reports the tile count for each slide and scoring method, with boxplots for brightness, contrast, sharpness, saturation, and FocusLiteNN focus.
- **PathProfilerQC** shows boxplots for diagnostic quality, visual cleanliness, staining issues, focus issues, tissue folding, and miscellaneous artifacts.
- **Stain normalization** reports the mean absolute change in RGB channel values (0–255) across all full-resolution pixels, including unchanged background. The boxplot shows the same measure for each reference tile. Overlapping tiles each contribute one value. Slides without tissue show `Applied = 0` and have no change estimate.

Each tile boxplot uses finite scores only. The box shows the first quartile, median, and third quartile. Whiskers extend to the minimum and maximum. A slide with no finite scores for a metric has no box for that metric.

When enabled, downstream analyses add segmentation agreement heatmaps, cell-type composition and density, neighborhood enrichment, niche counts and composition, tissue region counts and area, and cell morphology and regional composition. Tissue domain maps are available separately.

### Slide previews

Open `02_quality_control/previews/` to inspect lossless PNGs for individual slides. Filenames start with the sample ID and identify the method or model. For example, `<sample>.otsu.tissue.png` shows the Otsu mask, `<sample>.grandqc.png` shows artifact locations, and `<sample>.tileqc.png` shows spatial score maps. Each map uses its observed range and averages scores where tiles overlap.

Optional stages add paired original and normalized thumbnails, segmentation and cell-type crops, CytoFormer predictions, niche maps and representative crops, and tissue domain and region overlays. Stages that need detections or finite scores omit their previews when none are available. Previews are published independently of `--save_intermediates`.

### CytoFormer cell types

Find the classified instances in `04_cell_types/<sample>.<segmentation_model>.cytoformer.zarr`. Each store preserves the source `nuclei` or `cells` polygons and adds `cytoformer_cell_type` and `cytoformer_probability` to the shapes layer. The `cell_typing` metadata records the organ, checkpoint revision, device, and instance count.

### Cell-type composition and density

Find one CSV per slide and segmentation model under `04_cell_types/`. CytoFormer adds a separate CSV with `.cytoformer.cell_type_composition.csv` in the filename. Each CSV contains the total instance count and one row per observed class. Instances without a class appear under **Unclassified**. Proportions use all detected instances as the denominator and appear as fractions in CSV and percentages in MultiQC.

Density divides the instance count by the area of the primary tissue mask in mm². The pipeline counts foreground pixels at full resolution and converts their area using the original slide's pixel size. The CSV records the tissue method and area. Proportion is blank when no instances were detected, and density is blank when the tissue area is zero.

### Cell-type neighborhood enrichment

Find per-pair results in `04_cell_types/<sample>.<model>.cell_neighborhoods.csv`. CytoFormer results include `.cytoformer` after the segmentation model. Each row records the number of undirected edges for one class pair and Squidpy's enrichment z-score. Positive scores indicate more neighboring pairs than expected under shuffled labels, and negative scores indicate fewer. The MultiQC heatmaps use a fixed color range from −5 to +5. The CSV preserves the full scores.

The graph uses classified instance centroids in microns. The CSV records when a result has fewer than two classes, no edges within the radius, or no variation under permutation. Undefined scores are blank.

### Spatial cell niches

Find one SpatialData store per slide and cell-typing method at `04_cell_types/<sample>.<model>.cell_niches.zarr`. CytoFormer filenames include `.cytoformer` after the segmentation model. The store preserves the original polygons. The linked `cell_niches` table contains one row per classified instance. It records the predicted cell type, niche, and number of classified neighbors. Each column in `X` gives the proportion of neighbors of one cell type. Instance centroids in `obsm["spatial"]` use level-0 slide pixels.

Instances without classified neighbors have an unassigned niche and a zero profile. Slides without classified instances have no niche table. The MultiQC table shows zero assigned instances when no niches can be formed. Niche labels and colors are fitted independently for each slide and cell-typing method. Each representative crop centers on the instance with the closest profile to its niche's mean profile.

### Segmentation agreement

Find per-slide scores in `03_segmentation/<sample>.segmentation_agreement.csv`. The CSV records both directions of each comparison, self-comparisons, instance counts, and the number of matches.

- **Foreground Dice and IoU** compare the areas covered by each method's polygons on the slide.
- **Instance F1, precision, and recall** count one-to-one matches with polygon IoU of at least 0.5. Matching maximizes the number of eligible pairs first and then their summed IoU. Rows are the reference methods and columns are the comparison methods.
- **Mean matched IoU** averages the IoUs of the accepted pairs.

Undefined scores appear as blank cells in the heatmaps and empty fields in the CSV.

### Tile encoder weights

For prepared encoders, the tile embedding fragment records the Hugging Face repository and pinned commit in `tile_embeddings.source.repo` and `tile_embeddings.source.revision`. Use `--save_model_dir` to export newly downloaded weights as `<model>/<revision>/` for [reuse across runs](usage.md#reusing-tile-encoder-weights). The default analysis outputs and `--save_intermediates` exclude weights.

### Slide embeddings

Find one AnnData file per slide, tile encoder, and aggregation method in `05_embeddings/slides/<sample>.<tile_encoder>.<method>.slide_embedding.h5ad`. `X` contains one row for the slide. `uns['slide_embedding']` records the sample ID, tile encoder, method, and number of input tiles. `uns['tile_spec']` records the grid when tiles are available. A slide with no eligible tiles has zero rows and a tile count of zero.

### Tissue domain maps

Find one SpatialData store per slide and tile encoder at `06_tissue_mapping/domains/<sample>.<tile_encoder>.tissue_domains.zarr`. Each tile polygon keeps its original `tile_id` and has a `domain` label. The `tissue_domains` metadata records the clustering resolution and the number of tiles and domains.

The pipeline smooths tile embeddings over neighboring grid positions in the same tissue piece and clusters the smoothed features with LazySlide. Domain labels and colors are assigned independently for each slide and encoder. Slides without eligible tiles produce an empty store and no preview.

### Tissue regions and cell features

Find the regions in `06_tissue_mapping/regions/<sample>.<tile_encoder>.tissue_regions.zarr`. Each connected polygon has a slide-local `region_id`, a domain label, a tissue area in mm², and the area it shares with other regions. The tissue area used for density excludes overlaps. Region boundaries follow the primary tissue contours used for tiling.

Find morphology in `07_cell_features/<sample>.<model>.cell_features.zarr`. CytoFormer filenames include `.cytoformer` after the segmentation model. The linked `cell_features` table preserves the original instance IDs and records area in µm², perimeter in µm, and unitless circularity and solidity. Invalid polygons retain their IDs and have missing measurements. MultiQC compares the distributions by predicted class and shows the number of valid measurements for each class.

With regions enabled, the table records the region covering each instance's representative point. Points in multiple regions are marked **Ambiguous**, and points outside the regions or from invalid geometries are **Unassigned**. The corresponding `*.region_composition.csv` reports counts, proportions, and instances per mm² by region and predicted class, with a separate breakdown by niche when available. Proportions use the instance count for the region or assignment status. Densities are blank for ambiguous and unassigned instances and for regions with zero usable tissue area.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
