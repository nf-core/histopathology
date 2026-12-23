"""Exercise QC scripts on synthetic slides with deterministic model outputs.

Run from the pipeline root with python -m unittest tests/test_qc_metrics.py.
"""

import json
import os
import runpy
import unittest
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import MagicMock, patch

import geopandas as gpd
import numpy as np
from shapely import box
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, Labels2DModel, ShapesModel

MODULES = Path(__file__).resolve().parents[1] / "modules/local"


def run_template(module, **params):
    name = module.replace("/", "_")
    script = (MODULES / module / "templates" / f"{name}.py").read_text()
    values = {"meta.id": "slide", "prefix": "slide", "task.process": name.upper(), "task.cpus": 1, **params}
    for key, value in values.items():
        script = script.replace("${" + key + "}", str(value))
    if "${" in script:
        raise ValueError(f"Unresolved Nextflow parameter in {name}")
    Path("task.py").write_text(script)
    runpy.run_path("task.py", run_name="__main__")


def report(metric, row="slide"):
    return json.loads(Path(f"slide.{metric}_mqc.json").read_text())["data"][row]


def write_slide(pixels, mpp=1):
    image = Image2DModel.parse(pixels)
    SpatialData(images={"wsi": image}, attrs={"ingestion": {"mpp": mpp}}).write("source.zarr")
    return image


def write_tiles(bounds):
    tiles = ShapesModel.parse(gpd.GeoDataFrame(geometry=[box(*b) for b in bounds]))
    SpatialData(shapes={"tiles": tiles}, attrs={"tile_spec": {}}).write("tiles.zarr")


class TestMetrics(unittest.TestCase):
    def setUp(self):
        workdir = self.enterContext(TemporaryDirectory())
        self.enterContext(chdir(workdir))
        self.enterContext(patch.dict(os.environ))

    def fake_models(self, library, *dependencies):
        models = {name: MagicMock() for name in (library, *dependencies)}
        self.enterContext(patch.dict("sys.modules", models))
        self.enterContext(patch("importlib.metadata.version", return_value="0.0.0"))
        return models[library]

    def test_regions_and_enclosed_holes(self):
        write_slide(np.arange(3 * 6 * 8, dtype=np.uint8).reshape(3, 6, 8), mpp=1000)
        lazy = self.fake_models("lazyslide")
        # The first two polygons meet at one corner. The third is separate.
        lazy.open_wsi.return_value.shapes = {
            "tissues": gpd.GeoDataFrame(
                geometry=[box(1, 1, 4, 4).difference(box(2, 2, 3, 3)), box(4, 4, 6, 6), box(7, 4, 8, 6)]
            )
        }
        run_template("lazyslide/findtissues", method="otsu", mask_prefix="slide.otsu")
        row = report("otsu.tissue_metrics", "slide · otsu")
        self.assertEqual((row["Regions"], row["Holes"]), (2, 1))
        self.assertAlmostEqual(row["Tissue (mm²)"], 14)
        self.assertAlmostEqual(row["Non-tissue (mm²)"], 34)
        self.assertAlmostEqual(row["Tissue (%)"], 100 * 14 / 48)

    def test_pairwise_dice_for_partial_overlap_and_empty_masks(self):
        Path("masks").mkdir()
        for method, mask in {"a": [1, 1], "b": [0, 1], "c": [0, 0], "d": [0, 0]}.items():
            np.savez(f"masks/{method}.npz", mask=[mask], method=method, slide_shape=(1, 2), mpp=0.5)
        run_template("custom/tissueagreement")
        scores = json.loads(Path("slide.tissue_agreement_mqc.json").read_text())["data"]
        self.assertEqual(len(scores), 6)
        self.assertAlmostEqual(scores["slide · a vs b"]["Dice"], 2 / 3)
        self.assertEqual(scores["slide · a vs c"]["Dice"], 0)
        self.assertEqual(scores["slide · c vs d"]["Dice"], 1)

    def test_agreement_rejects_incompatible_masks(self):
        Path("masks").mkdir()
        np.savez("masks/a.npz", mask=[[1]], method="a", slide_shape=(1, 2), mpp=0.5)
        with self.assertRaisesRegex(ValueError, "at least two"):
            run_template("custom/tissueagreement")
        np.savez("masks/b.npz", mask=[[1, 0]], method="b", slide_shape=(1, 2), mpp=0.5)
        with self.assertRaisesRegex(ValueError, "detection grid"):
            run_template("custom/tissueagreement")
        np.savez("masks/b.npz", mask=[[1]], method="a", slide_shape=(1, 2), mpp=0.5)
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            run_template("custom/tissueagreement")

    def test_clip_and_union_artifacts_within_each_class(self):
        write_slide(np.zeros((3, 10, 10), dtype=np.uint8))
        write_tiles([(0, 0, 10, 10)])
        regions = gpd.GeoDataFrame(
            {"class": ["Fold", "Fold", "Out of Focus"]},
            geometry=[box(-2, 0, 5, 5), box(3, 0, 7, 5), box(0, 2, 10, 8)],
        )
        lazy = self.fake_models("lazyslide", "lazyslide_models.segmentation", "torch")
        wsi = lazy.open_wsi.return_value
        wsi.properties.shape = (10, 10)
        wsi.shapes = {"artifacts": ShapesModel.parse(regions)}
        run_template("lazyslide/grandqc", variant="7x")
        row = report("slide_qc_areas")
        self.assertAlmostEqual(row["Fold (mm²)"], 35e-6)
        self.assertEqual(row["Fold (%)"], 35)
        self.assertEqual(row["Out of Focus (%)"], 60)
        self.assertEqual(row["PenMarking (%)"], 0)

    def normalize(self, original, normalized, bounds):
        write_slide(original)
        if bounds:
            write_tiles(bounds)
        else:
            SpatialData().write("tiles.zarr")
        mask = Labels2DModel.parse(np.ones(original.shape[1:], dtype=np.uint8))
        SpatialData(labels={"wsi_tissue": mask}, attrs={"tissue_detection": {"has_tissue": True}}).write(
            "tissue.zarr"
        )
        Path("reference.json").write_text('{"fit":{"method":"reinhard"}}')
        fit = self.fake_models("squidpy.experimental").im.StainFit.return_value
        fit.method = "reinhard"

        def transform(slide, **kwargs):
            slide.images["normalized"] = Image2DModel.parse(normalized)

        fit.transform.side_effect = transform
        run_template("squidpy/normalize", fit_reference="false", method="reinhard", sample_id="slide")

    def test_unchanged_slide_without_tiles(self):
        image = np.zeros((3, 12, 16), dtype=np.uint8)
        self.normalize(image, image, [])
        self.assertEqual(
            report("normalization_slide"), {"Applied": 1, "Tiles": 0, "Mean absolute RGB change": 0}
        )
        self.assertFalse(Path("slide.normalization_tiles_mqc.json").exists())

    def test_stain_change_on_overlapping_tiles_across_blocks(self):
        original, normalized = np.random.default_rng(37).integers(256, size=(2, 3, 17, 2057), dtype=np.uint8)
        bounds = [(0, 0, 2057, 17), (2042, 4, 2054, 11), (2046, 4, 2049, 7), (2056, 16, 2057, 17)]
        self.normalize(original, normalized, bounds)
        expected = np.abs(original.astype(float) - normalized)
        self.assertAlmostEqual(report("normalization_slide")["Mean absolute RGB change"], expected.mean())
        tiles = [expected[:, y:b, x:r].mean() for x, y, r, b in bounds]
        stats = report("normalization_tiles")
        self.assertAlmostEqual(stats["mean"], np.mean(tiles))
        np.testing.assert_allclose(
            [stats[k] for k in ("min", "q1", "median", "q3", "max")],
            np.percentile(tiles, [0, 25, 50, 75, 100]),
        )

    def test_boxplot_ignores_nonfinite_scores(self):
        image = write_slide(np.zeros((3, 32, 32), dtype=np.uint8))
        write_tiles([(i, 1, i + 1, 3) for i in range(7)])
        lazy = self.fake_models(
            "lazyslide", "torch", "lazyslide_models", "lazyslide_models.tile_prediction.cv_features"
        )
        wsi = lazy.open_wsi.return_value
        wsi.properties.shape = (32, 32)
        wsi.images = {"wsi": image}
        wsi.shapes = {}

        def score(slide, *args, **kwargs):
            slide.shapes["tiles"]["focus"] = [7, 0, 1, 2, np.inf, 4, np.nan]
            slide.shapes["tiles"]["invalid"] = np.nan

        lazy.tl.tile_prediction.side_effect = score
        run_template("lazyslide/tileqc", method="focuslitenn")
        self.assertFalse(Path("slide.focuslitenn.invalid_mqc.json").exists())
        self.assertEqual(report("focuslitenn.counts", "slide · FocusLiteNN")["Tiles"], 7)
        self.assertEqual(
            report("focuslitenn.focus"),
            {"min": 0, "q1": 1, "median": 2, "q3": 4, "max": 7, "mean": 2.8},
        )
