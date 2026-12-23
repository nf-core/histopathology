"""Run from the pipeline root with python -m unittest modules/local/spatialdata/qcsummary/tests/test_metrics.py."""

import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import geopandas as gpd
import numpy as np
from shapely import box

from modules.local.spatialdata.qcsummary.templates import spatialdata_qcsummary as qc


class TestMetrics(unittest.TestCase):
    def test_regions_and_enclosed_holes(self):
        mask = np.zeros((6, 8), dtype=bool)
        mask[1:4, 1:4] = True
        mask[2, 2] = False
        mask[4:6, 5:8] = True
        row = qc.mask_metrics(mask, 48)
        self.assertEqual((row["Regions"], row["Holes"]), (2, 1))
        self.assertAlmostEqual(row["Tissue (mm²)"], 14)
        self.assertAlmostEqual(row["Non-tissue (mm²)"], 34)
        self.assertAlmostEqual(row["Tissue (%)"], 100 * 14 / 48)
        self.assertEqual(qc.mask_metrics(np.eye(3, dtype=bool), 1)["Regions"], 1)

    def test_clip_and_union_artifacts_within_each_class(self):
        regions = gpd.GeoDataFrame(
            {"class": ["Fold", "Fold", "Out of Focus"]},
            geometry=[box(-2, 0, 5, 5), box(3, 0, 7, 5), box(0, 2, 10, 8)],
        )
        row = qc.artifact_metrics(regions, height=10, width=10, mpp=1)
        self.assertAlmostEqual(row["Fold (mm²)"], 35e-6)
        self.assertEqual(row["Fold (%)"], 35)
        self.assertEqual(row["Out of Focus (%)"], 60)
        self.assertEqual(row["PenMarking (%)"], 0)

    def test_stain_change_on_overlapping_tiles_across_blocks(self):
        rng = np.random.default_rng(37)
        original, normalized = rng.integers(256, size=(2, 3, 17, 32), dtype=np.uint8)
        bounds = np.array([[0, 0, 32, 17], [3, 4, 9, 11], [7, 4, 8, 7], [31, 16, 32, 17]])
        expected = np.abs(original.astype(float) - normalized)
        mean, tiles = qc.stain_difference(original, normalized, bounds, block_size=7)
        self.assertAlmostEqual(mean, expected.mean())
        np.testing.assert_allclose(tiles, [expected[:, y:b, x:r].mean() for x, y, r, b in bounds])
        mean, tiles = qc.stain_difference(original, original, np.empty((0, 4)))
        self.assertEqual(mean, 0)
        self.assertEqual(tiles.size, 0)

    def test_boxplot_ignores_nonfinite_scores(self):
        with TemporaryDirectory() as folder:
            prefix = Path(folder) / "slide"
            report = Path(folder) / "slide.tile_qc_focus_mqc.json"
            qc.boxplot(prefix, "slide", "tile_qc", "focus", "Focus", [np.nan, np.inf])
            self.assertFalse(report.exists())
            qc.boxplot(prefix, "slide", "tile_qc", "focus", "Focus", [7, 0, 1, 2, np.inf, 4, np.nan])
            self.assertEqual(
                json.loads(report.read_text())["data"]["slide"],
                {"min": 0, "q1": 1, "median": 2, "q3": 4, "max": 7, "mean": 2.8},
            )
