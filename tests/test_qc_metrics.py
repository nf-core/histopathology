"""Run from the pipeline root with python -m unittest tests/test_qc_metrics.py."""

import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import geopandas as gpd
import numpy as np
from shapely import box

from modules.local.lazyslide.findtissues.templates.lazyslide_findtissues import (
    mask_metrics,
)
from modules.local.lazyslide.grandqc.templates.lazyslide_grandqc import artifact_metrics
from modules.local.lazyslide.tileqc.templates.lazyslide_tileqc import report_scores
from modules.local.numpy.tissueagreement.templates.numpy_tissueagreement import (
    tissue_agreement,
)
from modules.local.squidpy.normalize.templates.squidpy_normalize import stain_difference


class TestMetrics(unittest.TestCase):
    def test_regions_and_enclosed_holes(self):
        mask = np.zeros((6, 8), dtype=np.uint8)
        mask[1:4, 1:4] = True
        mask[2, 2] = False
        mask[4:6, 5:8] = True
        row = mask_metrics(mask, 48)
        self.assertEqual((row["Regions"], row["Holes"]), (2, 1))
        self.assertAlmostEqual(row["Tissue (mm²)"], 14)
        self.assertAlmostEqual(row["Non-tissue (mm²)"], 34)
        self.assertAlmostEqual(row["Tissue (%)"], 100 * 14 / 48)
        self.assertEqual(mask_metrics(np.eye(3, dtype=bool), 1)["Regions"], 1)

    def test_pairwise_dice_for_partial_overlap_and_empty_masks(self):
        with TemporaryDirectory() as folder:
            masks = {"a": [1, 1], "b": [0, 1], "c": [0, 0], "d": [0, 0]}
            paths = []
            for method, mask in masks.items():
                path = Path(folder) / f"{method}.npz"
                np.savez(path, mask=[mask], method=method, slide_shape=(1, 2), mpp=0.5)
                paths.append(path)
            scores = tissue_agreement("slide", reversed(paths))
            self.assertEqual(len(scores), 6)
            self.assertAlmostEqual(scores["slide · a vs b"]["Dice"], 2 / 3)
            self.assertEqual(scores["slide · a vs c"]["Dice"], 0)
            self.assertEqual(scores["slide · c vs d"]["Dice"], 1)

    def test_agreement_rejects_incompatible_masks(self):
        with TemporaryDirectory() as folder:
            a, b = Path(folder) / "a.npz", Path(folder) / "b.npz"
            np.savez(a, mask=[[1]], method="a", slide_shape=(1, 2), mpp=0.5)
            np.savez(b, mask=[[1, 0]], method="b", slide_shape=(1, 2), mpp=0.5)
            with self.assertRaisesRegex(ValueError, "detection grid"):
                tissue_agreement("slide", [a, b])
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                tissue_agreement("slide", [a, a])
            with self.assertRaisesRegex(ValueError, "at least two"):
                tissue_agreement("slide", [a])

    def test_clip_and_union_artifacts_within_each_class(self):
        regions = gpd.GeoDataFrame(
            {"class": ["Fold", "Fold", "Out of Focus"]},
            geometry=[box(-2, 0, 5, 5), box(3, 0, 7, 5), box(0, 2, 10, 8)],
        )
        row = artifact_metrics(regions, height=10, width=10, mpp=1)
        self.assertAlmostEqual(row["Fold (mm²)"], 35e-6)
        self.assertEqual(row["Fold (%)"], 35)
        self.assertEqual(row["Out of Focus (%)"], 60)
        self.assertEqual(row["PenMarking (%)"], 0)

    def test_stain_change_on_overlapping_tiles_across_blocks(self):
        rng = np.random.default_rng(37)
        original, normalized = rng.integers(256, size=(2, 3, 17, 32), dtype=np.uint8)
        bounds = np.array([[0, 0, 32, 17], [3, 4, 9, 11], [7, 4, 8, 7], [31, 16, 32, 17]])
        expected = np.abs(original.astype(float) - normalized)
        mean, tiles = stain_difference(original, normalized, bounds, block_size=7)
        self.assertAlmostEqual(mean, expected.mean())
        np.testing.assert_allclose(tiles, [expected[:, y:b, x:r].mean() for x, y, r, b in bounds])
        mean, tiles = stain_difference(original, original, np.empty((0, 4)))
        self.assertEqual(mean, 0)
        self.assertEqual(tiles.size, 0)

    def test_boxplot_ignores_nonfinite_scores(self):
        with TemporaryDirectory() as folder:
            prefix = Path(folder) / "slide"
            report = Path(folder) / "slide.focuslitenn.focus_mqc.json"
            report_scores(
                prefix, "slide", "focuslitenn", gpd.GeoDataFrame({"focus": [np.nan, np.inf]}), ["focus"]
            )
            self.assertFalse(report.exists())
            tiles = gpd.GeoDataFrame({"focus": [7, 0, 1, 2, np.inf, 4, np.nan]})
            report_scores(prefix, "slide", "focuslitenn", tiles, ["focus"])
            counts = json.loads((Path(folder) / "slide.focuslitenn.counts_mqc.json").read_text())
            self.assertEqual(counts["data"]["slide · FocusLiteNN"]["Tiles"], 7)
            self.assertEqual(
                json.loads(report.read_text())["data"]["slide"],
                {"min": 0, "q1": 1, "median": 2, "q3": 4, "max": 7, "mean": 2.8},
            )
