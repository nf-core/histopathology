"""Exercise Nextflow's task cache with synthetic weights and containerless stubs."""

import csv
import json
import os
import subprocess
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

PIPELINE = Path(__file__).resolve().parents[1]
SOURCES = json.loads((PIPELINE / "assets/model_requirements.json").read_text())["tile_weights"]


class TestModelCache(unittest.TestCase):
    def test_resume_after_adding_an_encoder(self):
        root = Path(self.enterContext(TemporaryDirectory()))
        (root / "slide.tif").touch()
        (root / "samples.csv").write_text(f"sample,slide,mpp\nsample,{root / 'slide.tif'},0.25\n")

        def prepare(name):
            source = SOURCES[name]
            directory = root / "models" / name / source["revision"]
            directory.mkdir(parents=True)
            # Sparse placeholders exercise the size checks without downloading weights.
            for filename, size in source["files"].items():
                with (directory / filename).open("wb") as handle:
                    handle.truncate(size)
            return directory

        def extract(run, models):
            trace = root / f"{run}.tsv"
            command = [
                "nextflow", "run", str(PIPELINE), "-stub-run", "-profile", "test",
                "-with-trace", str(trace), *(["-resume"] if run > 1 else []),
                "--input", "samples.csv", "--outdir", "results", "--segmentation_model", "none",
                "--model_dir", "models", "--offline", "--embedding_model", models,
            ]
            result = subprocess.run(
                command, cwd=root, env={**os.environ, "NXF_OFFLINE": "true", "NXF_ANSI_LOG": "false"},
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120,
            )
            self.assertEqual(result.returncode, 0, result.stdout)
            with trace.open() as handle:
                tasks = list(csv.DictReader(handle, delimiter="\t"))
            self.assertFalse(any("HUGGINGFACE_DOWNLOAD" in row["name"] for row in tasks))
            return {
                row["name"].split("(")[-1].rstrip(")"): row["status"]
                for row in tasks if "LAZYSLIDE_FEATUREEXTRACTION" in row["name"]
            }

        directory = prepare("resnet50")
        self.assertEqual(extract(1, "resnet50"), {"resnet50": "COMPLETED"})
        prepare("lunit-bt")
        (directory.parent / "another-revision").mkdir()
        self.assertEqual(extract(2, "resnet50,lunit-bt"), {"resnet50": "CACHED", "lunit-bt": "COMPLETED"})

        # Changing an actual input must still invalidate its own task.
        checkpoint = directory / "model.safetensors"
        modified = checkpoint.stat().st_mtime + 60
        os.utime(checkpoint, (modified, modified))
        self.assertEqual(extract(3, "resnet50,lunit-bt"), {"resnet50": "COMPLETED", "lunit-bt": "CACHED"})
