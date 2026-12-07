"""Smoke-test the benchmark worker and its checked-decision output."""

import json
from pathlib import Path
import subprocess
import sys
import unittest


ROOT = Path(__file__).resolve().parents[1]


class BenchmarkSmokeTest(unittest.TestCase):
    def test_local_sat_and_unsat(self):
        completed = subprocess.run(
            [sys.executable, str(ROOT / "benchmarks" / "bench.py"),
             "--case", "w", "--case", "w-vacuum", "--backend", "district-lazy",
             "--backend", "district-blockers",
             "--repeats", "1", "--warmups", "0"],
            cwd=ROOT, capture_output=True, text=True, timeout=30, check=True,
        )
        report = json.loads(completed.stdout)
        for backend in ("district-lazy", "district-blockers"):
            for name, expected in (("w", "infeasible"), ("w-vacuum", "feasible")):
                with self.subTest(backend=backend, name=name):
                    row = report["rows"][f"{backend}/{name}"]
                    self.assertEqual(row["status"], expected)
                    self.assertEqual(len(row["samples"]), 1)
                    self.assertLessEqual(row["median"]["replay_ms"], row["median"]["total_ms"])
                    sample = row["samples"][0]
                    self.assertGreater(sample["receipt_bytes"], 0)
                    if backend == "district-blockers":
                        self.assertGreater(sample["stats"]["fiber_clauses"], 0)
