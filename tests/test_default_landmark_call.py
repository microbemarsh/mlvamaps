import csv
from pathlib import Path
import runpy
import shutil

import pytest

from mlvamaps.cli import main


@pytest.mark.skipif(not shutil.which("minimap2") or not shutil.which("sassy"), reason="requires native FASTQ tools")
@pytest.mark.parametrize("paired", [False, True])
def test_default_landmarks_reach_counts_and_fingerprint(tmp_path, paired):
    benchmark = runpy.run_path(str(Path(__file__).resolve().parents[1] / "scripts/benchmark_landmark_distances.py"))
    truth = benchmark["prepare"](tmp_path, 101, paired, refinements=True)
    output = tmp_path / "out"
    reads = str(tmp_path / "r1.fq")
    args = ["-i", "sr", "--fq1", reads, "--fq2", str(tmp_path / "r2.fq")] if paired else ["-i", reads]
    assert main(["call", "-p", str(tmp_path / "panel.tsv"), "--database", str(tmp_path / "database"),
                 *args, "--sample-mode", "isolate", "-o", str(output), "--quiet", "-t", "2"]) == 0

    def rows(name, key):
        with (output / name).open() as handle:
            return {row[key]: row for row in csv.DictReader(handle, delimiter="\t")}

    calls = rows("calls.tsv", "locus_id")
    landmarks = rows("landmark_distances.tsv", "locus_id")
    fingerprint, = rows("mlva_fingerprint.tsv", "sample_id").values()
    # Landmarks are a diagnostic table; they never set or withhold a call.
    for name in ("direct", "substitution_span"):
        assert float(landmarks[name]["calibrated_direct_repeat_count"]) == truth[name]
    for name in ("chain", "substitution_chain", "hidden_duplicate"):
        assert landmarks[name]["calibrated_conditional_repeat_count"]
    assert landmarks["contradictory_partial"]["status"] == "conflicting_lower_bound"
    # Every locus with reads has a count; one from a rebuilt product is exact.
    for name, row in calls.items():
        assert row["repeat_count"] == fingerprint[name]
        if truth.get(name) is not None:
            assert row["repeat_count"] != ""
            if row["status"] == "PASS":
                assert float(row["repeat_count"]) == truth[name]
    timings = rows("fastq_performance.tsv", "metric")
    assert int(timings["landmark_fragments"]["value"]) == len((tmp_path / "r1.fq").read_text().splitlines()) // 4
