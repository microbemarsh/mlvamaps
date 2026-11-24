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
    evidence = rows("genotype_evidence.tsv", "locus")
    landmarks = rows("landmark_distances.tsv", "locus_id")
    fingerprint, = rows("mlva_fingerprint.tsv", "sample_id").values()
    for name in ("direct", "substitution_span"):
        assert calls[name]["estimate_source"] == "landmark_direct_span"
        assert float(fingerprint[name]) == float(calls[name]["repeat_count"]) == truth[name]
        assert evidence[name]["both_anchor_support"] == landmarks[name]["direct_molecules"]
    for name in ("chain", "substitution_chain", "hidden_duplicate"):
        assert fingerprint[name] == calls[name]["repeat_count"] == ""
        assert calls[name]["genotype_status"] == "CONDITIONAL_CHAIN"
        assert calls[name]["predicted_repeat_count"] == landmarks[name]["calibrated_conditional_repeat_count"]
    assert calls["pure_gap"]["genotype_status"] == "LOWER_BOUND"
    assert 0 < float(calls["pure_gap"]["landmark_repeat_lower_bound"]) <= truth["pure_gap"]
    assert calls["contradictory_partial"]["landmark_status"] == "conflicting_lower_bound"
    assert fingerprint["contradictory_partial"] == calls["contradictory_partial"]["repeat_count"] == ""
    assert calls["contradictory_partial"]["call_accepted"] == "False"
    timings = rows("fastq_performance.tsv", "metric")
    assert int(timings["landmark_fragments"]["value"]) == len((tmp_path / "r1.fq").read_text().splitlines()) // 4
