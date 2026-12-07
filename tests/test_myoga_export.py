from __future__ import annotations

import csv
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pytest

import mlvamaps.cli as cli
from mlvamaps.combined_marker_export import recover_masked_sequences
from mlvamaps.myoga_export import (
    SampleCalls,
    calculate_pairwise_distances,
    export_myoga,
    read_export_metadata,
)
from mlvamaps.models import Locus
from mlvamaps.profile_tree import neighbor_joining_tree_from_matrix
from newick_helpers import (
    _parse_newick,
    _tip_patristic_distance_matrix,
)


CALL_FIELDS = [
    "sample_id",
    "locus_id",
    "present",
    "repeat_count",
    "repeat_count_raw",
    "product_size_bp",
    "read_depth",
    "primary_read_depth",
    "mean_coverage",
    "allele_confidence",
    "status",
    "evidence",
]


def _write_calls(root: Path, sample_id: str, alleles: dict[str, object]) -> Path:
    sample = root / sample_id
    sample.mkdir(parents=True, exist_ok=True)
    path = sample / "calls.tsv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=CALL_FIELDS, delimiter="\t")
        writer.writeheader()
        for locus, allele in alleles.items():
            exact = allele not in (None, "")
            writer.writerow(
                {
                    "sample_id": sample_id,
                    "locus_id": locus,
                    "present": "yes",
                    "repeat_count": "" if allele is None else allele,
                    "repeat_count_raw": "" if allele is None else allele,
                    "product_size_bp": 100 if exact else "",
                    "read_depth": 10,
                    "primary_read_depth": 8 if exact else 0,
                    "mean_coverage": 20,
                    "allele_confidence": 0.99 if exact else "",
                    "status": "PASS" if exact else "PRESENCE_ONLY",
                    "evidence": "COMPLETE_ASSEMBLED_PRODUCT" if exact else "PRESENCE_ONLY",
                }
            )
    return path


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _metadata(path: Path, delimiter: str = "\t") -> Path:
    path.write_text(
        delimiter.join(["shared_identifier", "latitude", "longitude", "host", "country"])
        + "\n"
        + delimiter.join(["S1", "10", "20", "human", "US"])
        + "\n"
        + delimiter.join(["S2", "", "", "cow", "CA"])
        + "\n"
        + delimiter.join(["S3", "95", "200", "bird", "MX"])
        + "\n",
        encoding="utf-8",
    )
    return path


def _basic_results(tmp_path: Path) -> tuple[Path, Path]:
    results = tmp_path / "results"
    _write_calls(results, "S1", {"L1": 1, "L2": 2, "L3": 3})
    _write_calls(results, "S2", {"L1": 1, "L2": 4, "L3": None})
    _write_calls(results, "S3", {"L1": 2, "L2": 2, "L3": 5})
    return results, _metadata(tmp_path / "metadata.tsv")


def test_successful_export_builds_long_wide_metadata_distances_and_tree(tmp_path):
    results, metadata = _basic_results(tmp_path)
    output = tmp_path / "export"

    result = export_myoga(
        results,
        metadata,
        output,
        min_callable_fraction=2 / 3,
        min_pairwise_fraction=2 / 3,
    )

    assert result["tree_samples"] == 3
    profiles = _read_tsv(output / "mlva_profiles.tsv")
    assert [row["sample_id"] for row in profiles] == ["S1", "S2", "S3"]
    assert profiles[1] == {"sample_id": "S2", "L1": "1", "L2": "4", "L3": ""}
    long_rows = _read_tsv(output / "mlva_calls_long.tsv")
    assert len(long_rows) == 9
    unresolved = next(row for row in long_rows if row["sample_id"] == "S2" and row["locus_id"] == "L3")
    assert unresolved["present"] == "yes"
    assert unresolved["repeat_count"] == ""
    assert unresolved["status"] == "PRESENCE_ONLY"

    pairs = {(row["sample_1"], row["sample_2"]): row for row in _read_tsv(output / "mlva_pairwise_distances.tsv")}
    assert pairs[("S1", "S2")]["loci_compared"] == "2"
    assert pairs[("S1", "S2")]["categorical_differences"] == "1"
    assert pairs[("S1", "S2")]["categorical_distance"] == "0.50000000"
    assert pairs[("S1", "S2")]["repeat_distance_raw"] == "2.00000000"
    assert pairs[("S1", "S2")]["repeat_distance"] == "1.00000000"

    matrix = _read_tsv(output / "mlva_distance_matrix.tsv")
    assert [row["sample_id"] for row in matrix] == ["S1", "S2", "S3"]
    for row in matrix:
        assert row[row["sample_id"]] == "0.00000000"
    assert matrix[0]["S3"] == matrix[2]["S1"] == "1.00000000"
    tips = set(re.findall(r"'([^']+)'", (output / "mlva_nj.tree").read_text()))
    metadata_ids = {row["sample_id"] for row in _read_tsv(output / "myoga_metadata.tsv")}
    assert tips == metadata_ids == {"S1", "S2", "S3"}


def test_metadata_tsv_preserves_fields_and_records_missing_invalid_coordinates(tmp_path):
    results, metadata = _basic_results(tmp_path)
    output = tmp_path / "export"
    export_myoga(results, metadata, output, min_callable_fraction=2 / 3)

    rows = {row["sample_id"]: row for row in _read_tsv(output / "myoga_metadata.tsv")}
    assert rows["S1"]["host"] == "human"
    assert rows["S1"]["latitude"] == "10"
    assert rows["S2"]["latitude"] == ""
    assert rows["S3"]["latitude"] == ""
    assert rows["S3"]["metadata_latitude"] == "95"
    issues = {(row["sample_id"], row["reason"], row["scope"]) for row in _read_tsv(output / "samples_excluded.tsv")}
    assert ("S2", "MISSING_COORDINATES", "geography") in issues
    assert ("S3", "INVALID_COORDINATES", "geography") in issues
    assert {row["sample_id"] for row in _read_tsv(output / "samples_used.tsv")} == {"S1", "S2", "S3"}


def test_metadata_csv_custom_id_and_coordinate_columns(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "SRR1", {"L1": 2})
    metadata = tmp_path / "metadata.csv"
    metadata.write_text("run,lat,lon,note\nSRR1,1.5,-2.5,contains comma-like text\n")
    output = tmp_path / "export"

    export_myoga(
        results,
        metadata,
        output,
        metadata_id="run",
        latitude="lat",
        longitude="lon",
        min_callable_fraction=1,
    )

    row = _read_tsv(output / "myoga_metadata.tsv")[0]
    assert row["sample_id"] == "SRR1"
    assert row["run"] == "SRR1"
    assert row["latitude"] == "1.5"
    assert row["longitude"] == "-2.5"


def test_tabs_take_precedence_even_for_csv_extension_and_commas_in_values(tmp_path):
    metadata = tmp_path / "metadata.csv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\tnote\nS1\t1\t2\ta,b,c\n")
    table = read_export_metadata(metadata)
    assert table.rows_by_id["S1"]["note"] == "a,b,c"


def test_recorded_sample_id_not_directory_basename_drives_metadata_join(tmp_path):
    results = tmp_path / "results"
    path = _write_calls(results, "directory_name", {"L1": 3})
    text = path.read_text().replace("directory_name", "RECORDED_ID")
    path.write_text(text)
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nRECORDED_ID\t1\t2\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    assert _read_tsv(output / "samples_used.tsv")[0]["sample_id"] == "RECORDED_ID"
    assert "'RECORDED_ID'" in (output / "mlva_nj.tree").read_text()


def test_missing_metadata_keeps_tree_sample_and_writes_blank_metadata_row(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "S1", {"L1": 1})
    _write_calls(results, "S_MISSING", {"L1": 2})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nS1\t1\t2\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    rows = {row["sample_id"]: row for row in _read_tsv(output / "myoga_metadata.tsv")}
    assert set(rows) == {"S1", "S_MISSING"}
    assert rows["S_MISSING"]["latitude"] == ""
    assert any(
        row["sample_id"] == "S_MISSING" and row["reason"] == "METADATA_NOT_FOUND" and row["scope"] == "geography"
        for row in _read_tsv(output / "samples_excluded.tsv")
    )


def test_conflicting_metadata_sample_id_is_preserved_without_overwriting_tree_id(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "TREE_ID", {"L1": 1})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tsample_id\tlatitude\tlongitude\n"
        "TREE_ID\tORIGINAL_METADATA_ID\t1\t2\n"
    )
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    row = _read_tsv(output / "myoga_metadata.tsv")[0]
    assert row["sample_id"] == "TREE_ID"
    assert row["metadata_sample_id"] == "ORIGINAL_METADATA_ID"
    assert "'TREE_ID'" in (output / "mlva_nj.tree").read_text()


def test_callable_threshold_uses_exact_numeric_repeat_not_presence(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "GOOD", {"L1": 1, "L2": 2, "L3": 3, "L4": 4})
    _write_calls(results, "PRESENCE", {"L1": 1, "L2": 2, "L3": None, "L4": None})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nGOOD\t1\t2\nPRESENCE\t3\t4\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output, min_callable_fraction=0.75)

    assert [row["sample_id"] for row in _read_tsv(output / "samples_used.tsv")] == ["GOOD"]
    excluded = _read_tsv(output / "samples_excluded.tsv")
    row = next(row for row in excluded if row["sample_id"] == "PRESENCE")
    assert row["reason"] == "TOO_FEW_CALLABLE_LOCI"
    assert row["callable_loci"] == "2"


def test_default_callable_threshold_retains_any_sample_with_an_exact_vntr_call(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "PARTIAL", {"L1": 1, "L2": None, "L3": None, "L4": None})
    _write_calls(results, "NO_EXACT", {"L1": None, "L2": None, "L3": None, "L4": None})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\nPARTIAL\t1\t2\nNO_EXACT\t3\t4\n"
    )
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    used = _read_tsv(output / "samples_used.tsv")
    assert [(row["sample_id"], row["callable_loci"]) for row in used] == [("PARTIAL", "1")]
    excluded = _read_tsv(output / "samples_excluded.tsv")
    assert any(
        row["sample_id"] == "NO_EXACT" and row["reason"] == "NO_CALLABLE_LOCI"
        for row in excluded
    )


def test_profiles_exclude_rejected_and_prior_values_but_keep_original_long_rows(tmp_path):
    results = tmp_path / "results"
    for sample_id in ("S1", "S2"):
        sample = results / sample_id
        sample.mkdir(parents=True)
        (sample / "calls.tsv").write_text(
            "sample_id\tlocus_id\trepeat_count\tprior_only\tcall_accepted\tpredicted_repeat_count\n"
            f"{sample_id}\taccepted\t5\tFalse\tTrue\t5\n"
            f"{sample_id}\tzero\t0\tFalse\tTrue\t0\n"
            f"{sample_id}\tlegacy\t2\t\t\t\n"
            f"{sample_id}\tprior\t9\tTrue\t\t\n"
            f"{sample_id}\trejected\t8\tFalse\tFalse\t8\n"
        )
    output = tmp_path / "export"
    export_myoga(results, _metadata(tmp_path / "metadata.tsv"), output)

    for profile in _read_tsv(output / "mlva_profiles.tsv"):
        assert profile == dict(sample_id=profile["sample_id"], accepted="5", zero="0",
                               legacy="2", prior="", rejected="")
    long_rows = {(row["sample_id"], row["locus_id"]): row
                 for row in _read_tsv(output / "mlva_calls_long.tsv")}
    for sample_id in ("S1", "S2"):
        assert long_rows[sample_id, "prior"]["repeat_count"] == "9"
        assert long_rows[sample_id, "prior"]["prior_only"] == "True"
        rejected = long_rows[sample_id, "rejected"]
        assert rejected["repeat_count"] == rejected["predicted_repeat_count"] == "8"
        assert rejected["call_accepted"] == "False"
    pair = _read_tsv(output / "mlva_pairwise_distances.tsv")[0]
    assert pair["loci_compared"] == "3" and float(pair["repeat_distance"]) == 0
    assert all(row["callable_loci"] == "3" for row in _read_tsv(output / "samples_used.tsv"))


def test_default_pairwise_threshold_retains_sparse_shared_calls(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "A", {"L1": 1, "L2": None, "L3": None, "L4": None})
    _write_calls(results, "B", {"L1": 2, "L2": None, "L3": None, "L4": None})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\nA\t1\t2\nB\t3\t4\n"
    )
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    pair = _read_tsv(output / "mlva_pairwise_distances.tsv")[0]
    assert pair["loci_compared"] == "1"
    assert pair["fraction_loci_compared"] == "0.25000000"
    assert pair["comparison_status"] == "sufficient"
    assert {row["sample_id"] for row in _read_tsv(output / "samples_used.tsv")} == {
        "A",
        "B",
    }


def test_mixed_panels_use_each_samples_assayed_loci_for_thresholds_and_overlap(tmp_path):
    results = tmp_path / "results"
    panel_14 = {f"L{index}": index for index in range(1, 15)}
    panel_25 = {f"L{index}": index for index in range(1, 26)}
    _write_calls(results, "PANEL14_A", panel_14)
    _write_calls(results, "PANEL14_B", panel_14)
    _write_calls(results, "PANEL25", panel_25)
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\n"
        "PANEL14_A\t1\t2\nPANEL14_B\t3\t4\nPANEL25\t5\t6\n"
    )
    output = tmp_path / "export"

    export_myoga(
        results,
        metadata,
        output,
        min_callable_fraction=0.8,
        min_pairwise_fraction=0.8,
    )

    used = {row["sample_id"]: row for row in _read_tsv(output / "samples_used.tsv")}
    assert set(used) == {"PANEL14_A", "PANEL14_B", "PANEL25"}
    assert used["PANEL14_A"]["total_loci"] == "14"
    assert used["PANEL14_A"]["callable_fraction"] == "1.000000"
    pairs = _read_tsv(output / "mlva_pairwise_distances.tsv")
    mixed = next(
        row
        for row in pairs
        if {row["sample_1"], row["sample_2"]} == {"PANEL14_A", "PANEL25"}
    )
    assert mixed["loci_compared"] == "14"
    assert mixed["fraction_loci_compared"] == "1.00000000"
    assert mixed["comparison_status"] == "sufficient"
    summary = {row["metric"]: row["value"] for row in _read_tsv(output / "export_summary.tsv")}
    assert summary["samples_passing_callable_threshold"] == "3"
    assert summary["effective_minimum_callable_loci"] == "sample-specific"
    assert summary["minimum_effective_callable_loci"] == "12"
    assert summary["maximum_effective_callable_loci"] == "20"


def test_exclusion_details_are_single_line_tsv_records(tmp_path):
    results = tmp_path / "results"
    (results / "batch_status.tsv").parent.mkdir(parents=True)
    (results / "batch_status.tsv").write_text(
        'sample_id\tstatus\tmessage\nFAILED\tfailed\t"first line\nsecond line"\n'
    )
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nFAILED\t1\t2\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    lines = (output / "samples_excluded.tsv").read_text().splitlines()
    assert len(lines) == 2
    assert _read_tsv(output / "samples_excluded.tsv")[0]["details"] == "first line second line"


def test_min_callable_loci_and_fraction_both_apply(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "S1", {"L1": 1, "L2": 2, "L3": None, "L4": None})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nS1\t1\t2\n")
    output = tmp_path / "export"

    export_myoga(
        results,
        metadata,
        output,
        min_callable_fraction=0.25,
        min_callable_loci=3,
    )

    assert _read_tsv(output / "samples_used.tsv") == []
    assert not (output / "mlva_nj.tree").exists()
    assert _read_tsv(output / "samples_excluded.tsv")[0]["reason"] == "TOO_FEW_CALLABLE_LOCI"


def test_pairwise_missing_loci_are_shared_only_and_never_imputed_zero():
    calls = np.asarray([[1.0, np.nan, 4.0], [3.0, 99.0, np.nan]])
    rows, categorical, repeat, overlap = calculate_pairwise_distances(
        ["A", "B"], calls, min_pairwise_loci=1, min_pairwise_fraction=0
    )
    assert rows[0]["loci_compared"] == 1
    assert rows[0]["categorical_differences"] == 1
    assert rows[0]["repeat_distance_raw"] == "2.00000000"
    assert repeat[0, 1] == 2
    assert categorical[0, 1] == 1
    assert overlap[0, 1] == 1


def test_pairwise_overlap_filter_writes_na_and_prunes_poorly_connected_sample(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "A", {"L1": 1, "L2": 2, "L3": None, "L4": None})
    _write_calls(results, "B", {"L1": 2, "L2": 2, "L3": None, "L4": None})
    _write_calls(results, "C", {"L1": None, "L2": None, "L3": 3, "L4": 4})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nA\t1\t2\nB\t3\t4\nC\t5\t6\n")
    output = tmp_path / "export"

    export_myoga(
        results,
        metadata,
        output,
        min_callable_fraction=0.5,
        min_pairwise_loci=2,
        min_pairwise_fraction=0.5,
    )

    pairs = _read_tsv(output / "mlva_pairwise_distances.tsv")
    unsupported = next(row for row in pairs if {row["sample_1"], row["sample_2"]} == {"A", "C"})
    assert unsupported["comparison_status"] == "insufficient_overlap"
    assert unsupported["repeat_distance"] == ""
    matrix = {row["sample_id"]: row for row in _read_tsv(output / "mlva_distance_matrix.tsv")}
    assert set(matrix) == {"A", "B", "C"}
    assert matrix["A"]["B"] == "0.50000000"
    assert matrix["A"]["C"] == ""
    assert {row["sample_id"] for row in _read_tsv(output / "samples_used.tsv")} == {"A", "B"}
    assert any(row["sample_id"] == "C" and row["reason"] == "INSUFFICIENT_PAIRWISE_OVERLAP" for row in _read_tsv(output / "samples_excluded.tsv"))


def test_distance_matrix_keeps_computable_distances_below_requested_overlap(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "A", {"L1": 1, "L2": None})
    _write_calls(results, "B", {"L1": 3, "L2": None})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nA\t1\t2\nB\t3\t4\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output, min_pairwise_loci=2)

    pair = _read_tsv(output / "mlva_pairwise_distances.tsv")[0]
    assert pair["comparison_status"] == "insufficient_overlap"
    assert pair["repeat_distance"] == "2.00000000"
    matrix = _read_tsv(output / "mlva_distance_matrix.tsv")
    assert matrix[0]["B"] == matrix[1]["A"] == "2.00000000"
    assert len(_read_tsv(output / "samples_used.tsv")) == 1


def test_categorical_distance_can_drive_matrix_and_two_sample_tree(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "A", {"L1": 1, "L2": 2})
    _write_calls(results, "B", {"L1": 9, "L2": 2})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nA\t1\t2\nB\t3\t4\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output, distance="categorical")

    matrix = _read_tsv(output / "mlva_distance_matrix.tsv")
    assert matrix[0]["B"] == matrix[1]["A"] == "0.50000000"
    tree = (output / "mlva_nj.tree").read_text()
    assert set(re.findall(r"'([^']+)'", tree)) == {"A", "B"}
    assert all(float(value) >= 0 for value in re.findall(r":([0-9.]+)", tree))


def test_one_sample_tree_is_valid_and_zero_sample_writes_no_tree(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "A", {"L1": 1})
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nA\t1\t2\n")
    one = tmp_path / "one"
    export_myoga(results, metadata, one)
    assert (one / "mlva_nj.tree").read_text() == "('A':0.00000000);\n"

    zero = tmp_path / "zero"
    export_myoga(results, metadata, zero, min_callable_loci=2)
    assert not (zero / "mlva_nj.tree").exists()
    assert _read_tsv(zero / "myoga_metadata.tsv") == []


def test_failed_and_incomplete_results_are_reported_without_crashing(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "GOOD", {"L1": 1})
    _write_calls(results, "FAILED_WITH_CALLS", {"L1": 2})
    partial = results / "PARTIAL"
    partial.mkdir(parents=True)
    (partial / "locus_repeat_counts.tsv").write_text("sample_id\tlocus_id\trepeat_count\nPARTIAL\tL1\t1\n")
    (results / "batch_status.tsv").write_text(
        "sample_id\tstatus\tmessage\n"
        "GOOD\tsuccess\t\n"
        "FAILED_WITH_CALLS\tfailed\tassembler failed\n"
        "FAILED_NO_DIR\tfailed\tmissing reads\n"
    )
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nGOOD\t1\t2\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    reasons = {(row["sample_id"], row["reason"]) for row in _read_tsv(output / "samples_excluded.tsv")}
    assert ("FAILED_WITH_CALLS", "FAILED_BATCH_SAMPLE") in reasons
    assert ("FAILED_NO_DIR", "FAILED_BATCH_SAMPLE") in reasons
    assert ("PARTIAL", "MISSING_CALLS_FILE") in reasons
    assert [row["sample_id"] for row in _read_tsv(output / "samples_used.tsv")] == ["GOOD"]


def test_success_partial_sample_directories_are_valid_export_inputs(tmp_path):
    results = tmp_path / "results"
    for index in range(329):
        sample_id = f"S{index:03d}"
        path = _write_calls(results, sample_id, {"L1": index % 4})
        (path.parent / "sample_summary.tsv").write_text(
            f"sample_id\trun_status\n{sample_id}\tsuccess_partial\n"
        )
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\n"
        + "".join(f"S{index:03d}\t1\t2\n" for index in range(329))
    )

    export_myoga(results, metadata, tmp_path / "export")

    matrix = _read_tsv(tmp_path / "export" / "mlva_distance_matrix.tsv")
    assert len(matrix) == 329
    assert len(matrix[0]) == 330


def test_alignment_likelihood_matrix_compares_all_classified_samples(tmp_path):
    results = tmp_path / "results"
    profiles = {
        "S1": [("A", 1.0)],
        "S2": [("A", 0.5), ("B", 0.5)],
        "S3": [("B", 1.0)],
    }
    for sample_id, groups in profiles.items():
        path = _write_calls(results, sample_id, {"L1": None})
        classification = path.parent / "classification"
        classification.mkdir()
        (classification / "classification.json").write_text(json.dumps({
            "groups": [
                {"references": [reference], "locus_balanced_fraction": fraction}
                for reference, fraction in groups
            ]
        }))
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\nS1\t1\t2\nS2\t3\t4\nS3\t5\t6\n"
    )

    export_myoga(results, metadata, tmp_path / "export", combined_markers=True)

    matrix = _read_tsv(tmp_path / "export" / "alignment_likelihood_distance_matrix.tsv")
    assert [row["sample_id"] for row in matrix] == ["S1", "S2", "S3"]
    assert float(matrix[0]["S2"]) == pytest.approx(0.5411961)
    assert float(matrix[0]["S3"]) == pytest.approx(1.0)
    assert (tmp_path / "export" / "alignment_likelihood_nj.tree").is_file()


def test_batch_summary_status_resolves_failed_sample_at_batch_root(tmp_path):
    results = tmp_path / "results"
    _write_calls(results, "FAILED", {"L1": 2})
    batch_summary = results / "batch_summary"
    batch_summary.mkdir()
    (batch_summary / "batch_status.tsv").write_text(
        "sample_id\tstatus\tmessage\nFAILED\tfailed\tassembler failed\n"
    )
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nFAILED\t1\t2\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    excluded = _read_tsv(output / "samples_excluded.tsv")
    failed = next(row for row in excluded if row["sample_id"] == "FAILED")
    assert failed["reason"] == "FAILED_BATCH_SAMPLE"
    assert failed["path"] == str(results / "FAILED")


def test_batch_root_combined_calls_do_not_duplicate_leaf_samples(tmp_path):
    results = tmp_path / "results"
    leaf = _write_calls(results, "S1", {"L1": 1})
    (results / "calls.tsv").write_text(leaf.read_text())
    (results / "batch_status.tsv").write_text("sample_id\tstatus\tmessage\nS1\tsuccess\t\n")
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nS1\t1\t2\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    assert [row["sample_id"] for row in _read_tsv(output / "samples_used.tsv")] == ["S1"]
    assert not any(row["reason"] == "DUPLICATE_SAMPLE_ID" for row in _read_tsv(output / "samples_excluded.tsv"))


def test_batch_root_combined_calls_are_a_fallback_when_leaf_files_are_absent(tmp_path):
    staging = tmp_path / "staging"
    first = _write_calls(staging, "S1", {"L1": 1, "L2": 2})
    second = _write_calls(staging, "S2", {"L1": 2, "L2": 3})
    first_lines = first.read_text().splitlines()
    second_lines = second.read_text().splitlines()
    results = tmp_path / "results"
    results.mkdir()
    (results / "calls.tsv").write_text(
        "\n".join([*first_lines, *second_lines[1:]]) + "\n"
    )
    (results / "batch_status.tsv").write_text(
        "sample_id\tstatus\tmessage\nS1\tsuccess\t\nS2\tskipped_success\t\n"
    )
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\nS1\t1\t2\nS2\t3\t4\n"
    )
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    assert [row["sample_id"] for row in _read_tsv(output / "samples_used.tsv")] == ["S1", "S2"]
    assert _read_tsv(output / "export_summary.tsv")[0] == {
        "metric": "result_directories_discovered",
        "value": "2",
    }


def test_batch_root_combined_calls_allow_uneven_locus_rows(tmp_path):
    staging = tmp_path / "staging"
    first = _write_calls(staging, "S1", {"L1": 1, "L2": 2, "L3": 3})
    second = _write_calls(staging, "S2", {"L1": 1, "L2": 4})
    first_lines = first.read_text().splitlines()
    second_lines = second.read_text().splitlines()
    results = tmp_path / "results"
    results.mkdir()
    (results / "calls.tsv").write_text(
        "\n".join([*first_lines, *second_lines[1:]]) + "\n"
    )
    (results / "batch_status.tsv").write_text(
        "sample_id\tstatus\tmessage\nS1\tsuccess\t\nS2\tsuccess\t\n"
    )
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\nS1\t1\t2\nS2\t3\t4\n"
    )
    output = tmp_path / "export"

    export_myoga(
        results,
        metadata,
        output,
        min_callable_fraction=1,
        min_pairwise_fraction=1,
    )

    used = {row["sample_id"]: row for row in _read_tsv(output / "samples_used.tsv")}
    assert used["S1"]["total_loci"] == "3"
    assert used["S2"]["total_loci"] == "2"
    assert used["S2"]["callable_fraction"] == "1.000000"
    assert _read_tsv(output / "mlva_profiles.tsv")[1] == {
        "sample_id": "S2",
        "L1": "1",
        "L2": "4",
        "L3": "",
    }
    pair = _read_tsv(output / "mlva_pairwise_distances.tsv")[0]
    assert pair["loci_compared"] == "2"
    assert pair["fraction_loci_compared"] == "1.00000000"
    assert pair["comparison_status"] == "sufficient"
    summary = {row["metric"]: row["value"] for row in _read_tsv(output / "export_summary.tsv")}
    assert summary["callable_fraction_denominator"] == "sample_assayed_loci"
    assert summary["pairwise_fraction_denominator"] == "shared_assayed_loci"


def test_malformed_aggregate_sample_does_not_discard_valid_samples(tmp_path):
    staging = tmp_path / "staging"
    first = _write_calls(staging, "S1", {"L1": 1})
    second = _write_calls(staging, "S2", {"L1": 2})
    results = tmp_path / "results"
    results.mkdir()
    (results / "calls.tsv").write_text(
        "\n".join(
            [
                *first.read_text().splitlines(),
                *second.read_text().splitlines()[1:],
                "BAD\tL1\tyes\tunknown",
            ]
        )
        + "\n"
    )
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\nS1\t1\t2\nS2\t3\t4\n"
    )
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    assert [row["sample_id"] for row in _read_tsv(output / "samples_used.tsv")] == ["S1", "S2"]
    excluded = _read_tsv(output / "samples_excluded.tsv")
    assert any(
        row["sample_id"] == "BAD"
        and row["reason"] == "MALFORMED_RESULTS"
        and "non-numeric repeat_count" in row["details"]
        for row in excluded
    )


def test_outputs_are_deterministic_and_force_is_required_for_overwrite(tmp_path):
    results, metadata = _basic_results(tmp_path)
    first = tmp_path / "first"
    export_myoga(results, metadata, first, min_callable_fraction=2 / 3)
    names = (
        "myoga_metadata.tsv", "mlva_profiles.tsv", "mlva_calls_long.tsv",
        "mlva_pairwise_distances.tsv", "mlva_distance_matrix.tsv", "mlva_nj.tree",
        "samples_used.tsv", "samples_excluded.tsv", "export_summary.tsv", "export_summary.txt",
    )
    snapshot = {name: (first / name).read_bytes() for name in names}
    with pytest.raises(ValueError, match="--force"):
        export_myoga(results, metadata, first, min_callable_fraction=2 / 3)
    export_myoga(results, metadata, first, min_callable_fraction=2 / 3, force=True)
    assert {name: (first / name).read_bytes() for name in names} == snapshot


@pytest.mark.parametrize(
    "contents, message",
    [
        ("sample_id\tlocus_id\nS1\tL1\n", "missing required calls columns"),
        ("sample_id\tlocus_id\trepeat_count\nS1\tL1\tunknown\n", "non-numeric repeat_count"),
        ("sample_id\tlocus_id\trepeat_count\nS1\tL1\t1\nS1\tL1\t2\n", "duplicate loci"),
    ],
)
def test_malformed_calls_are_classified(tmp_path, contents, message):
    results = tmp_path / "results"
    sample = results / "S1"
    sample.mkdir(parents=True)
    (sample / "calls.tsv").write_text(contents)
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nS1\t1\t2\n")
    output = tmp_path / "export"

    export_myoga(results, metadata, output)

    row = _read_tsv(output / "samples_excluded.tsv")[0]
    assert row["reason"] == "MALFORMED_RESULTS"
    assert message in row["details"]


@pytest.mark.parametrize(
    "contents, message",
    [
        ("wrong_id\tlatitude\tlongitude\nS1\t1\t2\n", "was not found"),
        ("shared_identifier\tlatitude\tlongitude\nS1\t1\t2\nS1\t3\t4\n", "Duplicate metadata identifier"),
        ("shared_identifier latitude longitude\nS1 1 2\n", "comma- or tab-delimited"),
    ],
)
def test_malformed_metadata_has_clear_errors(tmp_path, contents, message):
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(contents)
    with pytest.raises(ValueError, match=message):
        read_export_metadata(metadata)


def test_export_myoga_cli_routes_all_options(monkeypatch, capsys):
    observed = {}

    def fake_export(results, metadata, outdir, **options):
        observed.update(
            {"results": results, "metadata": metadata, "outdir": outdir, **options}
        )
        return {
            "metadata": Path(outdir) / "myoga_metadata.tsv",
            "distance_matrix": Path(outdir) / "mlva_distance_matrix.tsv",
            "tree": Path(outdir) / "mlva_nj.tree",
            "summary": Path(outdir) / "export_summary.tsv",
            "combined_marker_tree": "",
        }

    monkeypatch.setattr(cli, "export_myoga", fake_export)
    assert cli.main(
        [
            "export-myoga", "--results", "results", "--metadata", "meta.csv",
            "--metadata-id", "run", "--latitude", "lat", "--longitude", "lon",
            "--min-callable-fraction", "0.75", "--min-callable-loci", "3",
            "--min-pairwise-loci", "2", "--min-pairwise-fraction", "0.6",
            "--distance", "categorical", "--combined-markers", "--loci", "panel.tsv",
            "--phylogeny-snp-weight", "2", "--phylogeny-repeat-weight", "3",
            "-t", "4", "--mafft-bin", "mafft-x", "--raxml-ng-bin", "raxml-x",
            "--raxml-model", "GTR+G", "--force", "-o", "export",
        ]
    ) == 0
    assert observed == {
        "results": "results",
        "metadata": "meta.csv",
        "outdir": "export",
        "metadata_id": "run",
        "latitude": "lat",
        "longitude": "lon",
        "min_callable_fraction": 0.75,
        "min_callable_loci": 3,
        "min_pairwise_loci": 2,
        "min_pairwise_fraction": 0.6,
        "distance": "categorical",
        "combined_markers": True,
        "loci_path": "panel.tsv",
        "snp_weight": 2.0,
        "repeat_weight": 3.0,
        "threads": 4,
        "mafft_bin": "mafft-x",
        "raxml_ng_bin": "raxml-x",
        "raxml_model": "GTR+G",
        "force": True,
    }
    stream = capsys.readouterr().out
    assert "Wrote MLVA relatedness tree" in stream
    assert "No combined SNP/repeat tree" in stream


def test_export_myoga_cli_defaults_to_relaxed_completeness_thresholds():
    args = cli.build_parser().parse_args(
        [
            "export-myoga",
            "--results",
            "results",
            "--metadata",
            "metadata.tsv",
            "-o",
            "export",
        ]
    )

    assert args.min_callable_fraction == 0
    assert args.min_callable_loci == 0
    assert args.min_pairwise_loci == 1
    assert args.min_pairwise_fraction == 0
    assert args.threads == 8


def _write_gzip_fasta(path: Path, name: str, sequence: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as handle:
        handle.write(f">{name}\n{sequence}\n")


def _fake_export_mafft(tmp_path: Path) -> Path:
    executable = tmp_path / "mafft"
    executable.write_text(
        """#!/usr/bin/env python3
import pathlib, sys
if '--version' in sys.argv:
    print('v7.0', file=sys.stderr)
    raise SystemExit(0)
print(pathlib.Path(sys.argv[-1]).read_text().rstrip())
"""
    )
    executable.chmod(0o755)
    return executable


def test_combined_marker_export_keeps_all_samples_and_uses_eight_threads(tmp_path):
    results = tmp_path / "results"
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\n"
        "S1\t1\t2\nS2\t3\t4\nS3\t5\t6\n"
    )
    for sample_id, repeat, sequence in (
        ("S1", 1, "AAAA"),
        ("S2", 2, "AAAT"),
    ):
        path = _write_calls(results, sample_id, {"L1": repeat})
        _write_gzip_fasta(
            path.parent / "phylogeny" / "L1" / "query.fasta.gz",
            f"QUERY__{sample_id}",
            sequence,
        )
    _write_calls(results, "S3", {"L1": None})
    mafft = _fake_export_mafft(tmp_path)
    wrapper = tmp_path / "mafft-wrapper"
    arguments = tmp_path / "mafft-arguments.txt"
    wrapper.write_text(
        f"#!/bin/zsh\nprint -r -- \"$@\" >> {arguments!s}\nexec {mafft!s} \"$@\"\n"
    )
    wrapper.chmod(0o755)

    export_myoga(
        results,
        metadata,
        tmp_path / "export",
        combined_markers=True,
        mafft_bin=str(wrapper),
    )

    matrix = _read_tsv(tmp_path / "export" / "combined_marker_distance_matrix.tsv")
    assert [row["sample_id"] for row in matrix] == ["S1", "S2", "S3"]
    assert matrix[0]["S2"] == "3.00000000"
    assert matrix[0]["S3"] == ""
    assert {row["sample_id"] for row in _read_tsv(tmp_path / "export" / "combined_marker_metadata.tsv")} == {"S1", "S2", "S3"}
    assert "--thread 8" in arguments.read_text()


def test_combined_marker_matrix_falls_back_to_repeat_calls_when_sequences_are_unavailable(tmp_path):
    results = tmp_path / "results"
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\n"
        "S1\t1\t2\nS2\t3\t4\nS3\t5\t6\n"
    )
    _write_calls(results, "S1", {"L1": 1, "L2": 4})
    _write_calls(results, "S2", {"L1": 3, "L2": 4})
    _write_calls(results, "S3", {"L1": 5, "L2": 2})

    export_myoga(results, metadata, tmp_path / "export", combined_markers=True)

    matrix = _read_tsv(tmp_path / "export" / "combined_marker_distance_matrix.tsv")
    assert [row["sample_id"] for row in matrix] == ["S1", "S2", "S3"]
    assert all(row[row["sample_id"]] == "0.00000000" for row in matrix)
    assert all(matrix[left][matrix[right]["sample_id"]] != "" for left in range(3) for right in range(3))
    assert matrix[0]["S2"] == matrix[1]["S1"]
    pair = _read_tsv(tmp_path / "export" / "combined_marker_pairwise_distances.tsv")[0]
    assert pair["loci_compared"] == "2"
    assert pair["mean_normalized_snp_distance"] == ""
    assert pair["mean_normalized_repeat_distance"] != ""
    assert pair["combined_marker_distance"] != ""


@pytest.mark.parametrize("available", ["repeats", "snps"])
def test_disabled_marker_component_cannot_supply_zero_distance_or_overlap(tmp_path, available):
    results = tmp_path / "results"
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nS1\t1\t2\nS2\t3\t4\n")
    for sample in ("S1", "S2"):
        path = _write_calls(results, sample, {"L1": 3 if available == "repeats" else None})
        if available == "snps":
            _write_gzip_fasta(path.parent / "phylogeny/L1/query.fasta.gz", sample, "AACCGG")
    export_myoga(results, metadata, tmp_path / "export", combined_markers=True,
                 repeat_weight=0 if available == "repeats" else 1,
                 snp_weight=0 if available == "snps" else 1)
    matrix = _read_tsv(tmp_path / "export/combined_marker_distance_matrix.tsv")
    assert matrix[0]["S2"] == "" and matrix[1]["S1"] == ""
    pair = _read_tsv(tmp_path / "export/combined_marker_pairwise_distances.tsv")[0]
    assert pair["loci_compared"] == "0" and pair["comparison_status"] == "insufficient_overlap"
    assert not (tmp_path / "export/combined_marker_nj.tree").exists()


@pytest.mark.parametrize("query_file", ["classification/query_amplicons.fasta", "query_loci.fasta"])
def test_combined_marker_export_uses_current_alignment_query_amplicons(tmp_path, query_file):
    results = tmp_path / "results"
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "shared_identifier\tlatitude\tlongitude\nS1\t1\t2\nS2\t3\t4\n"
    )
    for sample_id, sequence in (("S1", "AAAGGATATCCGGG"), ("S2", "AAAGGATATCTGGG")):
        path = _write_calls(results, sample_id, {"L1": None})
        query = path.parent / query_file
        query.parent.mkdir(exist_ok=True)
        query.write_text(f">L1\n{sequence}\n")
        # The old output can disagree: it must never supply reference bases.
        (path.parent / "taxonomic_query_sequences.fasta").write_text(
            ">L1\nAAAGGATATCCGGG\n")
    panel = tmp_path / "panel.tsv"
    panel.write_text(
        "locus_id\tforward_primer\treverse_primer\tleft_flank_sequence\t"
        "right_flank_sequence\trepeat_motif\trepeat_unit_length_bp\n"
        "L1\tAAA\tCCC\tGG\tCC\tAT\t2\n"
    )

    export_myoga(
        results,
        metadata,
        tmp_path / "export",
        combined_markers=True,
        loci_path=panel,
        mafft_bin=str(_fake_export_mafft(tmp_path)),
    )

    matrix = _read_tsv(tmp_path / "export" / "combined_marker_distance_matrix.tsv")
    assert [row["sample_id"] for row in matrix] == ["S1", "S2"]
    assert matrix[0]["S2"] != ""
    statuses = _read_tsv(tmp_path / "export" / "combined_marker_sequence_status.tsv")
    assert all(query_file in row["source"] for row in statuses)


def test_combined_export_ignores_historical_reference_proxy(tmp_path):
    from mlvamaps.combined_marker_export import _retained_sample_sequences
    (tmp_path / "taxonomic_query_sequences.fasta").write_text(">L1\nAAAGGATATCCGGG\n")
    assert _retained_sample_sequences(tmp_path) == ({}, {})


def test_retained_assembly_evidence_is_masked_with_rich_panel(tmp_path):
    calls_path = _write_calls(tmp_path / "results", "S1", {"L1": 2})
    rows = _read_tsv(calls_path)
    rows[0]["evidence"] = "L1|contig|+|1-14"
    with calls_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=CALL_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    _write_gzip_fasta(
        calls_path.parent / "assembly_amplicons.fasta.gz",
        "L1|contig|+|1-14",
        "AAAGGATATCCGGG",
    )
    locus = Locus(
        locus_id="L1", forward_primer="AAA", reverse_primer="CCC",
        left_flank_sequence="GG", right_flank_sequence="CC",
        repeat_motif="AT", repeat_unit_length_bp=2,
    )

    # Selected assembly evidence also takes precedence over files left by an
    # earlier FASTQ run in the same directory.
    _write_gzip_fasta(calls_path.parent / "phylogeny/L1/query.fasta.gz", "old", "TTTT")
    (calls_path.parent / "query_locus_reconstruction.tsv").write_text(
        "locus_id\texported\trepeat_count\nL1\tno\t3\n")

    recovered, statuses = recover_masked_sequences(
        [SampleCalls("S1", calls_path, rows, ["L1"])],
        ["L1"],
        {"L1": locus},
    )

    assert recovered[("S1", "L1")].sequence == "AAAGGCCGGG"
    assert statuses[0]["status"] == "RECOVERED"


def test_neighbor_joining_preserves_quoted_sample_ids_exactly():
    labels = ["O'Brien sample", "plain"]
    tree = neighbor_joining_tree_from_matrix(
        labels, np.asarray([[0.0, 1.0], [1.0, 0.0]])
    )
    parsed_labels, _matrix = _tip_patristic_distance_matrix(_parse_newick(tree))
    assert set(parsed_labels) == set(labels)


@pytest.mark.parametrize("final_repeat,expected_status", [(2, "RECOVERED"), (3, "SEQUENCE_UNAVAILABLE")])
def test_reconstructed_query_uses_pcr_audit_and_must_match_final_allele(tmp_path, final_repeat, expected_status):
    calls_path = _write_calls(tmp_path / "results", "S1", {"L1": final_repeat})
    rows = _read_tsv(calls_path)
    # Calibrated PCR size can differ from observed sequence length after a
    # primer indel. The validated allele is the consistency check here.
    rows[0]["product_size_bp"] = "13"
    (calls_path.parent / "query_loci.fasta").write_text(">L1\nAAAGGATATCCGGG\n")
    (calls_path.parent / "query_locus_reconstruction.tsv").write_text(
        "locus_id\texported\trepeat_count\nL1\tyes\t2\n")
    locus = Locus("L1", forward_primer="AAA", reverse_primer="CCC",
                  left_flank_sequence="GG", right_flank_sequence="CC",
                  repeat_motif="AT", repeat_unit_length_bp=2)
    recovered, statuses = recover_masked_sequences(
        [SampleCalls("S1", calls_path, rows, ["L1"])], ["L1"], {"L1": locus})
    assert statuses[0]["status"] == expected_status
    assert bool(recovered) == (expected_status == "RECOVERED")


@pytest.mark.parametrize("marker", ["query_locus_reconstruction.tsv", "common_locus_calls.tsv"])
@pytest.mark.parametrize("stale_source", ["phylogeny/L1/query.fasta", "classification/query_amplicons.fasta",
                                          "local_locus_products.fasta", "local_assembly_pcr/matches.tsv"])
def test_rejected_reconstruction_cannot_reenter_combined_distances_through_fallback(tmp_path, stale_source, marker):
    calls_path = _write_calls(tmp_path / "results", "S1", {"L1": 3})
    rows = _read_tsv(calls_path)
    rows[0]["product_size_bp"] = ""  # FASTQ estimates retain counts without a selected product.
    # Earlier versions wrote a reconstruction audit; current FASTQ runs write common_locus_calls.tsv.
    (calls_path.parent / marker).write_text(
        "locus_id\texported\trepeat_count\nL1\tno\t2\n" if marker.startswith("query") else "sample\tlocus\n")
    stale = calls_path.parent / stale_source
    stale.parent.mkdir(parents=True, exist_ok=True)
    if stale.suffix == ".tsv":
        stale.write_text("primer_name\tproduct_seq\nL1\tAAAGGATATCCGGG\n")
    else:
        name = "L1_local_primary" if stale_source == "local_locus_products.fasta" else "L1"
        stale.write_text(f">{name}\nAAAGGATATCCGGG\n")
    locus = Locus("L1", forward_primer="AAA", reverse_primer="CCC",
                  left_flank_sequence="GG", right_flank_sequence="CC", repeat_motif="AT", repeat_unit_length_bp=2)
    recovered, statuses = recover_masked_sequences(
        [SampleCalls("S1", calls_path, rows, ["L1"])], ["L1"], {"L1": locus})
    assert not recovered
    assert statuses[0]["status"] == "SEQUENCE_UNAVAILABLE"
    assert rows[0]["repeat_count"] == "3"


def test_current_reconstruction_takes_precedence_over_old_sequence_exports(tmp_path):
    calls_path = _write_calls(tmp_path / "results", "S1", {"L1": 2})
    rows = _read_tsv(calls_path)
    (calls_path.parent / "query_loci.fasta").write_text(">L1\nAAAGGATATCCGGG\n")
    (calls_path.parent / "query_locus_reconstruction.tsv").write_text(
        "locus_id\texported\trepeat_count\nL1\tyes\t2\n")
    for filename in ("phylogeny/L1/query.fasta", "classification/query_amplicons.fasta"):
        path = calls_path.parent / filename
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(">L1\nAAAGGATATCTGGG\n")
    locus = Locus("L1", forward_primer="AAA", reverse_primer="CCC",
                  left_flank_sequence="GG", right_flank_sequence="CC", repeat_motif="AT", repeat_unit_length_bp=2)
    recovered, statuses = recover_masked_sequences(
        [SampleCalls("S1", calls_path, rows, ["L1"])], ["L1"], {"L1": locus})
    assert recovered[("S1", "L1")].sequence == "AAAGGCCGGG"
    assert statuses[0]["source"].endswith("/query_loci.fasta")
