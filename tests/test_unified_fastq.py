
from pathlib import Path

from mlvamaps.candidate_contexts import candidate_repeat_counts, generate_candidate_contexts, write_candidate_contexts
from mlvamaps.models import Locus
from mlvamaps.minimap_mapping import build_competitive_indexes
from mlvamaps.unified_fastq import taxonomic_query_sequences


def _locus() -> Locus:
    return Locus(
        "L1", forward_primer="AAAA", reverse_primer="CCCC",
        left_flank_sequence="GGGG", right_flank_sequence="TTTT",
        repeat_motif="AT", repeat_unit_length_bp=2,
        expected_min_repeats=2, expected_max_repeats=5, nominal_repeat_units=3,
    )


def test_taxonomic_query_exports_only_products_behind_accepted_calls():
    calls = [{"locus": "L1", "repeat_count": 3, "status": "called"}]
    assert taxonomic_query_sequences(calls, {}) == {}
    assert taxonomic_query_sequences(calls, {"L1": "ACGT"}) == {"L1": "ACGT"}
    calls[0]["status"] = "low_coverage"
    assert taxonomic_query_sequences(calls, {"L1": "ACGT"}) == {}


def test_candidate_generation_is_bounded_and_structured():
    contexts = generate_candidate_contexts([_locus()], maximum=4)
    assert [context.repeat_count for context in contexts] == [2, 3, 4]
    assert all(context.repeat_end - context.repeat_start == context.repeat_count * 2 for context in contexts)
    assert {context.row()["locus_id"] for context in contexts} == {"L1"}


def test_invalid_candidate_range_is_rejected():
    locus = Locus(
        "bad", repeat_motif="AT", repeat_unit_length_bp=2,
        expected_min_repeats=8, expected_max_repeats=4,
    )
    import pytest
    with pytest.raises(ValueError, match="Invalid candidate repeat range"):
        candidate_repeat_counts(locus, [6])


def test_candidates_preserve_backgrounds_and_deduplicate_provenance(tmp_path):
    locus = _locus()
    database = tmp_path / "database"
    database.mkdir()
    sequence = "AAAA" + "GGGG" + "AT" * 3 + "TTTT" + "GGGG"
    (database / "L1.fasta").write_text(
        f">R1\n{sequence}\n>R2\n{sequence}\n>R3\n{sequence[:-1]}A\n"
    )
    (database / "reference_metadata.tsv").write_text(
        "reference_id\ttaxon_id\ttaxon_name\n"
        "R1\t1\tone\nR2\t1\tone\nR3\t2\ttwo\n"
    )
    contexts = generate_candidate_contexts([locus], database, expansion=0)
    assert len(contexts) == 8
    assert {context.provenance_count for context in contexts} == {1, 2}
    assert len({context.background_id for context in contexts}) == 2
    paths = write_candidate_contexts(contexts, database / "competitive_mapping")
    assert paths["provenance_table"].is_file()
    assert {context.observed_or_synthetic for context in contexts} == {"observed", "synthetic"}


def test_calibrated_legacy_panel_uses_observed_repeat_sequence_as_template(tmp_path):
    """An N placeholder denotes an unknown motif, not an unusable VNTR."""
    locus = Locus(
        "legacy_4bp_32bp_4U",
        forward_primer="AAAA",
        reverse_primer="CCCC",
        repeat_motif="NNNN",
        repeat_unit_length_bp=4,
        expected_product_size_bp=32,
        nominal_repeat_units=4,
        expected_min_repeats=3,
        expected_max_repeats=5,
    )
    database = tmp_path / "database"
    database.mkdir()
    observed = "AAAA" + "TTTT" + "ATGC" * 4 + "GGGG" + "GGGG"
    (database / f"{locus.locus_id}.fasta").write_text(f">R1\n{observed}\n")
    (database / "reference_metadata.tsv").write_text(
        "reference_id\ttaxon_id\ttaxon_name\nR1\t1\tone\n"
    )

    contexts = generate_candidate_contexts([locus], database, expansion=0)

    assert [context.repeat_count for context in contexts] == [3, 4, 5]
    assert next(context for context in contexts if context.repeat_count == 4).sequence == observed
    assert all("N" not in context.sequence for context in contexts)


def test_legacy_panel_alleles_differ_in_the_repeat_not_in_the_flanks():
    from mlvamaps.candidate_contexts import repeat_interval

    locus = Locus("legacy_4bp_32bp_4U", forward_primer="AAAA", reverse_primer="CCCC",
                  repeat_unit_length_bp=4, expected_product_size_bp=32, nominal_repeat_units=4)
    assert repeat_interval("A" * 32, locus) == (8, 24)
    assert repeat_interval("A" * 40, locus) == (8, 32)
    assert repeat_interval("A" * 12, locus) == (8, 8)


def test_unusable_candidate_error_names_locus_and_missing_state(tmp_path):
    locus = Locus("unconfigured", forward_primer="AAAA", reverse_primer="CCCC")
    database = tmp_path / "database"
    database.mkdir()
    (database / "unconfigured.fasta").write_text(">R1\nAAAATTTTGGGG\n")

    import pytest
    with pytest.raises(ValueError, match="unconfigured: repeat-unit length is missing"):
        generate_candidate_contexts([locus], database)


def test_short_and_long_indexes_use_distinct_parameters(tmp_path, monkeypatch):
    commands = []
    executable = tmp_path / "minimap2"
    executable.write_text("test")
    monkeypatch.setattr("mlvamaps.minimap_mapping.shutil.which", lambda _name: str(executable))

    def fake_run(command, **kwargs):
        commands.append(command)
        Path(command[command.index("-d") + 1]).write_text("index")
        import subprocess
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr("mlvamaps.minimap_mapping.subprocess.run", fake_run)
    fasta = tmp_path / "candidate_contexts.fasta"
    fasta.write_text(">candidate0000001\nAAAA\n")
    indexes = build_competitive_indexes(fasta, tmp_path)
    assert indexes["short"].name == "short.mmi"
    assert indexes["long"].name == "long.mmi"
    assert commands[0][1:5] == ["-k", "21", "-w", "11"]
    assert commands[1][1:5] == ["-k", "11", "-w", "5"]
















def test_primer_recovery_rejects_tied_loci_and_different_product_sizes():
    from dataclasses import replace
    from mlvamaps.locus_assignment import assignments_from_pcr
    from mlvamaps.models import ReadRecord

    locus = _locus()
    other = replace(locus, locus_id="L2")
    read = ReadRecord("m1", "AAAAGGGGATATATTTTTGGGG", None)
    row = dict(reference_id="m1", primer_name="L1", full_len=22,
               fwd_mismatches=0, rev_mismatches=0, strand="+",
               fwd_start=0, fwd_end=4, rev_start=18, rev_end=22)
    assert assignments_from_pcr([read], [locus], [row], "sample")[0].passes_assignment_qc
    for competitor in (dict(row, primer_name="L2"), dict(row, full_len=24, rev_start=20, rev_end=24)):
        assert not assignments_from_pcr(
            [read], [locus, other], [row, competitor], "sample",
        )[0].passes_assignment_qc


def test_primer_rescue_keeps_disjoint_products_and_rejects_only_overlapping_competitors():
    from mlvamaps.locus_assignment import assignments_from_pcr
    from mlvamaps.models import ReadRecord
    from mlvamaps.sequence import revcomp

    loci = [Locus(name, forward_primer="AAAA", reverse_primer="CCCC") for name in ("A", "B")]
    read = ReadRecord("m", "ACGT" * 25, "".join(chr(33 + i % 40) for i in range(100)))
    first = dict(reference_id="m", primer_name="A", full_len=20, strand="+",
                 fwd_mismatches=0, rev_mismatches=0, fwd_start=0, fwd_end=4, rev_start=16, rev_end=20)
    second = dict(first, primer_name="B", strand="-", fwd_start=10, fwd_end=14, rev_start=26, rev_end=30)
    rows = assignments_from_pcr([read], loci, [first, second], "s", allow_multi_locus=True)
    assert len(rows) == 2 and all(row.passes_assignment_qc for row in rows)
    assert [row.assigned_locus for row in rows] == ["A", "B"]
    assert rows[0].oriented_sequence == read.sequence[:20]
    assert rows[1].oriented_sequence == revcomp(read.sequence)[10:30]
    assert rows[1].oriented_quality == read.quality[::-1][10:30]
    assert all((row.forward_start, row.reverse_end) == (0, 20) for row in rows)
    rejected = assignments_from_pcr([read], loci, [first, dict(first, primer_name="B"), second],
                                    "s", allow_multi_locus=True)
    assert len(rejected) == 2 and not rejected[0].passes_assignment_qc and rejected[1].passes_assignment_qc




