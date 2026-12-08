import random
import shutil
from dataclasses import replace

import pytest

from mlvamaps.alignment_evidence import CandidateAlignment
from mlvamaps.allele_inference import InferenceThresholds
from mlvamaps.candidate_contexts import CandidateContext
from mlvamaps.io import ReadSpool
from mlvamaps.long_read_evidence import flank_error_model, refine_repeat_sequence
from mlvamaps.models import Locus, ReadRecord
from mlvamaps.qc import filter_reads


def test_spooled_qc_uses_one_stream_and_preserves_quality_and_random_access():
    records = (ReadRecord(str(i), "ACGT" * 20, "I" * 80) for i in range(100))
    with ReadSpool() as spool:
        kept, qc = filter_reads(records, retained=spool)
        assert kept is spool and len(spool) == 100 and qc[0]["value"] == 100
        assert next(iter(spool)) == spool.get("0")
        assert spool.get("99").quality == "I" * 80
        assert all(isinstance(offset, int) for offset in spool.offsets.values())
    assert spool.handle.closed


@pytest.mark.skipif(not shutil.which("minimap2"), reason="minimap2 is not installed")
@pytest.mark.parametrize("technology", ["ont", "ont-hq", "hifi"])
def test_a_genomic_read_sharing_only_a_seed_with_a_locus_is_not_mapped(tmp_path, technology):
    from mlvamaps.minimap_mapping import map_reads_to_candidates_bam

    rng = random.Random(7)
    product = "".join(rng.choices("ACGT", k=300))
    background = "".join(rng.choices("ACGT", k=2000))
    # Two alleles of one locus: every read at the locus is aligned to both.
    alleles = {"short": product, "long": product[:160] + product[140:160] + product[160:]}
    (tmp_path / "contexts.fasta").write_text("".join(f">{name}\n{sequence}\n" for name, sequence in alleles.items()))
    # Mismatched neighbours keep the 18 shared bases from extending by chance.
    different = str.maketrans("ACGT", "CGTA")
    reads = {"chance": background[:1000] + product[96:100].translate(different) + product[100:118]
                       + product[118:122].translate(different) + background[1000:],
             "overlap": background[:1000] + product[:30]}
    (tmp_path / "reads.fastq").write_text(
        "".join(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n" for name, sequence in reads.items()))
    rows = map_reads_to_candidates_bam(
        tmp_path / "contexts.fasta", tmp_path / "reads.fastq", None,
        [CandidateContext(name, "L", sequence, len(sequence) // 20, 20, 140, len(sequence) - 140, "", "")
         for name, sequence in alleles.items()], tmp_path / "reads.bam", 1, technology,
        query_reads={name: ReadRecord(name, sequence, "I" * len(sequence)) for name, sequence in reads.items()})
    assert sorted((row.molecule_id, row.candidate_id) for row in rows) == [("overlap", "long"), ("overlap", "short")]
    # Both alignments hold the same copy of the read's bases, not one each.
    assert rows[0].query_sequence is rows[1].query_sequence






def test_native_motif_refinement_is_bounded_and_reports_limits():
    limits = InferenceThresholds()
    scores, reason = refine_repeat_sequence("ATGC" * 8, "ATGC", limits)
    assert not reason and max(scores, key=scores.get) == 8
    scores, reason = refine_repeat_sequence("ATGC" * 3 + "A" + "ATGC" * 5, "ATGC", limits)
    assert not reason and max(scores, key=scores.get) == 8
    assert refine_repeat_sequence("A" * 10001, "A", limits)[1] == "alignment_resource_limit"
    assert refine_repeat_sequence("ATGC" * 8, "ATGC", replace(limits, maximum_candidates=2))[1] == "candidate_limit"


def test_error_model_counts_independent_flanks_and_excludes_repeat_indels():
    context = CandidateContext("c", "L", "A" * 240, 10, 4, 100, 140, "", "")
    prototype = CandidateAlignment("m", "m", None, "L", "c", 10, "ref", 240, 60, .99,
        1, 1, 0, 240, 0, 240, "100M4I140M", ":100+aaaa:140", True, False, False)
    rows = [replace(prototype, molecule_id=str(i)) for i in range(20)]
    model = flank_error_model(rows, [context])
    assert model["source"] == "pooled_flanks" and model["flank_bases"] == 4000
    assert model["insertion"] == .001
    assert flank_error_model(rows * 3, [context]) == model
    assert flank_error_model(rows[:2], [context])["source"] == "conservative_prior"


def test_rescued_products_share_ont_uncertainty_and_refinement_limits():
    from mlvamaps.long_read_evidence import long_read_measurement_metadata
    from mlvamaps.locus_measurement import measure_locus_product
    locus = Locus("L", left_flank_sequence="GACTGACCTGATCGACGTTAGCTA",
                  right_flank_sequence="CCGTAACCGGTTAGGCTACTGAC", repeat_motif="ATGC", repeat_unit_length_bp=4)
    sequence = locus.left_flank_sequence + "ATGC" * 100 + locus.right_flank_sequence
    measurement = measure_locus_product(sequence, locus, "I" * len(sequence))
    model = flank_error_model([], [])
    metadata = long_read_measurement_metadata(measurement, locus, model, InferenceThresholds())
    assert metadata["error_model"] == model
    assert metadata["repeat_sigma"] > measurement.metadata["repeat_sigma"]
    noisy = replace(measurement, repeat_motif_identity=.5)
    limited = long_read_measurement_metadata(noisy, locus, model, InferenceThresholds(), refine=False)
    assert limited["refinement_fallback"] == "refinement_read_limit"




def test_bounded_anchor_search_matches_searching_the_same_window():
    from mlvamaps.locus_measurement import find_anchor
    pattern = "ACGTACGACAGTCGATGCAA"
    for index in range(len(pattern)):
        window = "TT" + pattern[:index] + "T" + pattern[index + 1:] + "GG"
        sequence = "CGATCG" + window + "AACCGG"
        expected = find_anchor(pattern, window, 2)
        bounded = find_anchor(pattern, sequence, 2, 6, len(sequence) - 6)
        assert expected is not None and bounded is not None
        assert (bounded.start - 6, bounded.end - 6, bounded.edit_distance) == (expected.start, expected.end, expected.edit_distance)
