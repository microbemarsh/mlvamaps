import gzip

import pytest

from mlvamaps.alignment_evidence import CandidateAlignment
from mlvamaps.candidate_contexts import CandidateContext
from mlvamaps.io import read_fastq
from mlvamaps.models import Locus, ReadPair, ReadRecord
from mlvamaps.short_read_evidence import extract_short_read_evidence
from mlvamaps.short_read_fragments import RecruitedFragment










@pytest.mark.parametrize("cigar,delta", [("50M1I50M", .25), ("50M3D47M", -.75),
    ("39M4I61M", 0), ("61M4I39M", 0), ("35M4D61M", 0), ("59M3D38M", -.25)])
def test_repeat_indels_preserve_partial_units_and_exclude_flank_bases(cigar, delta):
    from mlvamaps.short_read_evidence import _repeat_indel_delta
    context = CandidateContext("c", "L", "A" * 100, 5, 4, 40, 60, "", "")
    row = CandidateAlignment("m", "m", None, "L", "c", 5, "r", 100, 60, 1, 1, 1,
                             0, 100, 0, 100, cigar, "", True, False, False)
    assert _repeat_indel_delta(row, context) == delta














def test_ambiguous_boundaries_survive_fragment_extraction():
    from mlvamaps.sequence import revcomp
    locus = Locus("L", forward_primer="ACGTTAGCTAGTCGTACGAT", reverse_primer="TGCATCAGTCGATGCTAGCA",
        left_flank_sequence="GACTGACCTGATCGACGTTAGCTA", right_flank_sequence="CCGTAACCGGTTAGGCTACTGAC",
        repeat_motif="ATGC", repeat_unit_length_bp=4)
    sequence = (locus.forward_primer + locus.left_flank_sequence + "ATGC" * 2
                + locus.left_flank_sequence + "ATGC" * 5 + locus.right_flank_sequence + revcomp(locus.reverse_primer))
    read = ReadRecord("m", sequence, "I" * len(sequence))
    fragments = {"L": {"m": RecruitedFragment(ReadPair("m", read), True, True, False)}}
    evidence = extract_short_read_evidence([], [], [locus], recruited_fragments=fragments)
    assert evidence[0].measured_repeat_count is not None
    assert "boundary_ambiguous" in evidence[0].quality_flags
    assert evidence[0].repeat_sigma >= 1


@pytest.mark.parametrize("content", [b"@\nACGT\n+\nIIII\n", b"@x\n\n+\n\n", b"@x\nACGT\n+\nIII\n"])
def test_malformed_records_fail_instead_of_creating_missing_genotypes(tmp_path, content):
    path = tmp_path / "reads.fastq"
    path.write_bytes(content)
    with pytest.raises(ValueError, match="FASTQ"):
        list(read_fastq(path))


def test_truncated_gzip_is_an_error_and_empty_fastq_has_zero_records(tmp_path):
    path = tmp_path / "reads.fastq.gz"
    path.write_bytes(gzip.compress(b"@x\nACGT\n+\nIIII\n")[:-8])
    with pytest.raises(ValueError, match="FASTQ"):
        list(read_fastq(path))
    path.write_bytes(gzip.compress(b""))
    assert list(read_fastq(path)) == []


def test_duplicate_fastq_ids_are_rejected_at_ingestion(tmp_path):
    from mlvamaps.io import read_fastq_pairs
    path = tmp_path / "reads.fastq"
    path.write_text("@m\nACGT\n+\nIIII\n@m\nTGCA\n+\nIIII\n")
    with pytest.raises(ValueError, match="Duplicate FASTQ molecule"):
        list(read_fastq_pairs(path))
