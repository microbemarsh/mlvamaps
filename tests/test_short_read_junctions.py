import csv
import random
import shutil
from collections import Counter

import pytest

from mlvamaps.candidate_contexts import generate_candidate_contexts, write_candidate_contexts
from mlvamaps.cli import main
from mlvamaps.io import write_fasta, write_fastq, write_tsv
from mlvamaps.landmark_distances import LandmarkAccumulator, _fragment_interval
from mlvamaps.minimap_mapping import build_competitive_indexes
from mlvamaps.models import Locus, ReadRecord
from mlvamaps.sequence import revcomp


def prepare_sample(root, seed):
    rng = random.Random(seed)
    def dna(n):
        return "".join(rng.choices("ACGT", k=n))
    database = root / "database"
    database.mkdir(parents=True)
    loci, contigs, r1, r2 = [], [], [], []
    for name, bp in (("integer", 84), ("fractional", 86), ("gap", 240), ("broad", 240)):
        primer, left, right, reverse = (dna(n) for n in (20, 55, 55, 20))
        reference_bp = 16 + bp % 4
        locus = Locus(name, forward_primer=primer, reverse_primer=reverse, left_flank_sequence=left,
                      right_flank_sequence=right, repeat_motif="ACTG", repeat_unit_length_bp=4,
                      expected_product_size_bp=166, nominal_repeat_units=4,
                      expected_max_repeats=100)
        loci.append(locus)
        prefix, suffix = primer + left, right + revcomp(reverse)
        tract = ("ACTG" * 100)[:bp]
        write_fasta([("ref", prefix + tract[:reference_bp] + suffix)], database / f"{name}.fasta")
        contig = dna(400) + prefix + tract + suffix + dna(400)
        contigs.append((name, contig))
        for i in range(8):
            if name in {"gap", "broad"}:
                outer = (60 if i < 4 else 88) if name == "gap" else 72
                left_bases = outer // 2 + i % 4
                size, read_bp = bp + outer, 100
            else:
                left_bases, size, read_bp = 11 + i % 6, 300 + 4 * i, bp + 27
            start = 400 + len(prefix) - left_bases
            fragment = contig[start:start + size]
            if i % 2:
                fragment = revcomp(fragment)
            first, second = fragment[:read_bp], revcomp(fragment[-read_bp:])
            r1.append(ReadRecord(f"{name}-{i}/1", first, None))
            r2.append(ReadRecord(f"{name}-{i}/2", second, None))
    write_fasta(contigs, root / "sample.fa")
    write_fastq(r1, root / "r1.fastq.gz")
    write_fastq(r2, root / "r2.fastq.gz")
    write_tsv([vars(locus) for locus in loci], root / "panel.tsv", list(vars(loci[0])))
    assets = write_candidate_contexts(generate_candidate_contexts(loci, database), database / "competitive_mapping")
    build_competitive_indexes(assets["fasta"], database / "competitive_mapping")
    (database / "manifest.json").write_text("{}")


@pytest.mark.skipif(not shutil.which("minimap2") or not shutil.which("sassy"), reason="requires native callers")
@pytest.mark.parametrize("seed", [813, 1913, 3019])
def test_paired_gzip_counts_and_intervals_against_assembly(tmp_path, seed):
    prepare_sample(tmp_path, seed)
    common = ["call", "-p", str(tmp_path / "panel.tsv"), "--sample-id", "sample", "-t", "2", "--quiet"]
    fq = ["-i", "sr", "--fq1", str(tmp_path / "r1.fastq.gz"), "--fq2", str(tmp_path / "r2.fastq.gz"),
          "--database", str(tmp_path / "database"), "--sample-mode", "isolate"]
    def run(name, args):
        output = tmp_path / name
        assert main([*common, *args, "-o", str(output)]) == 0
        with (output / "calls.tsv").open() as handle:
            return {r["locus_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    assembly = run("assembly", ["-i", str(tmp_path / "sample.fa")])
    default = run("default", fq)
    bounded = run("bounded", [*fq, "--short-fragment-bounds", "300", "328"])
    with (tmp_path / "bounded" / "landmark_distances.tsv").open() as handle:
        audit = {r["locus_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    for name, count in (("integer", "21"), ("fractional", "21.5")):
        assert assembly[name]["repeat_count"] == default[name]["repeat_count"] == bounded[name]["repeat_count"] == count
        assert default[name]["genotype_status"] == "DIRECT_SPAN"
        assert int(audit[name]["read_end_span_molecules"]) == 8
    for name in ("gap", "broad"):
        assert assembly[name]["repeat_count"] == "60"
        assert default[name]["repeat_count"] == bounded[name]["repeat_count"] == ""
        assert audit[name]["opposite_flank_pairs"] == "8"
    assert bounded["gap"]["genotype_status"] == "CONDITIONAL_FRAGMENT_RANGE"
    assert bounded["gap"]["predicted_repeat_count"] == audit["gap"]["calibrated_fragment_range_count"] == "60"
    assert audit["gap"]["fragment_tract_low_bp"] == audit["gap"]["fragment_tract_high_bp"] == "240"
    assert (audit["broad"]["fragment_tract_low_bp"], audit["broad"]["fragment_tract_high_bp"]) == ("228", "256")
    assert not audit["broad"]["calibrated_fragment_range_count"]
    with (tmp_path / "bounded" / "mlva_fingerprint.tsv").open() as handle:
        fp = next(csv.DictReader(handle, delimiter="\t"))
    assert [fp[n] for n in ("integer", "fractional", "gap", "broad")] == ["21", "21.5", "", ""]
    if seed == 813:
        shifted = run("shifted", [*fq, "--short-fragment-bounds", "304", "332"])
        assert shifted["gap"]["predicted_repeat_count"] == "61"
        assert shifted["gap"]["repeat_count"] == ""


def test_clipped_ends_reject_competitor_single_substitution_and_internal_mismatch():
    left, right = "TGGTACACTTATTGCGAGCAG", "CTTTCGGTACTGGCTCAACCC"
    tract = "ACTG" * 12
    locus = Locus("one", left_flank_sequence=left, right_flank_sequence=right, repeat_motif="ACTG")
    refs = {"one": [("ref", left + tract + right)]}
    def measure(panel, reads):
        collector = LandmarkAccumulator(panel, refs, read_end_spans=True)
        for seq in reads:
            collector.add(seq, revcomp(seq))
        return collector.rows()[0]
    reads = [left[-i:] + tract + right[:27-i] for i in range(11, 17)]
    row = measure([locus], reads)
    assert (row["direct_molecules"], row["read_end_span_molecules"], row["direct_tract_bp"]) == (6, 6, 48)
    changed = reads[0][:27] + ("T" if reads[0][27] == "A" else "A") + reads[0][28:]
    assert measure([locus], [changed, *reads[1:]])["status"] == "read_end_sequence_disagreement"
    # A clipped word in the middle of a read cannot bypass a mismatching outer flank.
    assert measure([locus], ["NNNNNN" + reads[0]] * 4)["direct_tract_bp"] is None
    seed = left[-11:] + tract[:6]
    competitor = Locus("other", left_flank_sequence=revcomp(seed[:-1] + "A"),
                       right_flank_sequence="ACGACATCACAACCTAG", repeat_motif="GATA")
    assert measure([locus, competitor], reads)["direct_tract_bp"] is None


def test_fragment_limits_require_consistent_replicated_endpoints():
    limits = (300, 328)
    assert _fragment_interval(Counter({60: 5, 88: 1}), limits, 3) == ("unreplicated_endpoint", 240, 240)
    assert _fragment_interval(Counter({60: 5, 89: 1}), limits, 3) == ("inconsistent", None, None)
    assert _fragment_interval(Counter({60: 2}), limits, 3) == ("insufficient_pairs", None, None)


def test_opposite_arms_require_intact_sequence_and_inward_ends():
    left, right = "TGGTACACTTATTGCGAGCAG", "CTTTCGGTACTGGCTCAACCC"
    locus = Locus("one", left_flank_sequence=left, right_flank_sequence=right, repeat_motif="ACTG")
    collector = LandmarkAccumulator([locus], {}, fragment_bounds=(200, 220))
    first, second = left + "ACTG" * 10, revcomp("ACTG" * 10 + right)
    for a, b in [(first, None), (first, first), (revcomp(first), revcomp(second)),
                 ("N" + first, second), (first, "N" + second), (first, second)]:
        collector.add(a, b)
    row, = collector.rows()
    assert (row["opposite_flank_pairs"], row["fragment_range_status"]) == (1, "insufficient_pairs")
