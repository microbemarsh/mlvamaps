"""Read-pair repeat length model on simulated paired-end libraries."""
import random

import pytest

from mlvamaps.allele_inference import apply_length_estimates
from mlvamaps.candidate_contexts import CandidateContext
from mlvamaps.models import Locus, ReadPair, ReadRecord
from mlvamaps.repeat_length_model import (
    LengthEstimate, RepeatPairCounter, estimate_repeat_lengths, locus_geometries)
from mlvamaps.sequence import revcomp
from mlvamaps.short_read_fragments import RecruitedFragment


def _library(copies, coverage, seed, known=8, mean=350, sd=35, read=150, shared_motif=False):
    """Loci in random genomic context, sequenced as FR pairs from both strands.

    ``shared_motif`` gives the last locus the first locus's motif.
    """
    rng = random.Random(seed)
    dna = lambda n: "".join(rng.choices("ACGT", k=n))  # noqa: E731
    loci, contexts, pools, truth = [], [], {}, {}
    for index, count in enumerate([rng.randint(3, 12) for _ in range(known)] + copies):
        name, motif = f"L{index}", dna(6)
        if shared_motif and index == known + len(copies) - 1:
            motif = loci[0].repeat_motif
        forward, left, right, reverse = dna(20), dna(80), dna(80), dna(20)
        lf, rf = forward + left, right + reverse
        genome = dna(2500) + lf + motif * count + rf + dna(2500)
        reference = lf + motif * 4 + rf
        contexts.append(CandidateContext(f"{name}_ref", name, reference, 4, 6, len(lf), len(lf) + 24,
                                         left, right, repeat_motif=motif, source="observed"))
        loci.append(Locus(name, forward_primer=forward, reverse_primer=revcomp(reverse), left_flank_sequence=left,
                          right_flank_sequence=right, repeat_motif=motif, repeat_unit_length_bp=6,
                          expected_product_size_bp=len(reference), nominal_repeat_units=4))
        pairs = []
        for i in range(int(coverage * len(genome) / (2 * read))):
            size = max(read, int(rng.gauss(mean, sd)))
            start = rng.randrange(len(genome) - size)
            fragment = genome[start:start + size]
            if rng.random() < .5:
                fragment = revcomp(fragment)
            pairs.append(ReadPair(f"{name}_{i}", ReadRecord(f"{name}_{i}/1", fragment[:read]),
                                  ReadRecord(f"{name}_{i}/2", revcomp(fragment[-read:]))))
        pools[name] = pairs
        truth[name] = 6 * count
    geometries = locus_geometries(loci, contexts)
    counter = RepeatPairCounter(geometries)
    for pairs in pools.values():
        for pair in pairs:
            counter.add(pair)
    pools = {name: {pair.molecule_id: RecruitedFragment(pair, False, False, False) for pair in pairs}
             for name, pairs in pools.items()}
    known_lengths = {f"L{i}": truth[f"L{i}"] for i in range(known)}
    return loci, geometries, pools, counter, known_lengths, truth


def test_lengths_from_spanning_pairs_to_beyond_the_fragment_length():
    loci, geometries, pools, counter, known, truth = _library([2, 10, 58, 150, 400], coverage=100, seed=101)
    estimates, (mu, sigma) = estimate_repeat_lengths(geometries, pools, known, counter)
    # The library is calibrated in-sample from loci with a rebuilt product.
    assert abs(mu - 350) <= 10 and abs(sigma - 35) <= 8
    for name, estimate in estimates.items():
        assert estimate.low_bp <= truth[name] <= estimate.high_bp, (name, truth[name], estimate)
        # Within one 6 bp unit while pairs span the tract; within 10% beyond it.
        assert abs(estimate.best_bp - truth[name]) <= max(6, 0.1 * truth[name]), (name, estimate)
    assert estimates["L8"].low_bp == estimates["L8"].high_bp == 12


def test_without_pure_repeat_pairs_a_long_tract_is_only_a_lower_bound():
    loci, geometries, pools, _counter, known, truth = _library([400], coverage=30, seed=7)
    estimates, _library_fit = estimate_repeat_lengths(geometries, pools, known, None)
    estimate = estimates["L8"]
    assert estimate.high_bp is None and estimate.low_bp <= truth["L8"]


def test_a_motif_shared_with_resolved_loci_still_bounds_a_long_tract():
    loci, geometries, pools, counter, known, truth = _library([400], coverage=30, seed=7, shared_motif=True)
    assert "L8" in counter.shared and counter.group_counts
    estimates, _library_fit = estimate_repeat_lengths(geometries, pools, known, counter)
    estimate = estimates["L8"]
    # The resolved locus's short tract holds no pure-repeat pairs, so the pool is L8's.
    assert estimate.high_bp is not None
    assert abs(estimate.best_bp - truth["L8"]) <= 0.15 * truth["L8"], estimate


def test_pure_repeat_pairs_need_both_reads_inside_the_tract():
    loci, geometries, _pools, _counter, _known, _truth = _library([3], coverage=1, seed=3, known=1)
    counter = RepeatPairCounter(geometries)
    motif = loci[1].repeat_motif
    inside = motif * 30
    counter.add(ReadPair("in", ReadRecord("in/1", inside[:150]), ReadRecord("in/2", revcomp(inside[:150]))))
    partial = "ACGT" * 10 + inside[:110]
    counter.add(ReadPair("edge", ReadRecord("edge/1", partial), ReadRecord("edge/2", inside[:150])))
    assert counter.counts == {"L1": 1}


@pytest.mark.parametrize("estimate,expected,confidence", [
    (LengthEstimate(24, 24, 24), ("4", "4", "4", "4"), "moderate"),
    (LengthEstimate(24, 18, 30), ("4", "4", "3", "5"), "low"),
    (LengthEstimate(60, 42, None), ("10", "10", "7", ""), "low"),
])
def test_estimates_always_fill_the_most_likely_count(estimate, expected, confidence):
    loci, geometries, _pools, _counter, _known, _truth = _library([4], coverage=1, seed=5, known=0)
    call = {"locus": "L0", "status": "detected_unresolved"}
    estimate.support = {"spanning": 3}
    apply_length_estimates([call], loci, geometries, {"L0": estimate}, (350.0, 35.0))
    assert call["status"] == "estimated"
    assert tuple(str(call[field]) for field in (
        "repeat_count", "predicted_repeat_count", "repeat_interval_low", "repeat_interval_high")) == expected
    assert call["confidence"] == confidence
