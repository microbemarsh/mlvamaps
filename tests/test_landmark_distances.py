import csv
from collections import Counter

from mlvamaps.cli import main
from mlvamaps.io import write_fastq, write_tsv
from mlvamaps.landmark_distances import LandmarkAccumulator, _opposite_flank_overhang, _solve
from mlvamaps.models import Locus, ReadRecord
from mlvamaps.sequence import revcomp


def test_stream_scans_overlapping_words_at_every_offset_and_retains_late_evidence():
    left, right = "TGGTACACTTATTGCGAGCAG", "CTTTCGGTACTGGCTCAACCC"
    locus = Locus("tract", left_flank_sequence=left, right_flank_sequence=right, repeat_motif="ACTG")
    collector = LandmarkAccumulator([locus], {})
    for k in (3, 9, 17, 21):
        scanner = LandmarkAccumulator([locus], {}, k=k)
        for pad in range(scanner.stride):
            seq = "N" * pad + left + left[-k:] + right + revcomp(left) + revcomp(right)
            expected = [(i, scanner.index[seq[i:i+k]]) for i in range(len(seq) - k + 1)
                        if seq[i:i+k] in scanner.index]
            assert sorted(scanner._hits(seq)) == expected

    product = left + "ACTG" * 5 + "A" + right
    for _ in range(1500):
        collector.add(product, revcomp(product))
    encode = str.maketrans("01", "AC")
    for i in range(1100):
        collector.add(f"{i:018b}".translate(encode))
    row, = collector.rows(round_tolerance=0)
    assert (row["direct_rounded_units"], row["direct_molecules"], row["informative_molecules"]) == (5.25, 1500, 1500)
    assert collector.metrics["landmark_scanned_fragments"] == 1101
    assert collector.metrics["landmark_reused_fragments"] == 1499
    assert collector.rows(round_tolerance=0) == [row]
    collector.add(left + "ACTG" * 6 + right)
    late, = collector.rows()
    assert (late["status"], late["direct_molecules"]) == ("conflicting_distances", 1501)


def test_conditional_chain_and_unobservable_duplication(tmp_path):
    left, right = "TGGTACACTTATTGCGAGCAG", "CTTTCGGTACTGGCTCAACCC"
    motif, island = "ACTG", "TTAGGCAGACGATGAA"
    locus = Locus("tract", left_flank_sequence=left, right_flank_sequence=right, repeat_motif=motif)
    panel = tmp_path / "panel.tsv"
    write_tsv([vars(locus)], panel, list(vars(locus)))
    reference = tmp_path / "tract.fasta"
    reference.write_text(f">ref\n{left}{motif * 5}{island}{motif * 6}{right}\n")
    prefix, suffix = left + motif * 20, motif * 24 + right
    small = prefix + island + suffix
    large = prefix + island + motif * 44 + island + suffix
    assert len(large) - len(small) == 48 * len(motif)
    # The exact same observations are possible under both sample genomes.
    windows = []
    for cut in (0, 1, 2):
        n, m = len(prefix) + len(island) + 6, len(suffix) + len(island) + 6
        for seq in (small, large):
            assert seq[cut:n] == small[cut:n]
            assert seq[-m:len(seq)-cut] == small[-m:len(small)-cut]
        windows.extend([small[cut:n], revcomp(small[-m:len(small)-cut])])
    reads = tmp_path / "reads.fq"
    output = tmp_path / "out.tsv"
    def run(sequences, *, extra=(), mates=None):
        write_fastq([ReadRecord(str(i), s, None) for i, s in enumerate(sequences)], reads)
        args = ["landmark-distances", "-p", str(panel), "-i", str(reads), "-o", str(output), *extra]
        if mates is not None:
            mate_path = tmp_path / "mates.fq"
            write_fastq([ReadRecord(str(i), s, None) for i, s in enumerate(mates)], mate_path)
            args += ["--mates", str(mate_path)]
        assert main(args) == 0
        with output.open() as handle:
            return next(csv.DictReader(handle, delimiter="\t"))

    assert run(windows)["status"] == "disconnected"
    db = ["--database", str(reference)]
    row = run(windows, extra=db)
    assert (row["status"], row["conditional_tract_units"], row["direct_tract_units"],
            row["direct_molecules"]) == ("conditional_chain", "48.0", "", "0")
    assert (row["informative_molecules"], row["chain_min_edge_molecules"]) == ("6", "3")
    assert run([small] * 2, extra=db, mates=[revcomp(small)] * 2)["status"] == "disconnected"
    assert run([windows[0]] * 3, mates=[windows[1]] * 3)["status"] == "disconnected"
    row = run([small, revcomp(small), small], extra=db)
    assert (row["status"], row["direct_tract_units"], row["conditional_tract_units"]) == ("direct_span", "48.0", "")
    assert run(windows + [large], extra=db)["status"] == "repeated_or_reversed_landmark"
    assert run([small] * 3, mates=[revcomp(large)] * 3)["status"] == "conflicting_mates"
    assert run([left + right] * 3)["direct_tract_units"] == "0.0"
    # A second reference explicitly carrying the duplicate excludes these words.
    with reference.open("a") as handle:
        handle.write(f">duplicated\n{large}\n")
    assert run(windows, extra=db)["status"] == "disconnected"


def test_contradictory_cycle_including_one_weak_observation():
    for support in (1, 3):
        edges = {("left", "middle"): Counter({20: 3}), ("middle", "right"): Counter({30: 3}),
                 ("left", "right"): Counter({51: support})}
        assert _solve(edges, 3) == ("inconsistent_cycle", None)
    off_path = {("left", "right"): Counter({50: 3}), ("a", "b"): Counter({7: 3}),
                ("b", "c"): Counter({9: 3}), ("a", "c"): Counter({30: 3})}
    assert _solve(off_path, 3) == ("inconsistent_cycle", None)


def test_boundary_extension_and_censored_lengths(tmp_path):
    left = "GAGCCGATAGGCCATACTCCTGCGTTAAACCAACCAGTGC"
    right = "CGACAGACTCCTAGAGGATTTGTAGACAGTCCGACGCTGA"
    locus = Locus("test", left_flank_sequence=left, right_flank_sequence=right, repeat_motif="ACTG")
    panel, output = tmp_path / "panel.tsv", tmp_path / "out.tsv"
    write_tsv([vars(locus)], panel, list(vars(locus)))

    def run(sequences, mates=None, exact=False):
        args = ["landmark-distances", "-p", str(panel), "-o", str(output)]
        for filename, flag, records in (("r1.fq", "-i", sequences), ("r2.fq", "--mates", mates)):
            if records is not None:
                path = tmp_path / filename
                write_fastq([ReadRecord(str(i), seq, None) for i, seq in enumerate(records)], path)
                args += [flag, str(path)]
        assert main(args + (["--exact-boundaries"] if exact else [])) == 0
        with output.open() as handle:
            return next(csv.DictReader(handle, delimiter="\t"))

    tract = "ACTG" * 9 + "AC"
    def mutate(seq, i):
        return seq[:i] + ("C" if seq[i] == "A" else "A") + seq[i+1:]

    for product in (mutate(left, len(left)-9) + tract + right,
                    left + tract + mutate(right, 8)):
        reads = [product, revcomp(product), product]
        assert run(reads, exact=True)["direct_tract_bp"] == ""
        restored = run(reads)
        assert (restored["direct_tract_bp"], restored["direct_rounded_units"],
                restored["rescued_boundary_molecules"]) == ("38", "9.5", "3")
    assert run([left[:-1] + tract + right] * 3)["direct_tract_bp"] == ""
    bad_guard = mutate(mutate(left, len(left)-9), len(left)-26)
    assert run([bad_guard + tract + right] * 3)["direct_tract_bp"] == ""
    # Repeated outer seeds in another supplied locus cannot recruit this one.
    competitor = Locus("other", left_flank_sequence=left[:-17] + right[-17:],
                       right_flank_sequence=revcomp(left[:17]), repeat_motif="ACTG")
    write_tsv([vars(locus), vars(competitor)], panel, list(vars(locus)))
    assert run([mutate(left, len(left)-9) + tract + right] * 3)["direct_tract_bp"] == ""
    write_tsv([vars(locus)], panel, list(vars(locus)))

    left_part = left + "ACTG" * 12
    right_part = "TGAC" * 13 + right
    row = run([left_part, revcomp(left_part), right_part], mates=[revcomp(left_part)] * 3)
    assert row["status"] == "lower_bound_only"
    assert row["direct_tract_bp"] == row["conditional_tract_bp"] == ""
    expected = 48 - _opposite_flank_overhang("ACTG", right[:17])
    assert int(row["tract_lower_bound_bp"]) == expected
    assert row["lower_bound_molecules"] == "3"
    assert run([left_part] * 2, mates=[revcomp(left_part)] * 2)["tract_lower_bound_bp"] == ""
    raw = run([left + tract + right] * 3 + [left_part] * 3)
    assert (raw["status"], raw["direct_tract_bp"]) == ("conflicting_lower_bound", "")
    # A terminal piece of the opposing flank must never increase the bound above truth.
    near = Locus("test", left_flank_sequence=left, right_flank_sequence="ACTGACTGCGTCCATGG" + right,
                 repeat_motif="ACTG")
    write_tsv([vars(near)], panel, list(vars(locus)))
    assert int(run([left_part + "ACTGACTG"] * 3)["tract_lower_bound_bp"]) <= 48
    assert _opposite_flank_overhang("ACTG", "ACTGAATGACTGACTGA") is None
