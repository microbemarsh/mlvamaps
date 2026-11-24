"""Compare two FASTQ callers and a boundary-only ablation on identical reads."""
import argparse
import csv
import random
from collections import Counter, defaultdict
from pathlib import Path

from mlvamaps.candidate_contexts import generate_candidate_contexts, write_candidate_contexts
from mlvamaps.cli import main
from mlvamaps.io import write_fastq, write_tsv
from mlvamaps.landmark_distances import _marker_index, _observe
from mlvamaps.minimap_mapping import build_competitive_indexes
from mlvamaps.models import Locus, ReadRecord
from mlvamaps.sequence import revcomp


def prepare(root, seed, paired, refinements=False):
    rng = random.Random(seed)
    database = root / "database"
    database.mkdir(parents=True)
    loci, first, mates, truth = [], [], [], {}
    cases = ("direct", "chain", "pure_gap", "weak_link", "indel_disagreement",
             "visible_duplicate", "hidden_duplicate", "systematic_deletion")
    if refinements:
        cases += ("substitution_span", "substitution_chain", "boundary_deletion", "contradictory_partial")
    span_cases = {"direct", "systematic_deletion", "substitution_span", "boundary_deletion", "contradictory_partial"}
    for case in cases:
        primer, left, right, reverse, island = ("".join(rng.choices("ACGT", k=n)) for n in (20, 40, 40, 20, 16))
        motif = "ACTG"
        a, b = (rng.randint(16, 23) for _ in range(2)) if paired else (rng.randint(140, 175) for _ in range(2))
        if paired and case in span_cases:
            a, b = 2, 3
        if case == "boundary_deletion":
            left = left[:-1] + "C"  # The read then presents the motif's A at the junction.
        if case == "pure_gap":
            island = motif * 4
        # Reference distances differ from sample distances on both sides.
        reference = primer + left + motif * 8 + island + motif * 11 + right + revcomp(reverse)
        (database / f"{case}.fasta").write_text(f">ref\n{reference}\n")
        locus = Locus(case, forward_primer=primer, reverse_primer=reverse, left_flank_sequence=left,
                      right_flank_sequence=right, repeat_motif=motif, repeat_unit_length_bp=4,
                      expected_product_size_bp=len(reference), nominal_repeat_units=23,
                      expected_max_repeats=500)
        loci.append(locus)
        sample_left = left
        if case.startswith("substitution"):
            sample_left = left[:-9] + ("C" if left[-9] == "A" else "A") + left[-8:]
        if case == "boundary_deletion":
            sample_left = left[:-1]
        prefix = primer + sample_left + motif * a
        partial = motif[:2] if case == "substitution_span" else ""
        suffix = motif * b + partial + right + revcomp(reverse)
        hidden = motif * (a + b) + island if case.endswith("duplicate") else ""
        tract = motif * a + island + hidden + motif * b + partial
        truth[case] = len(tract) / len(motif)
        if truth[case].is_integer():
            truth[case] = int(truth[case])
        if case == "contradictory_partial":
            truth[case] = None  # Mixed source lengths have no single truth count.
        product = prefix + island + hidden + suffix
        # Observe the *outermost* copies. With a hidden duplicate, the two
        # end windows are identical to those of a shorter one-copy structure.
        for side in range(2):
            for replicate in range(2 if case == "weak_link" and side else 4):
                if case == "contradictory_partial" and side == 1:
                    seq = left + motif * (a + b + 20 + replicate)
                elif case in span_cases:
                    observed = product
                    if case == "systematic_deletion":
                        cut = len(primer) + len(left)
                        observed = product[:cut] + product[cut + len(motif):]
                    seq = observed if not paired else observed[len(primer) + replicate:-len(reverse) - replicate]
                elif side == 0:
                    seq = product[len(primer) + replicate:len(prefix) + len(island) + 20 + replicate]
                else:
                    start = len(prefix) + len(hidden) - 20 - replicate
                    seq = product[start:len(product) - len(reverse) - replicate]
                if case == "indel_disagreement" and side == 0 and replicate == 0:
                    seq = seq[:48] + "A" + seq[48:]
                if case == "visible_duplicate" and replicate == 0 and side == 0:
                    seq = product[len(prefix) - 20:len(prefix) + len(hidden) + len(island) + 20]
                name = f"{case}-{side}-{replicate}"
                if paired:
                    # Overlapping mates see the same molecule and count once.
                    mate = revcomp(seq[-65:])
                    mates.append(ReadRecord(name + "/2", mate, "I" * len(mate)))
                    name += "/1"
                elif replicate % 2:
                    seq = revcomp(seq)
                first.append(ReadRecord(name, seq, "I" * len(seq)))
    write_fastq(first, root / "r1.fq")
    if paired:
        write_fastq(mates, root / "r2.fq")
    write_tsv([vars(locus) for locus in loci], root / "panel.tsv", list(vars(loci[0])))
    assets = write_candidate_contexts(generate_candidate_contexts(loci, database), database / "competitive_mapping")
    build_competitive_indexes(assets["fasta"], database / "competitive_mapping")
    (database / "manifest.json").write_text("{}")
    return truth


def table(path):
    with path.open() as handle:
        return {row["locus_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def boundary_edit_sweep(root):
    """Measure raw endpoint placement across all single edits in eight random flank pairs."""
    rng = random.Random(12519)
    counts = Counter()
    k, tract = 17, "ACTG" * 7 + "AC"
    for panel in range(8):
        left, right = ("".join(rng.choices("ACGT", k=45)) for _ in range(2))
        locus = Locus("test", left_flank_sequence=left, right_flank_sequence=right, repeat_motif="ACTG")
        models = {locus.locus_id: locus}
        indexes = [_marker_index([locus], {}, k, exact)[0] for exact in (True, False)]
        for side, flank in (("left", left), ("right", right)):
            for j in range(k):
                pos = len(left) - k + j if side == "left" else j
                edits = [("substitution", b) for b in "ACGT" if b != flank[pos]]
                edits += [("deletion", "")] + [("insertion", b + flank[pos]) for b in "ACGT"]
                for edit, replacement in edits:
                    altered = flank[:pos] + replacement + flank[pos + 1:]
                    seq = altered + tract + right if side == "left" else left + tract + altered
                    if (panel + j) % 2:
                        seq = revcomp(seq)
                    outcomes = []
                    for index in indexes:
                        edges, conflicts = defaultdict(set), set()
                        _observe(seq, k, index, models, edges, conflicts, {}, set())
                        offsets = edges.get(("test", "left", "right"))
                        if conflicts or not offsets:
                            outcomes.append("withheld")
                        else:
                            outcomes.append("correct" if offsets == {len(tract) + k} else "wrong")
                    counts[(edit, *outcomes)] += 1
    rows = [dict(edit=edit, exact=exact, refined=refined, placements=n)
            for (edit, exact, refined), n in sorted(counts.items())]
    write_tsv(rows, root / "boundary-edit-sweep.tsv", list(rows[0]))


def benchmark(root, seed, paired, refinements=False):
    truth = prepare(root, seed, paired, refinements)
    common = ["-p", str(root / "panel.tsv")]
    database = ["--database", str(root / "database")]
    reads = str(root / "r1.fq")
    mates = str(root / "r2.fq")
    fastq = ["-i", reads, "--mates", mates] if paired else ["-i", reads]
    for filename, refs in (("landmarks.tsv", database), ("boundaries.tsv", [])):
        main(["landmark-distances", *common, *fastq, *refs, "-o", str(root / filename)])
    if refinements:
        main(["landmark-distances", *common, *fastq, *database, "--exact-boundaries", "-o", str(root / "exact.tsv")])
    inputs = ["-i", "sr", "--fq1", reads, "--fq2", mates] if paired else ["-i", reads, "--read-technology", "ont"]
    main(["call", *common, *database, *inputs, "-o", str(root / "standard"), "--sample-id", "sample",
          "--sample-mode", "isolate", "-t", "2", "--quiet"])
    standard, full, boundaries = (table(root / file) for file in
                                  ("standard/calls.tsv", "landmarks.tsv", "boundaries.tsv"))
    comparisons = [dict(seed=seed, layout="paired" if paired else "long", locus_id=name, truth=count,
                 standard=standard[name]["repeat_count"], direct=full[name]["direct_rounded_units"],
                 conditional=full[name]["conditional_rounded_units"],
                 boundary_only=boundaries[name]["direct_rounded_units"], status=full[name]["status"],
                 direct_molecules=full[name]["direct_molecules"]) for name, count in truth.items()]
    if refinements:
        exact = table(root / "exact.tsv")
        for row in comparisons:
            name = row["locus_id"]
            row.update(exact_direct=exact[name]["direct_rounded_units"],
                       exact_conditional=exact[name]["conditional_rounded_units"],
                       lower_bound_bp=full[name]["tract_lower_bound_bp"],
                       lower_bound_units=full[name]["tract_lower_bound_units"],
                       bound_molecules=full[name]["lower_bound_molecules"],
                       rescued_molecules=full[name]["rescued_boundary_molecules"])
    return comparisons


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workdir", type=Path, help="Fresh directory for FASTQs, calls and comparison.tsv")
    parser.add_argument("--seeds", type=int, nargs="+", default=[37, 241, 809])
    parser.add_argument("--refinements", action="store_true", help="Include substitution, deletion and partial-read controls")
    args = parser.parse_args()
    comparisons = []
    for seed in args.seeds:
        for paired in (True, False):
            comparisons.extend(benchmark(args.workdir / f"{seed}-{'paired' if paired else 'long'}", seed, paired,
                                         args.refinements))
    write_tsv(comparisons, args.workdir / "comparison.tsv", list(comparisons[0]))
    if args.refinements:
        boundary_edit_sweep(args.workdir)
