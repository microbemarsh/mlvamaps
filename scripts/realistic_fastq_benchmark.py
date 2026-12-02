"""Even-coverage simulated genomes for the four FASTQ cases.

Short or long reads, isolate or two-strain metagenome. Each strain is one
genome holding every panel locus between random spacers, sequenced at even
coverage, so a long array gets proportionally more reads (unlike
``fastq_challenge_fixture.py``, which gives every locus the same number of
fragments). Truth is the assembly caller run on each true genome.

Run from the repository root with minimap2 and sassy on PATH:
python scripts/realistic_fastq_benchmark.py --workdir /tmp/realistic --out results.tsv
"""
import argparse
import csv
import random
import sys
from pathlib import Path

CASES = ("short_isolate", "short_metagenome", "long_isolate", "long_metagenome")
# name, motif length, copies in strain A, copies in strain B, imperfect units, partial bases
LOCI = [
    ("u4_short", 4, 8, 8, False, 0),
    ("u6_partial", 6, 10, 12, False, 3),
    ("u6_read", 6, 15, 15, False, 0),
    ("u7_read", 7, 12, 14, False, 0),
    ("u15_read", 15, 6, 6, False, 0),
    ("u24_read", 24, 5, 4, True, 0),
    ("u9_mid", 9, 18, 18, False, 0),
    ("u12_mid", 12, 14, 16, False, 0),
    ("u12_mid_imperfect", 12, 14, 14, True, 0),
    ("u18_long", 18, 15, 13, False, 0),
    ("u21_long_imperfect", 21, 12, 12, True, 0),
    ("u33_long", 33, 9, 10, False, 0),
    ("u40_long_imperfect", 40, 8, 8, True, 0),
    ("u57_long_imperfect", 57, 5, 7, True, 0),
    ("u9_beyond_fragment", 9, 60, 60, False, 0),
    ("u21_beyond_fragment", 21, 30, 26, True, 0),
]


def _dna(rng, length):
    return "".join(rng.choices("ACGT", k=length))


def _errors(rng, sequence, rate, indels):
    observed = []
    for base in sequence:
        if rng.random() >= rate:
            observed.append(base)
            continue
        operation = rng.choice(("substitute", "insert", "delete")) if indels else "substitute"
        if operation == "substitute":
            observed.append(rng.choice([value for value in "ACGT" if value != base]))
        elif operation == "insert":
            observed.extend((base, rng.choice("ACGT")))
    return "".join(observed)


def prepare(directory, case, seed=11, coverage=40, minor_fraction=0.3):
    """Write panel, database, reads and strain genomes; return (FASTQ argv, strain genome paths)."""
    from mlvamaps.candidate_contexts import generate_candidate_contexts, write_candidate_contexts
    from mlvamaps.io import write_fastq, write_tsv
    from mlvamaps.minimap_mapping import build_competitive_indexes
    from mlvamaps.models import Locus, ReadRecord
    from mlvamaps.sequence import revcomp

    technology, mode = case.split("_")
    directory = Path(directory)
    database = directory / "database"
    database.mkdir(parents=True)
    rng = random.Random(seed)
    loci, genomes = [], {"A": [_dna(rng, 2000)], "B": [_dna(rng, 2000)]}
    for name, unit, copies_a, copies_b, imperfect, partial in LOCI:
        motif = _dna(rng, unit)
        forward, left, right, reverse = _dna(rng, 20), _dna(rng, 100), _dna(rng, 100), _dna(rng, 20)
        # One unit list per locus; strain B drops or repeats units of strain A.
        units = []
        for _ in range(max(copies_a, copies_b)):
            copy = list(motif)
            if imperfect and rng.random() < 0.4:
                position = rng.randrange(unit)
                copy[position] = rng.choice([base for base in "ACGT" if base != copy[position]])
            units.append("".join(copy))
        loci.append(Locus(name, forward_primer=forward, reverse_primer=reverse,
                          left_flank_sequence=left, right_flank_sequence=right, repeat_motif=motif,
                          repeat_unit_length_bp=unit, expected_min_repeats=0, expected_max_repeats=100,
                          expected_product_size_bp=240 + 4 * unit, nominal_repeat_units=4))
        prefix, suffix = forward + left, right + revcomp(reverse)
        # The references hold other alleles than the sample.
        (database / f"{name}.fasta").write_text(
            f">R1\n{prefix + motif * 4 + suffix}\n>R2\n{prefix + motif * 7 + suffix}\n")
        spacer = _dna(rng, 2000)
        for strain, copies in (("A", copies_a), ("B", copies_b)):
            genomes[strain] += [prefix + "".join(units[:copies]) + motif[:partial] + suffix, spacer]
    genomes = {strain: "".join(parts) for strain, parts in genomes.items()}
    strains = {"A": 1.0} if mode == "isolate" else {"A": 1 - minor_fraction, "B": minor_fraction}
    paths = {}
    for strain in strains:
        paths[strain] = directory / f"strain_{strain}.fasta"
        paths[strain].write_text(f">{strain}\n{genomes[strain]}\n")
    reads1, reads2 = [], []
    for strain, share in strains.items():
        genome = genomes[strain]
        if technology == "short":
            for index in range(int(coverage * share * len(genome) / 300)):
                size = max(150, int(rng.gauss(350, 35)))
                start = rng.randrange(len(genome) - size)
                fragment = genome[start:start + size]
                if rng.random() < 0.5:
                    fragment = revcomp(fragment)
                first = _errors(rng, fragment[:150], 0.002, False)
                second = _errors(rng, revcomp(fragment[-150:]), 0.002, False)
                reads1.append(ReadRecord(f"{strain}{index}/1", first, "I" * len(first)))
                reads2.append(ReadRecord(f"{strain}{index}/2", second, "I" * len(second)))
        else:
            for index in range(int(coverage * share * len(genome) / 3000)):
                size = max(600, int(rng.gauss(3000, 1000)))
                start = rng.randrange(max(1, len(genome) - size))
                read = genome[start:start + size]
                if rng.random() < 0.5:
                    read = revcomp(read)
                read = _errors(rng, read, 0.03, True)
                reads1.append(ReadRecord(f"{strain}{index}", read, "5" * len(read)))
    panel = directory / "panel.tsv"
    write_tsv([vars(locus) for locus in loci], panel, list(vars(loci[0])))
    assets = write_candidate_contexts(generate_candidate_contexts(loci, database), database / "competitive_mapping")
    build_competitive_indexes(assets["fasta"], database / "competitive_mapping")
    (database / "manifest.json").write_text("{}")
    write_fastq(reads1, directory / "r1.fastq")
    argv = ["call", "-p", str(panel), "--database", str(database), "-o", str(directory / "fastq"),
            "--sample-id", "sample", "--sample-mode", mode, "-t", "2", "--quiet"]
    if technology == "short":
        write_fastq(reads2, directory / "r2.fastq")
        argv += ["-i", "sr", "--fq1", str(directory / "r1.fastq"), "--fq2", str(directory / "r2.fastq")]
    else:
        argv += ["-i", str(directory / "r1.fastq"), "--read-technology", "ont"]
    return argv, paths


def evaluate(directory, case, **options):
    """Run one case; return per-locus rows comparing FASTQ with each strain's assembly call."""
    from mlvamaps.cli import main

    directory = Path(directory)
    argv, genomes = prepare(directory, case, **options)
    if main(argv) != 0:
        raise RuntimeError(f"FASTQ call failed for {case}")
    panel = argv[argv.index("-p") + 1]
    truth = {}
    for strain, path in genomes.items():
        output = directory / f"assembly_{strain}"
        if main(["call", "-i", str(path), "-p", panel, "-o", str(output), "--sample-id", strain, "--quiet"]) != 0:
            raise RuntimeError(f"Assembly call failed for strain {strain}")
        with (output / "mlva_fingerprint.tsv").open() as handle:
            truth[strain] = next(csv.DictReader(handle, delimiter="\t"))
    rows = []
    with (directory / "fastq" / "calls.tsv").open() as handle:
        for call in csv.DictReader(handle, delimiter="\t"):
            name = call["locus_id"]
            major, minor = truth["A"][name], truth["B"][name] if "B" in truth else ""
            secondary = [allele for allele in call.get("secondary_alleles", "").split(";") if allele]
            mixed = "B" in truth
            rows.append(dict(
                case=case, locus=name, major_allele=truth["A"][name],
                minor_allele=truth["B"][name] if "B" in truth else "",
                fastq_repeat_count=call["repeat_count"], fastq_status=call["status"],
                call_confidence=call.get("call_confidence", ""), estimation_method=call.get("estimation_method", ""),
                secondary_alleles=call.get("secondary_alleles", ""),
                major_correct="yes" if call["repeat_count"] == truth["A"][name] else "no",
                # Scored for mixtures only: is the second strain's allele reported, and nothing else?
                minor_found=("" if not mixed or minor == major else "yes" if minor in secondary else "no"),
                false_secondary=("" if not mixed else "yes" if any(allele not in (major, minor) for allele in secondary)
                                 or (minor == major and secondary) else "no")))
    return rows


def summarize(rows):
    summary = {}
    for case in dict.fromkeys(row["case"] for row in rows):
        selected = [row for row in rows if row["case"] == case]
        passed = [row for row in selected if row["fastq_status"] == "PASS"]
        summary[case] = dict(
            loci=len(selected), counted=sum(row["fastq_repeat_count"] != "" for row in selected),
            major_correct=sum(row["major_correct"] == "yes" for row in selected),
            passed=len(passed), passed_wrong=sum(row["major_correct"] == "no" for row in passed),
            high=sum(row["call_confidence"] == "high" for row in selected),
            high_wrong=sum(row["call_confidence"] == "high" and row["major_correct"] == "no" for row in selected),
            minor_loci=sum(row["minor_found"] != "" for row in selected),
            minor_found=sum(row["minor_found"] == "yes" for row in selected),
            false_secondary=sum(row["false_secondary"] == "yes" for row in selected))
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--workdir", required=True, help="Empty or new directory for simulated inputs and results")
    parser.add_argument("--out", help="Write the per-locus table here (default: stdout)")
    parser.add_argument("--cases", nargs="+", choices=CASES, default=list(CASES))
    parser.add_argument("--seed", type=int, default=11)
    parser.add_argument("--coverage", type=float, default=40)
    arguments = parser.parse_args()
    rows = []
    for case in arguments.cases:
        rows += evaluate(Path(arguments.workdir) / case, case, seed=arguments.seed, coverage=arguments.coverage)
    handle = open(arguments.out, "w", newline="") if arguments.out else sys.stdout
    writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if arguments.out:
        handle.close()
    for case, counts in summarize(rows).items():
        print(f"{case}: {counts['major_correct']}/{counts['loci']} major allele correct, "
              f"{counts['counted']} counted, {counts['passed']} PASS ({counts['passed_wrong']} wrong), "
              f"{counts['high']} high confidence ({counts['high_wrong']} wrong)"
              + (f"; second strain found at {counts['minor_found']}/{counts['minor_loci']} loci where it differs, "
                 f"{counts['false_secondary']} loci with a false second allele" if counts["minor_loci"] else ""),
              file=sys.stderr)


if __name__ == "__main__":
    main()
