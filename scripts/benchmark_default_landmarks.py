"""Time fresh baseline and default FASTQ calls on matched, high-depth synthetic inputs."""
import argparse
import csv
import json
import random
import statistics
import subprocess
import sys
from pathlib import Path

# Fixture generation must use the checkout being compared by the workers.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmark_fastq_inference import file_sha256
from fastq_challenge_fixture import prepare_challenge
from mlvamaps.io import write_fastq
from mlvamaps.models import ReadRecord
from mlvamaps.sequence import revcomp


def prepare(directory, layout, coverage, background):
    args, files, truth = prepare_challenge(directory, layout)
    rng = random.Random(9711)
    paired = layout == "paired"
    cases = ("canonical", "expansion", "interrupted", "partial_unit")
    def dna(size):
        return "".join(rng.choices("ACGT", k=size))

    molecules = []
    for name in cases:
        product = truth[name]["products"][0]
        contig = dna(800) + product + dna(800)
        for i in range(coverage):
            if paired:
                start = rng.randrange(750, 801 + len(product) - 150)
                piece = contig[start:start + rng.randint(180, 240)]
            else:
                piece = contig[rng.randint(130, 730):800 + len(product) + rng.randint(70, 670)]
            if i % 2:
                piece = revcomp(piece)
            molecules.append((f"{name}_{i}", piece))
    molecules.extend((f"background_{i}", dna(rng.randint(180, 240) if paired else rng.randint(600, 1500)))
                     for i in range(background))
    rng.shuffle(molecules)
    def records(mate):
        for identifier, piece in molecules:
            sequence = (piece[:150] if mate == 0 else revcomp(piece[-150:])) if paired else piece
            yield ReadRecord(identifier + (f"/{mate + 1}" if paired else ""), sequence, "I" * len(sequence))
    for mate, path in enumerate(files):
        write_fastq(records(mate), path)
    target_counts = {name: truth[name]["repeat_count"] for name in cases}
    (directory / "truth.json").write_text(json.dumps(target_counts, indent=2) + "\n")
    (directory / "read_truth.json").write_text(json.dumps(
        {identifier: identifier.rsplit("_", 1)[0] for identifier, _piece in molecules}, indent=2) + "\n")
    return args, files, target_counts


def trial(root, source, args):
    root.mkdir()
    argv = list(args)
    argv[argv.index("-o") + 1] = str(root / "calls")
    arguments, measurement = root / "arguments.json", root / "measurement.json"
    arguments.write_text(json.dumps(argv))
    worker = Path(__file__).with_name("benchmark_fastq_inference.py")
    with (root / "stdout.txt").open("w") as stdout, (root / "stderr.txt").open("w") as stderr:
        subprocess.run([sys.executable, str(worker), "--worker", str(source), str(arguments),
                        str(measurement)], check=True, stdout=stdout, stderr=stderr)
    result = json.loads(measurement.read_text())
    if result["exit_code"]:
        raise RuntimeError(f"Call failed in {root}: {result.get('error', result['exit_code'])}")
    with (root / "calls" / "calls.tsv").open() as handle:
        result["counts"] = {row["locus_id"]: row["repeat_count"] for row in csv.DictReader(handle, delimiter="\t")}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workdir", type=Path, help="New directory for FASTQs, measurements and calls")
    parser.add_argument("--baseline-source", type=Path, required=True, help="Checkout with the earlier mlvamaps package")
    parser.add_argument("--coverage", type=int, default=200, help="Targeted molecules per source locus")
    parser.add_argument("--layouts", nargs="+", choices=("paired", "long"), default=["paired", "long"])
    parser.add_argument("--repetitions", type=int, default=3)
    args = parser.parse_args()
    if min(args.coverage, args.repetitions) < 1:
        parser.error("coverage and repetitions must be positive")
    directory = args.workdir.resolve()
    directory.mkdir(parents=True)
    sources = {"baseline": args.baseline_source.resolve(), "default": Path(__file__).resolve().parents[1]}
    report = {}
    for layout in args.layouts:
        background = 4000 if layout == "paired" else 600
        argv, paths, truth = prepare(directory / layout, layout, args.coverage, background)
        results = {label: [] for label in sources}
        for n in range(args.repetitions):
            for label in (list(sources) if n % 2 else list(reversed(sources))):
                results[label].append(trial(directory / layout / f"{label}_{n}", sources[label], argv))
        report[layout] = dict(background_molecules=background, targeted_depth=args.coverage, truth=truth,
                              fastq_sha256=[file_sha256(path) for path in paths], trials=results,
                              median_seconds={key: statistics.median(t["seconds"] for t in runs)
                                              for key, runs in results.items()})
        print(layout, report[layout]["median_seconds"], flush=True)
        (directory / "timings.json").write_text(json.dumps(report, indent=2) + "\n")
