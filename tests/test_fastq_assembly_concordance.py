"""Compare final fingerprints from identical synthetic FASTQ/FASTA molecules.

Expected alleles were checked against i2bc/MLVA_finder, -c -r {0.25,0.4,0},
on 2026-09-30. Upstream MLVA_finder.py SHA256:
61d922dbfa7006c8e10ed11b19a114df41e4b6f6f07e9676683d6ea8329f5b45.
"""

import csv
import random
import shutil

import pytest

from mlvamaps.assembly_call import run_assembly_call
from mlvamaps.cli import main
from mlvamaps.io import write_tsv
from mlvamaps.io import read_loci
from mlvamaps.candidate_contexts import generate_candidate_contexts, write_candidate_contexts
from mlvamaps.minimap_mapping import build_competitive_indexes
from mlvamaps.sequence import revcomp


def _sample(directory):
    rng = random.Random(31)
    records, panel, expected = [], [], {}
    # Raw quarter alleles exercise MLVA_finder's strict rounding boundaries.
    cases = [
        ("integer", 20, "", "5"),
        ("quarter", 21, "", "5.5"),
        ("half", 22, "", "5.5"),
        ("threequarter", 23, "", "5.5"),
        ("novel", 36, "", "9"),
        ("contraction", 4, "", "1"),
        ("zero", 0, "", "0"),
        ("forwardins", 20, "forward_ins", "5"),
        ("forwarddel", 20, "forward_del", "5"),
        ("reverseins", 20, "reverse_ins", "5"),
        ("reversedel", 20, "reverse_del", "5"),
    ]
    for index, (name, repeat_bp, edit, allele) in enumerate(cases):
        forward, left, right, reverse = [
            "".join(rng.choices("ACGT", k=size)) for size in (20, 25, 25, 20)
        ]
        locus = f"{name}_4bp_106bp_4U"
        panel.append(dict(
            locus_id=locus, forward_primer=forward, reverse_primer=reverse,
            left_flank_sequence=left, right_flank_sequence=right,
            repeat_motif="ATGC", repeat_unit_length_bp=4,
            expected_product_size_bp=106, nominal_repeat_units=4,
            expected_min_repeats=3, expected_max_repeats=6,
        ))
        reverse = revcomp(reverse)
        if edit == "forward_ins":
            forward = forward[:10] + "A" + forward[10:]
        elif edit == "forward_del":
            forward = forward[:10] + forward[11:]
        elif edit == "reverse_ins":
            reverse = reverse[:10] + "A" + reverse[10:]
        elif edit == "reverse_del":
            reverse = reverse[:10] + reverse[11:]
        product = forward + left + ("ATGC" * 10)[:repeat_bp] + right + reverse
        # Exercise both input strands without changing the product convention.
        records.append((locus, revcomp(product) if index % 2 else product))
        expected[locus] = allele
    panel_path = directory / "panel.tsv"
    write_tsv(panel, panel_path, list(panel[0]))
    assembly = directory / "assembly.fasta"
    assembly.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records))
    return records, panel_path, assembly, expected


def _fingerprint(path):
    with path.open(newline="") as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    return {name: value for name, value in row.items() if name != "sample_id"}


@pytest.mark.skipif(not shutil.which("sassy") or not shutil.which("minimap2"), reason="requires native workflow tools")
@pytest.mark.parametrize("layout", ["short", "long"])
@pytest.mark.parametrize("tolerance,expected", [("0", "5.333333"), ("0.3333332", "5.5")])
def test_fractional_product_and_primer_budget_across_workflows(tmp_path, layout, tolerance, expected):
    from dataclasses import replace

    _, panel, assembly, _ = _sample(tmp_path)
    originals = read_loci(panel)[:2]
    first = replace(originals[0], locus_id="third", repeat_motif="AGT", repeat_unit_length_bp=3,
                    expected_product_size_bp=102)
    # Only primer sizing is possible at this locus. Flank-only sizes remain
    # legitimate independent evidence on panels that actually supply flanks.
    second = replace(originals[1], locus_id="primer_only", left_flank_sequence="", right_flank_sequence="")
    loci = [first, second]
    write_tsv([vars(locus) for locus in loci], panel, list(vars(first)))
    database = tmp_path / "database"
    database.mkdir()
    products = []
    for locus, model in zip(loci, originals):
        interior = model.left_flank_sequence + locus.repeat_motif * 4 + model.right_flank_sequence
        reference = locus.forward_primer + interior + revcomp(locus.reverse_primer)
        (database / f"{locus.locus_id}.fasta").write_text(f">R1\n{reference}\n")
        if locus == first:
            product = reference.replace(model.right_flank_sequence, "AGTA" + model.right_flank_sequence)
        else:
            changed_base = "A" if reference[8] != "A" else "C"
            product = reference[:8] + changed_base + reference[9:]
        products.append(product)
    assets = write_candidate_contexts(generate_candidate_contexts(loci, database), database / "competitive_mapping")
    build_competitive_indexes(assets["fasta"], database / "competitive_mapping")
    (database / "manifest.json").write_text("{}")
    assembly.write_text("".join(f">{i}\n{seq}\n" for i, seq in enumerate(products)))
    reads = tmp_path / "reads.fastq"
    reads.write_text("".join(f"@m{i}_{j}\n{seq}\n+\n{'I' * len(seq)}\n"
                             for i, seq in enumerate(products) for j in range(6)))
    shared = ["call", "-p", str(panel), "--database", str(database), "--sample-id", "s",
              "--sample-mode", "isolate", "--assembly-round-tolerance", tolerance,
              "--max-primer-mismatches", "0", "-t", "2", "--quiet"]
    for name, selector in (("assembly", ["-i", str(assembly)]),
                           (layout, ["-i", str(reads)] if layout == "long" else ["-i", "sr", "--fq1", str(reads)])):
        output = tmp_path / name
        assert main([*shared, *selector, "-o", str(output)]) == 0
        # The primer mismatch blocks the product. The assembly leaves it blank;
        # FASTQ reads still fit the 4-copy reference allele best.
        assert _fingerprint(output / "mlva_fingerprint.tsv") == {
            "third": expected, "primer_only": "" if name == "assembly" else "4"}
    with (output / "sequence_alleles.tsv").open() as handle:
        assert [(r["locus"], r["repeat_count"]) for r in csv.DictReader(handle, delimiter="\t")] == [("third", expected)]


@pytest.mark.skipif(
    not shutil.which("minimap2") or not shutil.which("sassy"),
    reason="minimap2 and sassy are needed for FASTQ/assembly concordance",
)
@pytest.mark.parametrize("panel_style", ["historical", "minimal"])
def test_calibrated_flank_reads_preserve_assembly_distance_matrices(tmp_path, panel_style):
    """Read endpoints must not change an isolate's allele or pairwise distance."""
    from dataclasses import replace
    from mlvamaps.myoga_export import export_myoga

    records, panel, _assembly, expected = _sample(tmp_path)
    # Historical allele labels need not equal the physical motif count.
    originals = read_loci(panel)[:3]
    loci = [replace(locus, nominal_repeat_units=6) if panel_style == "historical" else
            replace(locus, nominal_repeat_units=0, expected_product_size_bp=0,
                    left_flank_sequence=locus.left_flank_sequence[-21:],
                    right_flank_sequence=locus.right_flank_sequence[:21]) for locus in originals]
    write_tsv([vars(locus) for locus in loci], panel, list(vars(loci[0])))
    expected = {locus.locus_id: str(float(expected[locus.locus_id]) + 2).removesuffix(".0") for locus in loci}
    database = tmp_path / "database"
    database.mkdir()
    for locus, original in zip(loci, originals):
        reference = (locus.forward_primer + original.left_flank_sequence + "ATGC" * 4
                     + original.right_flank_sequence + revcomp(locus.reverse_primer))
        (database / f"{locus.locus_id}.fasta").write_text(f">reference\n{reference}\n")
    assets = write_candidate_contexts(generate_candidate_contexts(loci, database), database / "competitive_mapping")
    build_competitive_indexes(assets["fasta"], database / "competitive_mapping")
    (database / "manifest.json").write_text("{}")
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("shared_identifier\tlatitude\tlongitude\nfull\t1\t2\nexpanded\t1\t2\n")
    # Reads must contain the primers, exactly as an assembly contig must.
    for sample in ("full", "expanded"):
        sample_records = []
        for locus, (_name, product) in zip(loci, records):
            if sample == "expanded":
                product = product if product.startswith(locus.forward_primer) else revcomp(product)
                product = product.replace(locus.right_flank_sequence, "ATGC" * 2 + locus.right_flank_sequence, 1)
            sample_records.append((locus.locus_id, product))
        assembly = tmp_path / f"{sample}.fasta"
        assembly.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in sample_records))
        sample_expected = {name: str(float(value) + (2 if sample == "expanded" else 0)).removesuffix(".0")
                           for name, value in expected.items()}
        run_assembly_call(str(assembly), str(panel), str(tmp_path / "assemblies" / sample), sample_id=sample, threads=2)
        assert _fingerprint(tmp_path / "assemblies" / sample / "mlva_fingerprint.tsv") == sample_expected
        reads = tmp_path / f"{sample}.fastq"
        fragments = []
        for locus, product in sample_records:
            for molecule in range(4):
                fragments.append(f"@{locus}_{molecule}\n{product}\n+\n{'I' * len(product)}\n")
        reads.write_text("".join(fragments))
        output = tmp_path / "reads" / sample
        assert main(["call", "-i", "sr", "--fq1", str(reads), "-p", str(panel),
                     "--database", str(database), "--sample-id", sample, "--sample-mode", "isolate",
                     "-o", str(output), "-t", "2", "--quiet"]) == 0
        assert _fingerprint(output / "mlva_fingerprint.tsv") == sample_expected
    for workflow in ("assemblies", "reads"):
        export_myoga(tmp_path / workflow, metadata, tmp_path / f"{workflow}_export",
                     loci_path=panel, combined_markers=True)
    for name in ("mlva_distance_matrix.tsv", "mlva_pairwise_distances.tsv", "combined_marker_distance_matrix.tsv"):
        assert (tmp_path / "reads_export" / name).read_text() == (tmp_path / "assemblies_export" / name).read_text()


@pytest.mark.skipif(
    not shutil.which("minimap2") or not shutil.which("sassy"),
    reason="minimap2 and sassy are needed for FASTQ/assembly concordance",
)
@pytest.mark.parametrize("layout", ["single", "paired", "overlap", "shotgun", "long", "long_unmapped"])
@pytest.mark.parametrize("tolerance", [0.25, 0.4, 0])
def test_short_read_fingerprint_matches_assembly(tmp_path, layout, tolerance, monkeypatch):
    records, panel, assembly, expected = _sample(tmp_path)
    if tolerance == 0.4:
        expected.update(quarter_4bp_106bp_4U="5", threequarter_4bp_106bp_4U="6")
    elif tolerance == 0:
        expected.update(quarter_4bp_106bp_4U="5.25", threequarter_4bp_106bp_4U="5.75")
    assembly_result = run_assembly_call(
        assembly_path=str(assembly), loci_path=str(panel),
        outdir=str(tmp_path / "assembly"), sample_id="sample", threads=2,
        assembly_round_tolerance=tolerance,
    )
    assert _fingerprint(assembly_result["fingerprint"]) == expected
    # Use a real observed reference allele (4), distinct from most sample
    # alleles. Old expanded candidate assets remain valid database assets but
    # must not define the FASTQ measurement or restrict novel/half alleles.
    database = tmp_path / "database"
    database.mkdir()
    loci = read_loci(panel)
    for locus in loci:
        sequence = (locus.forward_primer + locus.left_flank_sequence + "ATGC" * 4
                    + locus.right_flank_sequence + revcomp(locus.reverse_primer))
        alternate = list(sequence)
        for position in (24, 29, 34, 39):
            alternate[position] = "ACGT"[("ACGT".index(alternate[position]) + 1) % 4]
        (database / f"{locus.locus_id}.fasta").write_text(
            f">R1\n{sequence}\n>R1_copy\n{sequence}\n>R2\n{''.join(alternate)}\n"
        )
    assets = write_candidate_contexts(generate_candidate_contexts(loci, database), database / "competitive_mapping")
    build_competitive_indexes(assets["fasta"], database / "competitive_mapping")
    (database / "manifest.json").write_text("{}")

    def redundant_mapping(*args, **kwargs):
        pytest.fail("Reference classification must reuse the allele caller's observed alignments")

    monkeypatch.setattr("mlvamaps.mapping_classification.map_reads_to_candidates_bam", redundant_mapping)
    if layout == "long_unmapped":
        def unmapped(reference, reads1, reads2, contexts, bam, *args, **kwargs):
            import pysam
            with pysam.AlignmentFile(str(bam), "wb", header={
                "HD": {"VN": "1.6"}, "SQ": [{"SN": c.candidate_id, "LN": len(c.sequence)} for c in contexts],
            }):
                pass
            return []
        monkeypatch.setattr("mlvamaps.unified_fastq.map_reads_to_candidates_bam", unmapped)
    first, second = [], []
    for locus, product in records:
        if layout == "shotgun":
            rng = random.Random(locus)
            contig = ("".join(rng.choices("ACGT", k=100)) + product
                      + "".join(rng.choices("ACGT", k=100)))
            fragments = [contig[start:start + 180] for start in range(0, len(contig) - 179, 5)]
            length = 100
        else:
            fragments = [product] * 4
            length = len(product) - 21 if layout == "overlap" else len(product)
        for molecule, fragment in enumerate(fragments):
            for mate, sequence, output in (
                (1, fragment[:length], first),
                (2, revcomp(fragment[-length:]), second),
            ):
                output.append(f"@{locus}_{molecule}/{mate}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    reads1, reads2 = tmp_path / "r1.fastq", tmp_path / "r2.fastq"
    reads1.write_text("".join(first))
    reads2.write_text("".join(second))
    output = tmp_path / "fastq"
    args = [
        "call", "-p", str(panel), "-i", "sr", "--fq1", str(reads1),
        "-o", str(output), "--sample-id", "sample", "--sample-mode", "isolate",
        "-t", "2", "--quiet", "--assembly-round-tolerance", str(tolerance),
        "--database", str(database),
    ]
    if layout.startswith("long"):
        args[args.index("sr")] = str(reads1)
        del args[args.index("--fq1"):args.index("--fq1") + 2]
    elif layout != "single":
        args.extend(["--fq2", str(reads2)])
    assert main(args) == 0
    assert _fingerprint(output / "mlva_fingerprint.tsv") == expected
    if layout != "long_unmapped":
        with (output / "classification" / "mapping_reference_matches.tsv").open() as handle:
            match = next(csv.DictReader(handle, delimiter="\t"))
        assert match["reference_id"] == "R1"
        assert match["equivalent_references"] == "R1;R1_copy"


@pytest.mark.skipif(
    not shutil.which("minimap2") or not shutil.which("sassy"),
    reason="minimap2 and sassy are needed for workflow estimates",
)
@pytest.mark.parametrize("technology", ["short", "long"])
def test_alignment_estimate_remains_diagnostic_across_exports(tmp_path, monkeypatch, technology):
    from types import SimpleNamespace
    from mlvamaps.pipeline import run_call
    from mlvamaps.short_reads import run_short_read_call

    records, panel, _assembly, _expected = _sample(tmp_path)
    loci = read_loci(panel)[:2]
    write_tsv([vars(locus) for locus in loci], panel, list(vars(loci[0])))
    database = tmp_path / "database"
    database.mkdir()
    for locus in loci:
        reference = (locus.forward_primer + locus.left_flank_sequence + "ATGC" * 4
                     + locus.right_flank_sequence + revcomp(locus.reverse_primer))
        (database / f"{locus.locus_id}.fasta").write_text(f">R1\n{reference}\n")
    # Keep genuine native mappings but simulate failure of direct anchor sizing.
    unresolved = lambda *args, **kwargs: SimpleNamespace(called_allele=None, status="PRESENCE_ONLY", confidence=0, product_sequence="")
    monkeypatch.setattr("mlvamaps.short_read_evidence.measure_locus_product", unresolved)
    monkeypatch.setattr("mlvamaps.short_read_fragments.assemble_fragments",
                        lambda *args, **kwargs: ("", set(), "no_path"))
    monkeypatch.setattr("mlvamaps.short_read_fragments.candidate_paths", lambda *args, **kwargs: ([], 0))
    monkeypatch.setattr("mlvamaps.long_read_evidence.measure_locus_product", unresolved)
    monkeypatch.setattr("mlvamaps.locus_assignment.assignments_from_pcr", lambda *args, **kwargs: [])
    # Exercise the estimate fallback only when reconstruction also fails.
    monkeypatch.setattr("mlvamaps.mapped_reconstruction.call_query_products", lambda *args, **kwargs: {})
    reads = tmp_path / "reads.fastq"
    # Retain the native alignment while removing one landmark. This 25 bp
    # flank is too short to supply the second 17 bp seed for substitution rescue.
    flank = loci[0].left_flank_sequence
    changed_flank = flank[:-5] + ("T" if flank[-5] != "T" else "C") + flank[-4:]
    product = records[0][1].replace(flank, changed_flank)
    reads.write_text("".join(f"@m{i}\n{product}\n+\n{'I' * len(product)}\n" for i in range(4)))
    kwargs = dict(loci_path=str(panel), database_path=str(database), outdir=str(tmp_path / "out"),
                  sample_id="s", threads=2, show_progress=False, sample_mode="isolate")
    if technology == "short":
        paths = run_short_read_call(reads1_path=str(reads), reads2_path=None, **kwargs)
    else:
        paths = run_call(reads_path=str(reads), **kwargs)
    def rows(path):
        with path.open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))
    calls = rows(paths["calls"])
    # Without a rebuilt product the count is a labelled low-confidence estimate.
    assert calls[0]["repeat_count"] != "" and calls[0]["status"] == "ESTIMATED"
    assert calls[0]["call_confidence"] == "low" and calls[0]["estimation_method"]
    assert calls[1]["repeat_count"] == "" and calls[1]["status"] == "NOT_FOUND"
    assert rows(paths["repeat_counts"])[0]["repeat_count"] == calls[0]["repeat_count"]
    assert _fingerprint(paths["fingerprint"]) == {calls[0]["locus_id"]: calls[0]["repeat_count"],
                                                  calls[1]["locus_id"]: ""}
    evidence = rows(tmp_path / "out" / "molecule_candidate_evidence.tsv")
    assert all(row["inferred_molecule_repeat"] == "" for row in evidence)


@pytest.mark.skipif(not shutil.which("minimap2") or not shutil.which("sassy"),
                    reason="minimap2 and sassy are needed for FASTQ/assembly concordance")
@pytest.mark.parametrize("layout,minimum_agreement", [("paired", 12), ("long", 13)])
def test_challenge_fastq_never_contradicts_the_assembly_of_the_same_sample(tmp_path, layout, minimum_agreement):
    """Every locus with reads has a count; a PASS count is always the assembly's."""
    import runpy
    from pathlib import Path

    fixture = runpy.run_path(str(Path(__file__).resolve().parents[1] / "scripts/fastq_challenge_fixture.py"))
    argv, _reads, truth = fixture["prepare_challenge"](tmp_path / "sample", layout)
    assert main(argv) == 0
    rng = random.Random(5)
    assembly = tmp_path / "assembly.fasta"
    # Stand-in for the shovill assembly: each dominant product inside genome context.
    assembly.write_text("".join(
        f">{name}\n{''.join(rng.choices('ACGT', k=300))}{row['products'][0]}{''.join(rng.choices('ACGT', k=300))}\n"
        for name, row in truth.items() if row["repeat_count"] is not None))
    panel = argv[argv.index("-p") + 1]
    assert main(["call", "-i", str(assembly), "-p", panel, "-o", str(tmp_path / "asm"),
                 "--sample-id", "sample", "--quiet"]) == 0
    fastq = _fingerprint(tmp_path / "sample" / "out" / "mlva_fingerprint.tsv")
    expected = _fingerprint(tmp_path / "asm" / "mlva_fingerprint.tsv")
    with (tmp_path / "sample" / "out" / "calls.tsv").open() as handle:
        status = {row["locus_id"]: row["status"] for row in csv.DictReader(handle, delimiter="\t")}
    assert all(fastq[locus] == value for locus, value in expected.items() if status[locus] == "PASS")
    assert all(fastq[locus] != "" for locus, row in truth.items() if row["coverage"])
    assert sum(fastq[locus] == value for locus, value in expected.items()) >= minimum_agreement
