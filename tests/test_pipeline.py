
import csv

import pytest

from mlvamaps import sequence
from mlvamaps.assembly_call import (
    _primer_match_display,
    pcr_rows_to_products,
    assembly_call_rows,
    build_minimap2_command,
    legacy_amplicon_bounds,
    read_alignment_depth,
    read_minimap2_depth,
    run_assembly_call,
    run_minimap2_depth,
)
from mlvamaps.calling import legacy_round_repeat_count
from mlvamaps.cli import build_parser
from mlvamaps.in_silico_pcr import expected_amplicon_bounds, write_primer_pairs
from mlvamaps.io import read_loci
from mlvamaps.models import Locus
from mlvamaps.pipeline import run_call
from mlvamaps.profile_matching import (
    match_profiles,
    sequence_reference_match_rows,
)


def write_panel(tmp_path):
    loci = tmp_path / "mlva_loci.tsv"
    loci.write_text(
        "\t".join(
            [
                "locus_id",
                "chrom_or_contig",
                "start",
                "end",
                "forward_primer",
                "reverse_primer",
                "left_flank_sequence",
                "right_flank_sequence",
                "repeat_motif",
                "expected_min_repeats",
                "expected_max_repeats",
                "expected_amplicon_min_bp",
                "expected_amplicon_max_bp",
                "pool_id",
            ]
        )
        + "\n"
        + "VNTR_01\tchr1\t1\t100\tACGTTGCAAC\tTGCATGCAAA\tGGTA\tCCAT\tATG\t3\t8\t30\t80\tA\n"
        + "VNTR_02\tchr1\t200\t300\tTTGACCGTAA\tAACCGGTTCA\tCCTA\tTAGG\tGATA\t2\t6\t30\t90\tA\n"
    )
    profiles = tmp_path / "profiles.tsv"
    profiles.write_text("profile_id\tstrain_id\tVNTR_01\tVNTR_02\tmetadata\nP1\tS1\t5\t4\tknown\n")
    return loci, profiles


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_profile_matching_retains_every_reference_in_machine_readable_output():
    profiles = [
        {
            "profile_id": f"P{index:02d}",
            "strain_id": "",
            "metadata": "",
            "VNTR_01": index,
        }
        for index in range(30)
    ]

    matches = match_profiles(
        "sample",
        {"sample_id": "sample", "VNTR_01": 0},
        profiles,
    )

    assert len(matches) == 30
    assert matches[0]["profile_id"] == "P00"
    assert matches[0]["is_best_match"] == "yes"
    assert matches[-1]["profile_id"] == "P29"


def test_sequence_reference_matches_are_available_in_profile_match_schema():
    rows = sequence_reference_match_rows(
        [
            {
                "sample_id": "sample",
                "reference_id": "REF_A",
                "rank": "1",
                "distance": "0.125",
                "locus_balanced_fraction": 0.75,
                "total_normalized_snp_distance": "0.1",
                "total_repeat_count_distance": "0.5",
                "compared_loci": "4",
                "exact_marker_loci": "3",
                "match_status": "CLOSEST_REFERENCE",
                "location": "Houston",
                "source": "clinical",
            }
        ]
    )

    assert rows[0]["match_type"] == "mapping_reference"
    assert rows[0]["profile_id"] == "REF_A"
    assert rows[0]["reference_id"] == "REF_A"
    assert rows[0]["distance"] == "0.125"
    assert rows[0]["confidence"] == 0.75
    assert rows[0]["metadata"] == "location=Houston;source=clinical"











def test_native_repeat_motif_statistics_preserve_patterns_and_partials():
    parts, mismatches, motif_kmers = sequence.repeat_motif_statistics(
        "ATGATCAT", "ATG", 3
    )
    assert parts == ["ATG", "ATC", "AT:partial"]
    assert mismatches == 1
    assert motif_kmers == 1

    parts, mismatches, motif_kmers = sequence.repeat_motif_statistics(
        "ACGT", "N", 2
    )
    assert parts == ["AC", "GT"]
    assert mismatches == 4
    assert motif_kmers == 0
    assert sequence.mean_qscore("IIII") == 40.0



def test_dropout_is_reported(tmp_path):
    loci, _profiles = write_panel(tmp_path)
    reads = tmp_path / "empty.fastq"
    reads.write_text("")
    output = tmp_path / "dropout"
    output.mkdir()
    for name in ("query_loci.fasta", "taxonomic_query_sequences.fasta"):
        (output / name).write_text(">VNTR_01\nACGT\n")
    (output / "molecule_candidate_evidence.tsv").write_text("stale evidence\n")
    result = run_call(
        reads_path=str(reads),
        loci_path=str(loci),
        outdir=str(tmp_path / "dropout"),
        sample_id="EMPTY",
        min_read_length=20,
    )
    easy_calls = {row["locus_id"]: row for row in read_tsv(result["calls"])}
    assert {row["status"] for row in easy_calls.values()} == {"NOT_FOUND"}
    # Long reads of unstated technology are ONT (minimap2 lr:hq), not HiFi.
    assert {row["technology"] for row in read_tsv(result["common_locus_calls"])} == {"ont-hq"}
    assert easy_calls["VNTR_01"]["present"] == "no"
    for row in easy_calls.values():
        assert row["repeat_count"] == "" and row["predicted_repeat_count"] == ""
    assert result["myoga_loci"].exists()
    assert not (output / "query_loci.fasta").read_text().strip()
    assert not (output / "taxonomic_query_sequences.fasta").read_text().strip()
    assert read_tsv(output / "molecule_candidate_evidence.tsv") == []


def test_primer_export_and_expected_bounds(tmp_path):
    loci_path, _profiles = write_panel(tmp_path)
    loci = read_loci(loci_path)
    primers = write_primer_pairs(loci, tmp_path / "primer_pairs.csv")
    primer_rows = list(csv.DictReader(primers.open()))
    assert primer_rows[0] == {"name": "VNTR_01", "forward": "ACGTTGCAAC", "reverse": "TGCATGCAAA"}
    assert expected_amplicon_bounds(loci) == (30, 90)




def test_assembly_call_from_primer_products(tmp_path):
    primers = tmp_path / "primers.tsv"
    primers.write_text(
        "locus_id\tforward_primer\treverse_primer\trepeat_unit_length_bp\texpected_product_size_bp\tnominal_repeat_units\n"
        "VNTR_01\tACGTTGCAAC\tTGCATGCAAA\t3\t43\t5\n"
        "VNTR_02\tTTGACCGTAA\tAACCGGTTCA\t4\t34\t4\n"
    )
    assembly = tmp_path / "assembly.fasta"
    assembly.write_text(">contig1\nNNNNACGTTGCAACGGTA" + "ATG" * 7 + "CCATTTGCATGCAANNNN\n")
    sam = tmp_path / "assembly_reads.sam"
    sam.write_text(
        "@SQ\tSN:contig1\tLN:56\n"
        "read1\t0\tcontig1\t5\t60\t48M\t*\t0\t0\tACGT\tIIII\n"
        "read2\t0\tcontig1\t5\t60\t24M\t*\t0\t0\tACGT\tIIII\n"
        "read3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
    )
    profiles = tmp_path / "profiles.tsv"
    profiles.write_text("profile_id\tstrain_id\tVNTR_01\tVNTR_02\tmetadata\nASM_MATCH\tstrain_A\t6.5\t\tassembly profile\n")

    result = run_assembly_call(
        assembly_path=str(assembly),
        loci_path=None,
        primers_path=str(primers),
        outdir=str(tmp_path / "assembly_results"),
        sample_id="ASM1",
        alignments_path=str(sam),
        profiles_path=str(profiles),
    )

    calls = {row["locus_id"]: row for row in read_tsv(result["calls"])}
    assert calls["VNTR_01"]["present"] == "yes"
    assert calls["VNTR_01"]["repeat_count"] == "6.5"
    assert calls["VNTR_01"]["product_size_bp"] == "48"
    assert calls["VNTR_01"]["read_depth"] == "2"
    assert calls["VNTR_01"]["mean_coverage"] == "1.5"
    assert calls["VNTR_02"]["present"] == "no"
    report = result["report"].read_text()
    assert "mlvamaps Assembly Report: ASM1" in report
    assert "VNTR_01" in report
    assert "Assembly Amplicons" in report
    assert "Generated MLVA assembly gel electrophoresis image" in report
    assert "intensity = depth support" in report
    assert "reference-band" in report
    assert "Closest-reference bands are drawn in magenta" in report
    assert "Closest MLVA Profiles" in report
    assert "ASM_MATCH" in report
    matches = read_tsv(result["profile_matches"])
    assert matches[0]["best_profile_id"] == "ASM_MATCH"
    assert matches[0]["distance"] == "0.0"
    legacy = list(csv.DictReader(result["legacy_details"].open()))
    assert legacy[0]["size"] == "48"
    assert legacy[0]["allele"] == "6.5"
    assert legacy[0]["position1"] == "4"
    assert legacy[0]["position2"] == "42"
    assert legacy[0]["predicted PCR target"].startswith("ACGTTGCAAC")
    legacy_fingerprint = list(csv.reader(result["legacy_fingerprint"].open()))
    assert legacy_fingerprint == [
        ["key", "Access_number", "VNTR_01", "VNTR_02"],
        ["001", "ASM1", "6.5", ""],
    ]
    distribution = read_tsv(result["allele_distribution"])
    assert distribution[0]["allele"] == "6.5"
    assert distribution[0]["selected"] == "yes"
    assert distribution[0]["inference_method"] == "legacy_minimum_allele"


def test_legacy_rounding_and_mismatch_round_product_selection():
    assert legacy_round_repeat_count(6.24) == 6
    assert legacy_round_repeat_count(6.25) == 6.5
    assert legacy_round_repeat_count(6.75) == 6.5
    assert legacy_round_repeat_count(6.76) == 7
    assert _primer_match_display("ACGT", "AGGT") == "AgGT"
    assert _primer_match_display("ACGT", "AGT") == "A.GT"
    assert _primer_match_display("ACGT", "ACAGT") == "ACaGT"

    locus = Locus(
        locus_id="VNTR",
        forward_primer="AAAA",
        reverse_primer="TTTT",
        repeat_unit_length_bp=4,
        expected_product_size_bp=40,
        nominal_repeat_units=5,
    )
    products = [
        {
            "locus_id": "VNTR",
            "product_id": "one-error-small-allele",
            "primer_error_round": 1,
            "forward_mismatches": 1,
            "reverse_mismatches": 0,
            "size_derived_repeat_count": "2",
            "product_size_bp": 28,
        },
        {
            "locus_id": "VNTR",
            "product_id": "perfect-large-allele",
            "primer_error_round": 0,
            "forward_mismatches": 0,
            "reverse_mismatches": 0,
            "size_derived_repeat_count": "6.25",
            "product_size_bp": 45,
        },
    ]
    row = assembly_call_rows([locus], products, "S1")[0]
    assert row["evidence"] == "perfect-large-allele"
    assert row["repeat_count_raw"] == "6.25"
    assert row["repeat_count"] == 6.5
    assert row["status"] == "PASS"


def test_pcr_products_use_mlva_finder_size_formula_for_primer_indels():
    locus = Locus(
        locus_id="VNTR",
        forward_primer="AAAA",
        reverse_primer="CCCC",
        repeat_unit_length_bp=2,
        expected_product_size_bp=20,
        nominal_repeat_units=5,
    )
    row = {
        "primer_name": "VNTR",
        "reference_id": "contig1 description",
        "is_circular_wrap": "false",
        "full_len": "20",
        "fwd_start": "10",
        "fwd_end": "15",
        "rev_start": "26",
        "rev_end": "29",
        "fwd_mismatches": "1",
        "rev_mismatches": "1",
        "strand": "+",
        "original_start": 10,
        "original_end": 30,
        "product_seq": "A" * 20,
    }

    product = pcr_rows_to_products(
        [row], [locus], "sample", enforce_locus_bounds=False
    )[0]

    assert product["amplicon_span_size_bp"] == 20
    assert product["product_size_bp"] == 19
    assert product["forward_match_length"] == 5
    assert product["reverse_match_length"] == 3


def test_legacy_selection_uses_last_matching_contig_and_forward_precedence():
    locus = Locus(
        locus_id="VNTR",
        forward_primer="AAAA",
        reverse_primer="TTTT",
        repeat_unit_length_bp=4,
        expected_product_size_bp=40,
        nominal_repeat_units=5,
    )
    common = {
        "locus_id": "VNTR",
        "primer_error_round": 0,
        "forward_mismatches": 0,
        "reverse_mismatches": 0,
        "forward_match_length": 4,
        "reverse_match_length": 4,
    }
    products = [
        dict(common, product_id="first-small", contig="first", contig_index=0,
             orientation="forward", product_size_bp=32),
        dict(common, product_id="last-large", contig="last", contig_index=1,
             orientation="forward", product_size_bp=44),
        dict(common, product_id="last-reverse-smaller", contig="last", contig_index=1,
             orientation="reverse", product_size_bp=28),
    ]

    row = assembly_call_rows([locus], products, "S1")[0]

    assert row["evidence"] == "last-large"
    assert row["repeat_count"] == 6


def test_assembly_call_allows_n_bases_inside_legacy_product(tmp_path):
    primers = tmp_path / "primers.tsv"
    primers.write_text(
        "locus_id\tforward_primer\treverse_primer\trepeat_unit_length_bp\t"
        "expected_product_size_bp\tnominal_repeat_units\n"
        "VNTR\tAAAACCCC\tGGGGTTTT\t2\t24\t4\n"
    )
    assembly = tmp_path / "assembly.fasta"
    assembly.write_text(">contig1\nAAAACCCCNNNNNNNNAAAACCCCAAAAGGGGTTTT\n")

    result = run_assembly_call(
        assembly_path=str(assembly),
        loci_path=None,
        primers_path=str(primers),
        outdir=str(tmp_path / "results"),
        sample_id="sample",
    )

    call = read_tsv(result["calls"])[0]
    assert call["present"] == "yes"


def test_depth_support_does_not_change_historical_assembly_selection():
    locus = Locus(
        locus_id="VNTR",
        forward_primer="AAAA",
        reverse_primer="TTTT",
        repeat_unit_length_bp=4,
        expected_product_size_bp=40,
        nominal_repeat_units=5,
        expected_min_repeats=2,
        expected_max_repeats=8,
    )
    products = []
    for product_id, size in (("allele5", 40), ("allele6", 44)):
        products.append(
            {
                "locus_id": "VNTR",
                "product_id": product_id,
                "primer_error_round": 0,
                "forward_mismatches": 0,
                "reverse_mismatches": 0,
                "size_derived_repeat_count": str(5 + (size - 40) / 4),
                "product_size_bp": size,
            }
        )
    support = {
        "allele5": {"mapped_reads": 2, "mean_coverage": 2.0},
        "allele6": {"mapped_reads": 18, "mean_coverage": 18.0},
    }
    row = assembly_call_rows([locus], products, "S1", support)[0]
    assert row["repeat_count"] == 5
    assert row["evidence"] == "allele5"
    assert row["inference_method"] == "legacy_minimum_allele"


def test_legacy_algorithm_is_default_and_uses_upstream_selection_order():
    locus = Locus(
        locus_id="VNTR",
        forward_primer="AAAA",
        reverse_primer="TTTT",
        repeat_unit_length_bp=4,
        expected_product_size_bp=40,
        nominal_repeat_units=5,
    )
    products = [
        {
            "locus_id": "VNTR",
            "product_id": "allele6",
            "primer_error_round": 0,
            "forward_mismatches": 0,
            "reverse_mismatches": 0,
            "size_derived_repeat_count": "6",
            "product_size_bp": 44,
        },
        {
            "locus_id": "VNTR",
            "product_id": "allele5.25",
            "primer_error_round": 0,
            "forward_mismatches": 0,
            "reverse_mismatches": 0,
            "size_derived_repeat_count": "5.25",
            "product_size_bp": 41,
        },
        {
            "locus_id": "VNTR",
            "product_id": "better-size-but-later-error-round",
            "primer_error_round": 1,
            "forward_mismatches": 1,
            "reverse_mismatches": 0,
            "size_derived_repeat_count": "2",
            "product_size_bp": 28,
        },
    ]

    row = assembly_call_rows([locus], products, "S1")[0]

    assert row["evidence"] == "allele5.25"
    assert row["repeat_count_raw"] == "5.25"
    assert row["repeat_count"] == 5.5
    assert row["inference_method"] == "legacy_minimum_allele"


def test_legacy_search_bounds_cover_all_upstream_eligible_alleles():
    locus = Locus(
        locus_id="VNTR",
        forward_primer="AAAA",
        reverse_primer="TTTT",
        repeat_unit_length_bp=4,
        expected_product_size_bp=40,
        nominal_repeat_units=5,
        expected_amplicon_min_bp=20,
        expected_amplicon_max_bp=80,
    )

    assert legacy_amplicon_bounds([locus]) == (1, 419)


def test_legacy_wide_output_uses_upstream_short_locus_names(tmp_path):
    from mlvamaps.assembly_call import write_legacy_assembly_outputs

    locus = Locus(
        locus_id="Lp03_96bp_941bp_8U",
        forward_primer="AAAA",
        reverse_primer="TTTT",
        repeat_unit_length_bp=96,
        expected_product_size_bp=941,
        nominal_repeat_units=8,
    )
    paths = write_legacy_assembly_outputs(
        tmp_path,
        [locus],
        [],
        assembly_call_rows([locus], [], "sample"),
        "sample",
    )

    rows = list(csv.reader(paths["legacy_fingerprint"].open()))
    assert rows[0] == ["key", "Access_number", "Lp03"]






def test_assembly_report_uses_default_band_intensity_without_depth(tmp_path):
    primers = tmp_path / "primers.tsv"
    primers.write_text(
        "locus_id\tforward_primer\treverse_primer\trepeat_unit_length_bp\texpected_product_size_bp\tnominal_repeat_units\n"
        "VNTR_01\tACGTTGCAAC\tTGCATGCAAA\t3\t43\t5\n"
    )
    assembly = tmp_path / "assembly.fasta"
    assembly.write_text(">contig1\nNNNNACGTTGCAACGGTA" + "ATG" * 7 + "CCATTTGCATGCAANNNN\n")
    result = run_assembly_call(
        assembly_path=str(assembly),
        loci_path=None,
        primers_path=str(primers),
        outdir=str(tmp_path / "assembly_no_depth"),
        sample_id="ASM_NO_DEPTH",
    )
    report = result["report"].read_text()
    assert "uniform default intensity" in report
    assert 'opacity="0.740"' in report



def test_cli_has_conventional_output_and_thread_options():
    parser = build_parser()
    call_args = parser.parse_args(
        ["call", "-p", "primers.tsv", "-i", "sample.fastq.gz", "-o", "run", "-t", "4"]
    )
    assert call_args.outdir == "run"
    assert call_args.threads == 4
    assert call_args.min_depth == 3

    default_call_args = parser.parse_args(
        ["call", "-p", "primers.tsv", "-i", "sample.fastq.gz"]
    )
    assert default_call_args.outdir == "results"
    assert default_call_args.threads == 32
    assert default_call_args.min_qscore == 15.0
    assert default_call_args.sample_mode == "metagenome"
    assert default_call_args.recruitment_preset is None
    assert default_call_args.recruitment_database is None
    assert default_call_args.minimap2_bin == "minimap2"
    assert default_call_args.max_primer_mismatches == 2
    assert not hasattr(default_call_args, "phylogenetics")

    with pytest.raises(SystemExit):
        parser.parse_args(
            ["call", "-p", "primers.tsv", "-i", "assembly.fasta", "--algorithm", "novel"]
        )
    with pytest.raises(SystemExit):
        parser.parse_args(
            ["call", "-p", "primers.tsv", "-i", "sample.fastq", "--fastq-strategy", "primer"]
        )

    short_call_args = parser.parse_args(
        [
            "call",
            "-p",
            "primers.tsv",
            "-i",
            "sr",
            "--fq1",
            "reads_1.fastq.gz",
            "--fq2",
            "reads_2.fastq.gz",
        ]
    )
    assert short_call_args.panel_path == "primers.tsv"
    assert short_call_args.input_path == "sr"
    assert short_call_args.reads1 == "reads_1.fastq.gz"
    assert short_call_args.reads2 == "reads_2.fastq.gz"



def test_minimap2_depth_parser(tmp_path):
    sam = tmp_path / "support.sam"
    sam.write_text(
        "@SQ\tSN:VNTR_01|contig1|forward|1-39\tLN:39\n"
        "read1\t0\tVNTR_01|contig1|forward|1-39\t1\t60\t39M\t*\t0\t0\tACGT\tIIII\n"
        "read2\t256\tVNTR_01|contig1|forward|1-39\t1\t60\t39M\t*\t0\t0\tACGT\tIIII\n"
        "read3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
    )
    depth = read_minimap2_depth(sam, {"VNTR_01|contig1|forward|1-39": 39})
    assert depth["VNTR_01|contig1|forward|1-39"]["mapped_reads"] == 1
    assert depth["VNTR_01|contig1|forward|1-39"]["mean_coverage"] == 1.0
    command = build_minimap2_command("amplicons.fasta", "reads.fastq.gz", threads=2)
    assert command == ["minimap2", "-a", "-t", "2", "amplicons.fasta", "reads.fastq.gz"]
    preset_command = build_minimap2_command("amplicons.fasta", "reads.fastq.gz", threads=2, preset="sr")
    assert preset_command == ["minimap2", "-a", "-t", "2", "-x", "sr", "amplicons.fasta", "reads.fastq.gz"]


def test_assembly_read_support_runs_minimap2(tmp_path, monkeypatch):
    reference = tmp_path / "assembly_amplicons.fasta"
    reference.write_text(">VNTR_01\nACGT\n")
    reads = tmp_path / "reads.fastq"
    reads.write_text("@read1\nACGT\n+\nIIII\n")
    sam = tmp_path / "read_support.sam"
    commands = []

    monkeypatch.setattr(
        "mlvamaps.assembly_call.check_minimap2", lambda executable: "/fake/minimap2"
    )

    def fake_run(command, stage, stdout_path=None):
        commands.append((command, stage))
        stdout_path.write_text(
            "@SQ\tSN:VNTR_01\tLN:4\n"
            "read1\t0\tVNTR_01\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
        )

    monkeypatch.setattr("mlvamaps.assembly_call.run_minimap2_command", fake_run)
    depth = run_minimap2_depth(
        reference,
        reads,
        sam,
        {"VNTR_01": 4},
        threads=2,
        minimap2_preset="sr",
        executable="custom-minimap2",
    )

    assert commands == [
        (
            [
                "/fake/minimap2",
                "-a",
                "-t",
                "2",
                "-x",
                "sr",
                str(reference),
                str(reads),
            ],
            "assembly read-support mapping",
        )
    ]
    assert depth["VNTR_01"] == {"mapped_reads": 1, "mean_coverage": 1.0}




def test_assembly_alignment_depth_from_sam(tmp_path):
    products = [
        {
            "product_id": "VNTR_01|contig1|forward|5-52",
            "locus_id": "VNTR_01",
            "contig": "contig1",
            "contig_start": 5,
            "contig_end": 52,
            "product_size_bp": 48,
        }
    ]
    sam = tmp_path / "assembly_reads.sam"
    sam.write_text(
        "@SQ\tSN:contig1\tLN:56\n"
        "read1\t0\tcontig1\t5\t60\t48M\t*\t0\t0\tACGT\tIIII\n"
        "read2\t0\tcontig1\t20\t60\t10M\t*\t0\t0\tACGT\tIIII\n"
        "read3\t0\tother\t1\t60\t10M\t*\t0\t0\tACGT\tIIII\n"
    )
    depth = read_alignment_depth(sam, products)
    assert depth["VNTR_01|contig1|forward|5-52"]["mapped_reads"] == 2
    assert round(depth["VNTR_01|contig1|forward|5-52"]["mean_coverage"], 3) == 1.208


def test_sassy_cli_is_used_for_approximate_matching(monkeypatch):
    class FakeSearcher:
        def search(self, pattern, text, k):
            return [
                type("Match", (), {"text_start": 7, "text_end": 11, "cost": 1})(),
                type("Match", (), {"text_start": 3, "text_end": 7, "cost": 0})(),
            ]

    monkeypatch.setattr(sequence, "Searcher", lambda alphabet, rc=False: FakeSearcher())
    sequence._clear_sassy_searchers()
    assert sequence.find_best("ACGT", "TTTACGTTT", 1) == (3, 0)
    sequence._clear_sassy_searchers()
