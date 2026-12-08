from __future__ import annotations

from pathlib import Path

from .allele_inference import ESTIMATION_FIELDS, CONFIDENCE_FIELDS
from .concurrency import DEFAULT_THREADS, resolve_threads
from .io import ReadSpool, read_fastq, read_profiles, write_fastq, write_tsv
from .profile_matching import (
    PROFILE_MATCH_LOCUS_FIELDS,
    build_fingerprint,
    match_profiles,
    profile_match_locus_rows,
    sequence_reference_match_rows,
    repeat_is_comparable,
)
from .mapping_classification import MISSING_LOCUS_FIELDS
from .progress import ProgressReporter
from .primers import read_loci_or_primers
from .qc import filter_reads
from .report import write_report
from .taxon_screen import run_taxon_screen


MATCH_FIELDS = [
    "equivalent_references", "log_likelihood", "model_weight", "locus_balanced_fraction",
    "sample_id",
    "match_type",
    "rank",
    "profile_id",
    "best_profile_id",
    "reference_id",
    "is_best_match",
    "strain_id",
    "metadata",
    "distance",
    "matched_loci",
    "matched_locus_ids",
    "mismatched_loci",
    "uncompared_loci",
    "confidence",
    "compared_loci",
    "mean_negative_log_likelihood",
    "profile_probability_score",
    "query_alleles",
    "profile_alleles",
    "locus_differences",
    *MISSING_LOCUS_FIELDS,
    "match_status",
    "collection_date",
    "latitude",
    "longitude",
    "location",
    "source",
]


SIMPLE_CALL_FIELDS = [
    "sample_id",
    "locus_id",
    "present",
    "repeat_count",
    "repeat_count_raw",
    "product_size_bp",
    "read_depth",
    "primary_read_depth",
    "mean_coverage",
    "allele_confidence",
    "second_best_repeat_count",
    "second_best_probability",
    "inference_method",
    "dominant_variant_fraction",
    "num_candidate_variants",
    "num_confirmed_secondary_variants",
    "secondary_alleles",
    "allele_distribution",
    "status",
    "call_confidence",
    "evidence",
] + ESTIMATION_FIELDS

REPEAT_COUNT_FIELDS = [
    "sample_id",
    "locus_id",
    "repeat_count",
    "repeat_count_raw",
    "read_depth",
    "primary_read_depth",
    "allele_confidence",
    "dominant_variant_fraction",
    "secondary_alleles",
    "status",
    "call_confidence",
] + ESTIMATION_FIELDS

ALLELE_DISTRIBUTION_FIELDS = [
    "sample_id",
    "locus_id",
    "allele",
    "probability",
    "rank",
    "selected",
    "inference_method",
]


def allele_distribution_rows(sample_id: str, call_rows: list[dict]) -> list[dict]:
    """Expand compact posterior strings into an analysis-friendly long table."""
    rows = []
    for call in call_rows:
        selected = call.get("called_repeat_count", call.get("repeat_count", ""))
        method = call.get("estimation_method") or call.get("inference_method", "read_distribution")
        for rank, entry in enumerate(
            filter(None, str(call.get("allele_distribution", "")).split(";")),
            start=1,
        ):
            allele, probability = entry.rsplit(":", 1)
            rows.append(
                {
                    "sample_id": sample_id,
                    "locus_id": call["locus_id"],
                    "allele": allele,
                    "probability": probability,
                    "rank": rank,
                    "selected": "yes" if str(selected) == allele else "no",
                    "inference_method": method,
                }
            )
    return rows


def run_call(
    reads_path: str,
    loci_path: str | None,
    outdir: str,
    sample_id: str,
    primers_path: str | None = None,
    profiles_path: str | None = None,
    database_path: str | None = None,
    recruitment_database_path: str | None = None,
    min_read_length: int = 50,
    max_read_length: int = 100000,
    min_qscore: float = 15.0,
    max_primer_mismatches: int = 2,
    min_depth: int = 3,
    minimap2_bin: str = "minimap2",
    reference_metadata_path: str | None = None,
    taxon_min_loci: int | None = None,
    taxon_identification: bool | None = None,
    threads: int = DEFAULT_THREADS,
    show_progress: bool = False,
    sample_mode: str = "metagenome",
    assembly_round_tolerance: float = 0.25,
    recruitment_preset: str | None = None,
    taxon_screen_index: str | None = None,
    taxon_screen_abs_threshold: int = 2,
    taxon_screen_rel_threshold: float = 0.01,
    deacon_bin: str = "deacon",
    missing_locus_min_depth: float = 3.0,
    missing_locus_min_fraction: float = 0.8,
    missing_locus_penalty: float = 8.0,
    classification_repeat_scale: float = 1.0,
    inference_limits=None,
) -> dict[str, Path]:
    outdir_path = Path(outdir)
    outdir_path.mkdir(parents=True, exist_ok=True)
    progress = ProgressReporter(enabled=show_progress)
    thread_count = resolve_threads(threads)
    progress.step(f"Starting FASTQ call for sample {sample_id!r} with {thread_count} worker(s)")

    progress.step("Loading panel")
    loci = read_loci_or_primers(loci_path, primers_path)
    profiles = read_profiles(profiles_path)
    progress.step(f"Loaded {len(loci):,} loci" + (f" and {len(profiles):,} reference profiles" if profiles else ""))

    screen_summary: dict = {}
    screen_paths: dict[str, Path] = {}
    downstream_reads_path = Path(reads_path)
    if not taxon_screen_index and sample_mode == "metagenome" and database_path:
        database_root = Path(database_path)
        if (database_root / "database").is_dir():
            database_root = database_root / "database"
        built_index = database_root / "deacon" / "target_recruitment.idx"
        if built_index.is_file():
            taxon_screen_index = str(built_index)
    if taxon_screen_index:
        (
            downstream_reads_path,
            taxon_screen_summary_path,
            screen_summary,
        ) = run_taxon_screen(
            reads_path,
            taxon_screen_index,
            outdir_path / "taxon_screen",
            thread_count,
            absolute_threshold=taxon_screen_abs_threshold,
            relative_threshold=taxon_screen_rel_threshold,
            executable=deacon_bin,
            progress=progress,
        )
        screen_paths = {
            "taxon_screened_reads": downstream_reads_path,
            "taxon_screen_summary": taxon_screen_summary_path,
        }

    with ReadSpool() as filtered_reads:
        progress.step("Filtering reads")
        filtered_reads, qc_rows = filter_reads(read_fastq(downstream_reads_path), min_read_length,
                                              max_read_length, min_qscore, progress, retained=filtered_reads)
        if screen_summary:
            qc_rows.extend(
                [
                    {
                        "metric": "taxon_screen_input_reads",
                        "value": int(screen_summary.get("seqs_in", 0)),
                    },
                    {
                        "metric": "taxon_screen_retained_reads",
                        "value": int(screen_summary.get("seqs_out", 0)),
                    },
                    {
                        "metric": "taxon_screen_rejected_reads",
                        "value": int(screen_summary.get("seqs_removed", 0)),
                    },
                    {
                        "metric": "taxon_screen_retained_bp",
                        "value": int(screen_summary.get("bp_out", 0)),
                    },
                ]
            )
        progress.step(f"Kept {len(filtered_reads):,}/{qc_rows[0]['value']:,} reads after QC")
        write_tsv(qc_rows, outdir_path / "qc_summary.tsv", ["metric", "value"])
        from .mapping_classification import observed_reference_contexts
        from .candidate_contexts import generate_candidate_contexts
        from .landmark_call import call_landmarks
        from .io import normalize_read_id
        database = database_path or recruitment_database_path
        contexts = (observed_reference_contexts(database, loci, assembly_round_tolerance)[1]
                    if database else generate_candidate_contexts(loci))
        landmarks = call_landmarks(loci, contexts if database else [], min_depth)

        def observed_reads():
            for read in filtered_reads:
                # The spool already checked literal IDs. Check aliases before
                # counting single-file reads as independent physical molecules.
                molecule, mate = normalize_read_id(read.read_id)
                if mate is not None and (molecule in filtered_reads.offsets
                        or f"{molecule}/{3-mate}" in filtered_reads.offsets):
                    raise ValueError(f"Duplicate FASTQ molecule ID {molecule!r}")
                landmarks.add(read.sequence)
                yield read
        write_fastq(observed_reads(), outdir_path / "filtered_reads.fastq.gz")

        # Long reads of unstated technology are mapped as accurate ONT (lr:hq).
        preset = {
            "map-ont": "ont", "ont": "ont", "lr:hq": "ont-hq",
            "map-hifi": "hifi", "hifi": "hifi",
        }.get(str(recruitment_preset or "").lower(), "ont-hq")
        # Observed-reference alignments are shared with reference classification.
        reference_alignments = []
        molecule_calls = {}
        unified_paths: dict[str, Path] = {}
        if filtered_reads:
            from .unified_fastq import run_unified_fastq_inference

            progress.step("Mapping reads to observed reference loci and rebuilding locus products")
            unified_calls, _evidence, molecule_calls, unified_paths = run_unified_fastq_inference(
                reads1=outdir_path / "filtered_reads.fastq.gz",
                reads2=None,
                loci=loci,
                database_path=database,
                contexts=contexts, landmarks=landmarks,
                outdir=outdir_path,
                sample_id=sample_id,
                technology=preset,
                minimap2_bin=minimap2_bin,
                threads=thread_count,
                minimum_molecules=min_depth,
                keep_alignments=True,
                round_tolerance=assembly_round_tolerance,
                primer_assignments=[],
                rescue_reads=filtered_reads,
                max_primer_mismatches=max_primer_mismatches,
                reference_alignments=reference_alignments,
                inference_limits=inference_limits,
            )
        else:
            from .allele_inference import COMMON_LOCUS_CALL_FIELDS, product_calls
            from .landmark_call import write_landmark_distances

            unified_calls = product_calls([], loci, sample_id, preset)[0]
            unified_paths["common_locus_calls"] = outdir_path / "common_locus_calls.tsv"
            write_tsv(unified_calls, unified_paths["common_locus_calls"], COMMON_LOCUS_CALL_FIELDS)
            unified_paths["landmark_distances"] = write_landmark_distances(
                loci, contexts if database else [], landmarks, outdir_path, assembly_round_tolerance)
            # Overwrite sequence outputs so an earlier run's results cannot survive.
            from .alignment_evidence import EVIDENCE_FIELDS
            from .io import write_fasta
            for name in ("query_loci", "taxonomic_query_sequences"):
                unified_paths[name] = outdir_path / f"{name}.fasta"
                write_fasta([], unified_paths[name])
            unified_paths["molecule_evidence"] = outdir_path / "molecule_candidate_evidence.tsv"
            write_tsv([], unified_paths["molecule_evidence"], EVIDENCE_FIELDS)
            from .allele_inference import InferenceThresholds
            from .evidence_reporting import write_evidence_reports
            unified_paths.update(write_evidence_reports(
                unified_calls, [], loci, outdir_path, inference_limits or InferenceThresholds(),
                round_tolerance=assembly_round_tolerance, max_primer_mismatches=max_primer_mismatches))

    from .assembly_call import allele_rows_from_assembly_calls
    from .unified_fastq import common_calls_to_compatibility

    progress.step("Writing calls")
    calls = common_calls_to_compatibility(unified_calls)
    allele_rows = allele_rows_from_assembly_calls(calls)
    write_tsv(allele_distribution_rows(sample_id, calls), outdir_path / "allele_probability_distribution.tsv",
              ALLELE_DISTRIBUTION_FIELDS)
    write_tsv(calls, outdir_path / "calls.tsv", SIMPLE_CALL_FIELDS + CONFIDENCE_FIELDS)
    write_tsv(calls, outdir_path / "locus_repeat_counts.tsv", REPEAT_COUNT_FIELDS + CONFIDENCE_FIELDS)
    from .sample_metadata import write_csv
    write_csv([{"genome_id": sample_id, **row} for row in calls], outdir_path / "myoga_loci.csv",
              ["genome_id"] + SIMPLE_CALL_FIELDS + CONFIDENCE_FIELDS)

    fingerprint_rows, probabilistic_rows = build_fingerprint(sample_id, allele_rows, loci)
    write_tsv(fingerprint_rows, outdir_path / "mlva_fingerprint.tsv", ["sample_id"] + [locus.locus_id for locus in loci])
    write_tsv(probabilistic_rows, outdir_path / "mlva_fingerprint_probabilistic.tsv",
              ["sample_id", "locus_id", "repeat_count", "posterior_probability"] + CONFIDENCE_FIELDS)
    match_rows = match_profiles(sample_id, fingerprint_rows[0], profiles, allele_rows=allele_rows)
    profile_matches_path = outdir_path / "profile_matches.tsv"
    profile_match_loci_path = outdir_path / "profile_match_loci.tsv"
    write_tsv(profile_match_locus_rows(sample_id, fingerprint_rows[0], profiles, match_rows, allele_rows),
              profile_match_loci_path, PROFILE_MATCH_LOCUS_FIELDS)
    classification_paths: dict[str, Path] = {}
    reference_rows: list[dict] = []
    closest_reference_bands: list[dict] = []
    if database_path:
        progress.step("Classifying original VNTR evidence against observed reference sequences")
        from .mapping_classification import run_mapping_classification
        classification_paths.update(run_mapping_classification(
            database_path=database_path, loci=loci, outdir=outdir_path, sample_id=sample_id,
            reads1=outdir_path / "filtered_reads.fastq.gz", technology=preset,
            read_alignments=reference_alignments, measured_repeats=molecule_calls,
            round_tolerance=assembly_round_tolerance,
            sample_mode=sample_mode,
            threads=thread_count, minimap2_bin=minimap2_bin,
            locus_quality={str(row["locus"]): {"depth": row["molecule_support"], "status": row["status"]} for row in unified_calls},
            query_repeat_counts={str(row["locus_id"]): row.get("repeat_count", "") for row in calls
                                 if repeat_is_comparable(row)},
            reference_metadata_path=reference_metadata_path,
            taxon_identification=taxon_identification, minimum_loci=taxon_min_loci or 2,
            repeat_scale=classification_repeat_scale,
            missing_locus_min_depth=missing_locus_min_depth,
            missing_locus_min_fraction=missing_locus_min_fraction,
            missing_locus_penalty=missing_locus_penalty,
        ))
        reference_rows = read_profiles(classification_paths["mapping_reference_matches"])
        closest_reference_bands = read_profiles(classification_paths["closest_reference_bands"])
    write_tsv(match_rows + sequence_reference_match_rows(reference_rows), profile_matches_path, MATCH_FIELDS)
    progress.step("Writing HTML report")
    write_report(outdir_path, sample_id, allele_rows, loci, match_rows, profiles,
                 reference_rows=reference_rows, closest_reference_bands=closest_reference_bands,
                 taxon_screen_summary=screen_summary)
    progress.step(f"Done. Main calls: {outdir_path / 'calls.tsv'}")

    return {
        "outdir": outdir_path,
        "calls": outdir_path / "calls.tsv",
        "repeat_counts": outdir_path / "locus_repeat_counts.tsv",
        "myoga_loci": outdir_path / "myoga_loci.csv",
        "allele_distribution": outdir_path / "allele_probability_distribution.tsv",
        "fingerprint": outdir_path / "mlva_fingerprint.tsv",
        "profile_matches": profile_matches_path,
        "profile_match_loci": profile_match_loci_path,
        "report": outdir_path / "report.html",
        **screen_paths,
        **unified_paths,
        **classification_paths,
    }
