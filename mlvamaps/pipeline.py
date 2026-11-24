from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from .bayesian_caller import call_loci
from .allele_inference import ESTIMATION_FIELDS, CONFIDENCE_FIELDS
from .concurrency import DEFAULT_THREADS, resolve_threads
from .io import ReadSpool, read_fastq, read_profiles, write_fasta, write_fastq, write_tsv
from .local_assembly import (
    LOCAL_ASSEMBLY_FIELDS,
    assemble_dominant_locus_products,
)
from .mapping import (
    MAPPING_SUMMARY_FIELDS,
    SNP_FIELDS,
    run_locus_mapping,
)
from .mapped_variants import mapped_read_variant_groups
from .mixture import MIXTURE_FIELDS, estimate_variant_mixtures
from .ml_classifier import predict_read_alleles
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
from .repeat_parser import extract_repeat_features
from .report import write_report
from .recruitment import (
    RECRUITMENT_READ_FIELDS,
    RECRUITMENT_SUMMARY_FIELDS,
    recruitment_fallback_evidence,
    recruitment_summary_rows,
    run_read_recruitment,
)
from .taxon_screen import run_taxon_screen


DISAGREEMENT_AUDIT_FIELDS = [
    "sample", "locus", "read_id", "read_length", "strand",
    "candidate_reference", "candidate_reference_allele", "mapq",
    "alignment_score", "cigar", "reference_start", "reference_end",
    "query_alignment_start", "query_alignment_end", "softclip_left",
    "softclip_right", "extracted_query_start", "extracted_query_end",
    "extracted_product_length", "forward_anchor_start", "forward_anchor_end",
    "forward_anchor_identity", "reverse_anchor_start", "reverse_anchor_end",
    "reverse_anchor_identity", "repeat_start", "repeat_end", "repeat_length_bp",
    "raw_repeat_count", "measured_read_allele", "top_allele_probability",
    "second_allele", "second_allele_probability", "measurement_status",
    "failure_reason", "assembly_product_length", "assembly_repeat_length_bp",
    "assembly_raw_repeat_count", "assembly_allele", "fastq_matches_assembly",
]

DISAGREEMENT_SUMMARY_FIELDS = [
    "sample", "locus", "mapped_reads", "informative_reads",
    "full_product_reads", "mapping_measurement_disagreements",
    "combined_read_allele", "consensus_allele", "calls_agree",
]


ASSIGNMENT_FIELDS = [
    "read_id",
    "sample_id",
    "assigned_locus",
    "assignment_score",
    "orientation",
    "primer_forward_detected",
    "primer_reverse_detected",
    "passes_assignment_qc",
    "product_size_bp",
]

FEATURE_FIELDS = [
    "read_id",
    "locus_id",
    "repeat_region_start",
    "repeat_region_end",
    "repeat_region_length_bp",
    "repeat_motif",
    "raw_repeat_count_estimate",
    "nearest_integer_repeat_count",
    "flank_quality_score",
    "repeat_pattern",
    "repeat_sequence",
    "mean_qscore",
    "mismatch_count_in_repeat_region",
    "motif_kmer_count",
    "left_primer_score",
    "right_primer_score",
    "left_flank_score",
    "right_flank_score",
    "product_size_bp",
    "repeat_measurement_method",
]

ASV_FIELDS = [
    "sample_id",
    "locus_id",
    "variant_id",
    "repeat_count",
    "support_reads",
    "unique_sequences",
    "frequency",
    "representative_read_id",
    "representative_pattern",
    "representative_sequence",
    "representative_length_bp",
    "reads_with_indels",
    "total_insertions",
    "total_deletions",
    "total_substitutions",
    "mean_edit_distance_to_representative",
    "max_edit_distance_to_representative",
]

ASV_MEMBERSHIP_FIELDS = [
    "sample_id",
    "read_id",
    "locus_id",
    "variant_id",
    "repeat_count",
    "repeat_sequence",
    "aligned_repeat_sequence",
    "aligned_representative_sequence",
    "insertions_vs_representative",
    "deletions_vs_representative",
    "substitutions_vs_representative",
    "edit_distance_to_representative",
]

PREDICTION_FIELDS = [
    "read_id",
    "locus_id",
    "predicted_repeat_count",
    "probability",
    "top_alt_repeat_count",
    "top_alt_probability",
    "variant_id",
    "insertions_vs_representative",
    "deletions_vs_representative",
    "substitutions_vs_representative",
    "evidence_weight",
    "raw_repeat_count_estimate",
    "measurement_sigma",
    "measurement_repeat_count_estimate",
]

ALLELE_FIELDS = [
    "sample_id",
    "locus_id",
    "called_repeat_count",
    "posterior_probability",
    "second_best_repeat_count",
    "second_best_posterior",
    "read_depth",
    "effective_read_depth",
    "primary_read_depth",
    "primary_effective_read_depth",
    "confidence_effective_depth",
    "num_vntr_asvs",
    "num_meaningful_variants",
    "num_candidate_variants",
    "num_confirmed_secondary_variants",
    "dominant_vntr_asv",
    "dominant_variant_fraction",
    "secondary_alleles",
    "allele_distribution",
    "call_status",
    "sample_mode",
    "calling_convention",
    "primary_product_size_bp",
    "primary_repeat_count_raw",
    "primary_measurement_source",
    "evidence_status",
    "credible_alleles",
    "full_product_reads",
    "repeat_informative_reads",
    "forward_strand_reads",
    "reverse_strand_reads",
    "median_mapping_quality",
    "median_anchor_identity",
    "consensus_read_agreement",
] + ESTIMATION_FIELDS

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


def simple_call_rows_from_alleles(sample_id: str, allele_rows: list[dict]) -> list[dict]:
    rows = []
    for row in allele_rows:
        read_depth = int(row.get("read_depth") or 0)
        present = read_depth > 0
        repeat_count = row.get("called_repeat_count", "")
        dominant_fraction = float(row.get("dominant_variant_fraction") or 0)
        if present:
            dominant = row.get("dominant_vntr_asv", "")
            meaningful = int(row.get("num_meaningful_variants") or 0)
            evidence = (
                f"{read_depth} assigned reads; "
                f"{int(row.get('primary_read_depth') or 0)} primary reads; "
                f"{meaningful} meaningful variant(s); dominant {dominant} at "
                f"{dominant_fraction:.1%}"
            )
        else:
            evidence = "no assigned reads"
        rows.append(
            {
                "sample_id": sample_id,
                "locus_id": row["locus_id"],
                "present": "yes" if present else "no",
                "repeat_count": repeat_count,
                "repeat_count_raw": row.get(
                    "primary_repeat_count_raw", repeat_count
                ),
                "product_size_bp": row.get("primary_product_size_bp", ""),
                "read_depth": read_depth,
                "primary_read_depth": int(row.get("primary_read_depth") or 0),
                "mean_coverage": "",
                "allele_confidence": row.get("posterior_probability", 0.0),
                "second_best_repeat_count": row.get("second_best_repeat_count", ""),
                "second_best_probability": row.get("second_best_posterior", 0.0),
                "inference_method": (
                    row.get("primary_measurement_source")
                    or ("assembly_equivalent_read_distribution" if row.get("calling_convention") == "assembly"
                        else "read_distribution")
                ),
                "dominant_variant_fraction": dominant_fraction,
                "num_candidate_variants": int(
                    row.get("num_candidate_variants") or 0
                ),
                "num_confirmed_secondary_variants": int(
                    row.get("num_confirmed_secondary_variants") or 0
                ),
                "secondary_alleles": row.get("secondary_alleles", ""),
                "allele_distribution": row.get("allele_distribution", ""),
                "status": row["call_status"],
                "evidence": evidence + (f"; {row['estimation_reason']}"
                                        if row.get("estimation_reason") else ""),
                **{field: row.get(field, "") for field in ESTIMATION_FIELDS},
                **{field: row[field] for field in CONFIDENCE_FIELDS if field in row},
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
    min_posterior: float = 0.75,
    repeat_range_tolerance: float = 1.0,
    min_mixture_fraction: float = 0.01,
    min_secondary_reads: int = 2,
    minimap2_bin: str = "minimap2",
    reference_metadata_path: str | None = None,
    taxon_min_loci: int | None = None,
    taxon_identification: bool | None = None,
    locus_mapping: bool = True,
    min_mapping_quality: int = 0,
    min_base_quality: int = 20,
    min_snp_depth: int = 3,
    min_snp_alternate_reads: int = 2,
    min_snp_frequency: float = 0.2,
    threads: int = DEFAULT_THREADS,
    show_progress: bool = False,
    sample_mode: str = "metagenome",
    assembly_round_tolerance: float = 0.25,
    max_confidence_depth: float = 25.0,
    recruitment_preset: str | None = None,
    recruitment_min_identity: float = 0.9,
    recruitment_min_aligned_bp: int = 100,
    recruitment_min_locus_margin: int = 10,
    debug_disagreements: bool = False,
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
        from .landmark_call import apply_call_landmarks, call_landmarks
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

        primer_assignments = []
        # Primer recovery can supply measurements even when a read fails to map.
        # Observed-reference alignments are shared with reference classification.
        reference_alignments = []
        _molecule_calls = {}
        unified_calls: list[dict] = []
        unified_paths: dict[str, Path] = {}
        if filtered_reads:
            from .unified_fastq import run_unified_fastq_inference

            preset = {
                "map-ont": "ont", "ont": "ont", "lr:hq": "ont-hq",
                "map-hifi": "hifi", "hifi": "hifi",
            }.get(str(recruitment_preset or "").lower(), "hifi")
            progress.step("Mapping reads directly to observed reference loci")
            unified_calls, _candidate_evidence, _molecule_calls, unified_paths = (
                run_unified_fastq_inference(
                    reads1=outdir_path / "filtered_reads.fastq.gz",
                    reads2=None,
                    loci=loci,
                    database_path=database_path or recruitment_database_path,
                    contexts=contexts, landmarks=landmarks,
                    outdir=outdir_path,
                    sample_id=sample_id,
                    technology=preset,
                    minimap2_bin=minimap2_bin,
                    threads=thread_count,
                    minimum_molecules=min_depth,
                    minimum_probability=min_posterior,
                    keep_alignments=True,
                    round_tolerance=assembly_round_tolerance,
                    primer_assignments=primer_assignments,
                    rescue_reads=filtered_reads,
                    max_primer_mismatches=max_primer_mismatches,
                    reference_alignments=reference_alignments,
                    sample_mode=sample_mode,
                    mixture_min_fraction=min_mixture_fraction,
                    mixture_min_molecules=min_secondary_reads,
                    inference_limits=inference_limits,
                )
            )

        else:
            from .allele_inference import COMMON_LOCUS_CALL_FIELDS, InferenceThresholds, infer_alleles, finalize_repeat_count_calls
            from .evidence_reporting import write_evidence_reports
            limits = inference_limits or InferenceThresholds()
            unified_calls, _molecule_calls = infer_alleles([], loci, contexts, sample_id, "hifi", limits, require_measurement=True)
            finalize_repeat_count_calls(unified_calls, [], loci, contexts, limits, round_tolerance=assembly_round_tolerance)
            unified_paths["landmark_distances"] = apply_call_landmarks(
                unified_calls, loci, contexts if database else [], landmarks, outdir_path, assembly_round_tolerance)
            unified_paths["fastq_performance"] = outdir_path / "fastq_performance.tsv"
            write_tsv(({"metric": key, "value": value} for key, value in landmarks.metrics.items()),
                      unified_paths["fastq_performance"], ["metric", "value"])
            unified_paths.update(write_evidence_reports(unified_calls, [], loci, outdir_path, limits,
                round_tolerance=assembly_round_tolerance, max_primer_mismatches=max_primer_mismatches))
            unified_paths["common_locus_calls"] = outdir_path / "common_locus_calls.tsv"
            write_tsv(unified_calls, unified_paths["common_locus_calls"], COMMON_LOCUS_CALL_FIELDS)
            from .alignment_evidence import EVIDENCE_FIELDS
            from .mapped_reconstruction import resolve_query_products
            _, reconstruction, _, _ = resolve_query_products(
                unified_calls, [], loci, [], sample_id, limits, assembly_round_tolerance, sample_mode=sample_mode)
            for row in reconstruction:
                row["exported"] = "no"
            for name in ("query_loci", "taxonomic_query_sequences"):
                unified_paths[name] = outdir_path / f"{name}.fasta"
                write_fasta([], unified_paths[name])
            unified_paths["query_locus_reconstruction"] = outdir_path / "query_locus_reconstruction.tsv"
            write_tsv(reconstruction, unified_paths["query_locus_reconstruction"], list(reconstruction[0]) if reconstruction else [])
            unified_paths["molecule_evidence"] = outdir_path / "molecule_candidate_evidence.tsv"
            write_tsv([], unified_paths["molecule_evidence"], EVIDENCE_FIELDS)

        recruitment_paths = {
            "recruited_reads": outdir_path / "locus_recruited_reads.tsv",
            "locus_presence": outdir_path / "locus_presence.tsv",
            "local_products": outdir_path / "local_locus_products.fasta.gz",
            "recruitment_references": (
                outdir_path / "recruitment" / "locus_recruitment_references.fasta.gz"
            ),
            "recruitment_alignments": (
                outdir_path / "recruitment" / "read_recruitment.sam"
            ),
        }
        recruited_assignments = []
        recruited_rows: list[dict] = []
        progress.step("Reusing competitive mappings for locus recruitment")
        (
            recruited_rows,
            _presence_rows,
            recruited_assignments,
            recruitment_paths,
        ) = run_read_recruitment(
            filtered_reads,
            loci,
            outdir_path,
            sample_id,
            recruitment_database_path or database_path,
            thread_count,
            executable=minimap2_bin,
            preset=recruitment_preset,
            min_mapping_quality=min_mapping_quality,
            min_alignment_identity=recruitment_min_identity,
            min_aligned_bp=recruitment_min_aligned_bp,
            min_locus_score_margin=recruitment_min_locus_margin,
            mapped_paths=unified_paths if filtered_reads else None,
            round_tolerance=assembly_round_tolerance,
            max_primer_mismatches=max_primer_mismatches,
        )

    recruited_by_read = {
        (assignment.read_id, assignment.assigned_locus): assignment for assignment in recruited_assignments
    }
    recruited_names = {assignment.read_id for assignment in recruited_assignments}
    assignments = []
    for assignment in primer_assignments:
        if assignment.assigned_locus == "UNASSIGNED" and assignment.read_id in recruited_names:
            continue
        recruited = recruited_by_read.get((assignment.read_id, assignment.assigned_locus))
        if not assignment.passes_assignment_qc:
            assignments.append(recruited or assignment)
        elif (
            recruited is not None
            and recruited.assigned_locus == assignment.assigned_locus
            and recruited.locus_measurement is not None
        ):
            assignments.append(
                replace(
                    assignment,
                    locus_measurement=recruited.locus_measurement,
                )
            )
        else:
            assignments.append(assignment)
    primer_read_ids = {(assignment.read_id, assignment.assigned_locus) for assignment in primer_assignments}
    assignments.extend(
        assignment
        for assignment in recruited_assignments
        if (assignment.read_id, assignment.assigned_locus) not in primer_read_ids
    )
    recruited_read_ids = {(str(row["read_id"]), str(row["locus_id"])) for row in recruited_rows}
    for assignment in assignments:
        if (
            not assignment.passes_assignment_qc
            or (assignment.read_id, assignment.assigned_locus) in recruited_read_ids
        ):
            continue
        recruited_rows.append(
            {
                "read_id": assignment.read_id,
                "locus_id": assignment.assigned_locus,
                "reference_name": "",
                "reference_source": "primer_fallback",
                "candidate_allele": "",
                "mapping_quality": "",
                "alignment_identity": assignment.assignment_score,
                "locus_score_margin": "",
                "aligned_query_bp": len(assignment.oriented_sequence),
                "reference_coverage": "",
                "full_product": "yes",
                "genotype_informative": "yes",
                "evidence_class": "FULL_PRODUCT",
            }
        )
    presence_rows = recruitment_summary_rows(sample_id, loci, recruited_rows)
    write_tsv(
        recruited_rows,
        recruitment_paths["recruited_reads"],
        RECRUITMENT_READ_FIELDS,
    )
    write_tsv(
        presence_rows,
        recruitment_paths["locus_presence"],
        RECRUITMENT_SUMMARY_FIELDS,
    )
    assignment_rows = [{field: getattr(row, field) for field in ASSIGNMENT_FIELDS} for row in assignments]
    write_tsv(assignment_rows, outdir_path / "read_locus_assignments.tsv", ASSIGNMENT_FIELDS)
    assigned_count = len({row.read_id for row in assignments if row.passes_assignment_qc})
    progress.step(f"Assigned {assigned_count:,}/{len(filtered_reads):,} reads to loci")

    features = extract_repeat_features(assignments, loci, threads=threads, progress=progress)
    feature_rows = [{field: getattr(row, field) for field in FEATURE_FIELDS} for row in features]
    write_tsv(feature_rows, outdir_path / "read_repeat_features.tsv", FEATURE_FIELDS)
    progress.step(f"Extracted {len(features):,} repeat feature records")

    progress.step(
        "Grouping locus reads by competitive mapping evidence"
    )
    refinement_skips = []
    asv_rows, fasta_records, asv_memberships = mapped_read_variant_groups(
        features,
        recruited_rows,
        sample_id,
        threads=thread_count,
        limits=inference_limits, skipped=refinement_skips,
    )
    unified_paths["variant_refinement_skips"] = outdir_path / "variant_refinement_skips.tsv"
    write_tsv(refinement_skips, unified_paths["variant_refinement_skips"], ["locus_id", "read_id", "reason"])
    fallback_asvs, fallback_predictions = recruitment_fallback_evidence(
        recruited_rows,
        loci,
        {feature.locus_id for feature in features},
        sample_id,
    )
    asv_rows.extend(fallback_asvs)
    fasta_records.extend(
        (
            str(row["variant_id"]),
            str(row["representative_sequence"]),
        )
        for row in fallback_asvs
    )
    for row in asv_rows:
        row["sample_id"] = sample_id
    for row in asv_memberships:
        row["sample_id"] = sample_id
    mapped_variant_path = outdir_path / "mapped_variant_table.tsv"
    mapped_membership_path = outdir_path / "mapped_read_memberships.tsv"
    mapped_representative_path = (
        outdir_path / "mapped_variant_representatives.fasta.gz"
    )
    write_tsv(asv_rows, mapped_variant_path, ASV_FIELDS)
    write_tsv(
        asv_memberships,
        mapped_membership_path,
        ASV_MEMBERSHIP_FIELDS,
    )
    write_fasta(fasta_records, mapped_representative_path)

    progress.step("Estimating meaningful variant fractions with count-based EM")
    mixture_rows = estimate_variant_mixtures(
        asv_rows,
        min_fraction=min_mixture_fraction,
        min_secondary_reads=min_secondary_reads,
        limits=inference_limits,
    )
    write_tsv(
        mixture_rows,
        outdir_path / "vntr_mixture_abundance.tsv",
        MIXTURE_FIELDS,
    )
    progress.step("Building dominant per-locus SPOARS POA assemblies")
    (
        local_products,
        primary_product_measurements,
        local_assembly_rows,
        _local_assembly_pcr_paths,
    ) = assemble_dominant_locus_products(
        features,
        asv_memberships,
        mixture_rows,
        loci,
        outdir_path / "local_assembly_pcr",
        sample_id,
        max_primer_mismatches,
        assembly_round_tolerance,
        thread_count,
        limits=inference_limits,
    )
    write_fasta(local_products, recruitment_paths["local_products"])
    local_assembly_path = outdir_path / "local_assembly_concordance.tsv"
    write_tsv(
        local_assembly_rows,
        local_assembly_path,
        LOCAL_ASSEMBLY_FIELDS,
    )
    mapping_rows: list[dict] = []
    snp_rows: list[dict] = []
    if locus_mapping:
        progress.step(
            "Mapping locus reads to assembly-PCR-resolved POA products with minimap2"
        )
        mapping_rows, snp_rows, _mapping_paths = run_locus_mapping(
            features,
            asv_rows,
            outdir_path,
            sample_id,
            thread_count,
            executable=minimap2_bin,
            min_mapping_quality=min_mapping_quality,
            min_base_quality=min_base_quality,
            min_snp_depth=min_snp_depth,
            min_snp_alternate_reads=min_snp_alternate_reads,
            min_snp_frequency=min_snp_frequency,
            primary_product_sequences={
                locus_id: str(measurement["product_sequence"])
                for locus_id, measurement in primary_product_measurements.items()
                if measurement.get("product_sequence")
            },
        )
        progress.step(
            f"Mapped reads at {len(mapping_rows):,} loci and retained {len(snp_rows):,} SNP call(s)"
        )
    write_tsv(
        mapping_rows,
        outdir_path / "locus_mapping_summary.tsv",
        MAPPING_SUMMARY_FIELDS,
    )
    write_tsv(snp_rows, outdir_path / "locus_snps.tsv", SNP_FIELDS)

    progress.step("Calling repeat counts")
    predictions = predict_read_alleles(
        features,
        loci,
        asv_memberships,
        assembly_equivalent=True,
        assembly_round_tolerance=assembly_round_tolerance,
    )
    predictions.extend(fallback_predictions)
    prediction_rows = [{field: getattr(row, field) for field in PREDICTION_FIELDS} for row in predictions]
    write_tsv(prediction_rows, outdir_path / "read_level_allele_predictions.tsv", PREDICTION_FIELDS)

    allele_rows = call_loci(
        predictions,
        loci,
        asv_rows,
        min_depth,
        min_posterior,
        mixture_rows=mixture_rows,
        sample_mode=sample_mode,
        calling_convention="assembly",
        max_confidence_depth=max_confidence_depth,
        repeat_range_tolerance=repeat_range_tolerance,
        primary_product_measurements=primary_product_measurements,
        read_evidence_rows=recruited_rows,
    )
    # The shared caller owns repeat-state selection and status semantics. SPOARS
    # and the historical read workflow remain sequence/confirmation evidence.
    unified_by_locus = {str(row["locus"]): row for row in unified_calls}
    for row in allele_rows:
        row["sample_id"] = sample_id
        shared = unified_by_locus.get(str(row["locus_id"]))
        if shared is None:
            continue
        status_map = {
            "called": "PASS", "low_coverage": "LOW_DEPTH",
            "detected_unresolved": "PRESENT_COUNT_UNKNOWN", "ambiguous": "AMBIGUOUS",
            "not_found": "LOCUS_DROPOUT", "mixed": "MULTIPLE_VARIANTS", "estimated": "ESTIMATED",
        }
        row.update({
            "called_repeat_count": shared["repeat_count"],
            "primary_repeat_count_raw": shared.get("repeat_count_raw", ""),
            "posterior_probability": shared["best_probability"],
            "second_best_repeat_count": (
                str(shared["candidate_distribution"]).split(";")[1].split(":", 1)[0]
                if len(str(shared["candidate_distribution"]).split(";")) > 1 else ""
            ),
            "second_best_posterior": shared["second_best_probability"],
            "read_depth": shared["presence_support"],
            "primary_read_depth": shared.get("primary_molecule_support", shared["molecule_support"]),
            "dominant_variant_fraction": shared["dominant_fraction"] or 0,
            "allele_distribution": shared["candidate_distribution"],
            "call_status": status_map[str(shared["status"])],
            "primary_measurement_source": shared.get("estimation_method") or shared.get("inference_method") or (
                "observed_reference_molecule_measurement" if database_path else "shared_competitive_minimap2_inference"),
            **{field: shared.get(field, "") for field in ESTIMATION_FIELDS},
            **{field: shared.get(field, "") for field in CONFIDENCE_FIELDS},
            "evidence_status": str(shared["status"]).upper(),
            "full_product_reads": shared["direct_product_support"],
            "repeat_informative_reads": shared["full_span_support"],
        })
        if shared["status"] == "estimated":
            # Consensus sizing is separate evidence, not the source of this estimate.
            row.update(primary_product_size_bp="")
    write_tsv(allele_rows, outdir_path / "allele_calls.tsv", ALLELE_FIELDS + CONFIDENCE_FIELDS)
    allele_distribution_path = outdir_path / "allele_probability_distribution.tsv"
    write_tsv(
        allele_distribution_rows(sample_id, allele_rows),
        allele_distribution_path,
        ALLELE_DISTRIBUTION_FIELDS,
    )
    simple_call_rows = simple_call_rows_from_alleles(sample_id, allele_rows)
    disagreement_audit_path = outdir_path / "read_locus_disagreement_audit.tsv"
    disagreement_summary_path = outdir_path / "locus_disagreement_summary.tsv"
    if debug_disagreements:
        detailed_rows = []
        for row in recruited_rows:
            detailed_rows.append({
                **{field: row.get(field, "") for field in DISAGREEMENT_AUDIT_FIELDS},
                "sample": sample_id,
                "locus": row.get("locus_id", ""),
                "read_id": row.get("read_id", ""),
                "read_length": row.get("read_length", ""),
                "strand": row.get("strand", ""),
                "candidate_reference": row.get("reference_name", ""),
                "candidate_reference_allele": row.get("candidate_allele", ""),
                "mapq": row.get("mapping_quality", ""),
                "alignment_score": row.get("recruitment_alignment_score", ""),
            })
        write_tsv(detailed_rows, disagreement_audit_path, DISAGREEMENT_AUDIT_FIELDS)
        call_by_locus = {str(row["locus_id"]): row for row in allele_rows}
        summary_rows = []
        for locus in loci:
            locus_rows = [row for row in recruited_rows if str(row.get("locus_id", "")) == locus.locus_id]
            call = call_by_locus.get(locus.locus_id, {})
            combined = call.get("called_repeat_count", "")
            consensus = primary_product_measurements.get(locus.locus_id, {}).get("called_repeat_count", "")
            summary_rows.append({
                "sample": sample_id,
                "locus": locus.locus_id,
                "mapped_reads": len(locus_rows),
                "informative_reads": sum(row.get("genotype_informative") == "yes" for row in locus_rows),
                "full_product_reads": sum(row.get("full_product") == "yes" for row in locus_rows),
                "mapping_measurement_disagreements": sum(str(row.get("candidate_allele", "")) != str(row.get("measured_read_allele", "")) for row in locus_rows if row.get("measured_read_allele", "") != ""),
                "combined_read_allele": combined,
                "consensus_allele": consensus,
                "calls_agree": "" if combined == "" or consensus == "" else ("yes" if str(combined) == str(consensus) else "no"),
            })
        write_tsv(summary_rows, disagreement_summary_path, DISAGREEMENT_SUMMARY_FIELDS)
    write_tsv(simple_call_rows, outdir_path / "calls.tsv", SIMPLE_CALL_FIELDS + CONFIDENCE_FIELDS)
    write_tsv(simple_call_rows, outdir_path / "locus_repeat_counts.tsv", REPEAT_COUNT_FIELDS + CONFIDENCE_FIELDS)
    from .sample_metadata import write_csv
    write_csv([{"genome_id": sample_id, **row} for row in simple_call_rows], outdir_path / "myoga_loci.csv",
              ["genome_id"] + SIMPLE_CALL_FIELDS + CONFIDENCE_FIELDS)

    fingerprint_rows, probabilistic_rows = build_fingerprint(sample_id, allele_rows, loci)
    fingerprint_fields = ["sample_id"] + [locus.locus_id for locus in loci]
    write_tsv(fingerprint_rows, outdir_path / "mlva_fingerprint.tsv", fingerprint_fields)
    write_tsv(
        probabilistic_rows,
        outdir_path / "mlva_fingerprint_probabilistic.tsv",
        ["sample_id", "locus_id", "repeat_count", "posterior_probability"] + CONFIDENCE_FIELDS,
    )

    match_rows = match_profiles(
        sample_id,
        fingerprint_rows[0],
        profiles,
        allele_rows=allele_rows,
    )
    profile_matches_path = outdir_path / "profile_matches.tsv"
    profile_match_loci_path = outdir_path / "profile_match_loci.tsv"
    write_tsv(
        profile_match_locus_rows(
            sample_id,
            fingerprint_rows[0],
            profiles,
            match_rows,
            allele_rows,
        ),
        profile_match_loci_path,
        PROFILE_MATCH_LOCUS_FIELDS,
    )
    classification_paths: dict[str, Path] = {}
    reference_rows: list[dict] = []
    closest_reference_bands: list[dict] = []
    if database_path:
        progress.step(
            "Classifying original VNTR evidence against observed reference sequences"
        )
        from .mapping_classification import run_mapping_classification
        classification_paths.update(run_mapping_classification(
            database_path=database_path, loci=loci, outdir=outdir_path, sample_id=sample_id,
            reads1=outdir_path / "filtered_reads.fastq.gz", technology=preset if filtered_reads else "hifi",
            read_alignments=reference_alignments, measured_repeats=_molecule_calls,
            round_tolerance=assembly_round_tolerance,
            sample_mode=sample_mode,
            threads=thread_count, minimap2_bin=minimap2_bin,
            locus_quality={str(row["locus"]): {"depth": row["molecule_support"], "status": row["status"]} for row in unified_calls},
            query_repeat_counts={str(row["locus_id"]): row.get("repeat_count", "") for row in simple_call_rows
                                 if repeat_is_comparable(row)},
            reference_metadata_path=reference_metadata_path,
            taxon_identification=taxon_identification, minimum_loci=taxon_min_loci or 2,
            repeat_scale=classification_repeat_scale,
            missing_locus_min_depth=missing_locus_min_depth,
            missing_locus_min_fraction=missing_locus_min_fraction,
            missing_locus_penalty=missing_locus_penalty,
        ))
        reference_rows = read_profiles(classification_paths["mapping_reference_matches"])
        closest_reference_bands = read_profiles(
            classification_paths["closest_reference_bands"]
        )
    output_match_rows = match_rows + sequence_reference_match_rows(
        reference_rows
    )
    write_tsv(output_match_rows, profile_matches_path, MATCH_FIELDS)
    progress.step("Writing HTML report")
    write_report(
        outdir_path,
        sample_id,
        allele_rows,
        loci,
        match_rows,
        profiles,
        asv_rows,
        mapping_rows,
        snp_rows,
        mixture_rows,
        reference_rows,
        closest_reference_bands,
        presence_rows,
        local_assembly_rows,
        screen_summary,
    )
    progress.step(f"Done. Main calls: {outdir_path / 'calls.tsv'}")

    return {
        "outdir": outdir_path,
        "calls": outdir_path / "calls.tsv",
        "allele_calls": outdir_path / "allele_calls.tsv",
        "repeat_counts": outdir_path / "locus_repeat_counts.tsv",
        "myoga_loci": outdir_path / "myoga_loci.csv",
        "allele_distribution": allele_distribution_path,
        "mapped_variant_table": mapped_variant_path,
        "mapped_read_memberships": mapped_membership_path,
        "mapped_variant_representatives": mapped_representative_path,
        # Compatibility aliases for callers using the 0.1 result dictionary.
        "asv_table": mapped_variant_path,
        "asv_memberships": mapped_membership_path,
        "asv_representatives": mapped_representative_path,
        "mixture_abundance": outdir_path / "vntr_mixture_abundance.tsv",
        "mapping_summary": outdir_path / "locus_mapping_summary.tsv",
        "mapping_snps": outdir_path / "locus_snps.tsv",
        "mapping_references": outdir_path / "locus_mapping_references.fasta.gz",
        "mapping_alignments": outdir_path / "locus_read_alignments.sam",
        "minimap2": outdir_path / "minimap2",
        "in_silico_pcr": outdir_path / "in_silico_pcr",
        "local_assembly_concordance": local_assembly_path,
        "local_assembly_pcr": outdir_path / "local_assembly_pcr",
        "fingerprint": outdir_path / "mlva_fingerprint.tsv",
        "profile_matches": profile_matches_path,
        "profile_match_loci": profile_match_loci_path,
        "report": outdir_path / "report.html",
        "disagreement_audit": disagreement_audit_path,
        "disagreement_summary": disagreement_summary_path,
        **screen_paths,
        **recruitment_paths,
        **unified_paths,
        **classification_paths,
    }
