"""Shared FASTQ driver: map reads to observed loci, measure molecules, call products."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from dataclasses import replace
from time import perf_counter

from .alignment_evidence import CandidateAlignment, CandidateEvidence, EVIDENCE_FIELDS, evidence_row
from .allele_inference import (
    COMMON_LOCUS_CALL_FIELDS,
    CONFIDENCE_FIELDS,
    ESTIMATION_FIELDS,
    InferenceThresholds,
    product_calls,
)
from .candidate_contexts import CandidateContext, generate_candidate_contexts, write_candidate_contexts
from .io import ReadSpool, normalize_read_id, write_fasta, write_tsv
from .long_read_evidence import extract_long_read_evidence, flank_error_model, long_read_measurement_metadata
from .minimap_mapping import map_reads_to_candidates_bam
from .models import Assignment, Locus
from .short_read_evidence import extract_short_read_evidence


def taxonomic_query_sequences(calls, products):
    """Export the sample product behind each accepted call."""
    return {str(call["locus"]): products[str(call["locus"])]
            for call in calls if call["status"] == "called" and str(call["locus"]) in products}


def run_unified_fastq_inference(
    *,
    reads1: str | Path,
    reads2: str | Path | None,
    reads_unpaired: str | Path | None = None,
    loci: list[Locus],
    database_path: str | Path | None,
    outdir: str | Path,
    sample_id: str,
    technology: str,
    minimap2_bin: str,
    threads: int,
    minimum_molecules: int,
    maximum_candidate_repeat_count: int = 100,
    keep_alignments: bool = False,
    round_tolerance: float = 0.25,
    contexts: list[CandidateContext] | None = None,
    landmarks=None,
    recruited_fragments: dict | None = None,
    primer_assignments: list[Assignment] | None = None,
    rescue_reads: list | None = None,
    max_primer_mismatches: int = 2,
    reference_alignments: list[CandidateAlignment] | None = None,
    short_no_assembly: bool = False,
    geometries: dict | None = None,
    repeat_pairs=None,
    inference_limits: InferenceThresholds | None = None,
) -> tuple[list[dict[str, object]], list[CandidateEvidence], dict[tuple[str, str], int | float], dict[str, Path]]:
    """Map observed loci, measure molecules, and optionally retain mappings for typing.

    ``reference_alignments`` is filled in place so callers can reuse this exact
    observed-reference mapping for classification without mapping FASTQ twice.
    """
    outdir = Path(outdir)
    thresholds = replace(inference_limits or InferenceThresholds(), minimum_molecules=minimum_molecules)
    work = outdir / "candidate_mapping"
    work.mkdir(parents=True, exist_ok=True)
    if contexts is None:
        if database_path:
            from .mapping_classification import observed_reference_contexts

            _root, contexts, _members = observed_reference_contexts(database_path, loci, round_tolerance)
        else:
            contexts = generate_candidate_contexts(loci, maximum=maximum_candidate_repeat_count)
    paths = write_candidate_contexts(contexts, work)
    bam = work / "candidate_alignments.bam"
    unmapped_mates = {}
    started = perf_counter()
    alignments = map_reads_to_candidates_bam(
        paths["fasta"], reads1, reads2, contexts, bam, threads, technology,
        executable=minimap2_bin,
        max_secondary=max(100, len(contexts)),
        include_unknown_repeats=bool(database_path),
        retain_all_competitors=bool(database_path),
        unmapped_mates=unmapped_mates if technology == "illumina" else None,
        query_reads=rescue_reads if technology != "illumina" and hasattr(rescue_reads, "get") else None,
    )
    orphan_bam = None
    if reads_unpaired is not None:
        if technology != "illumina":
            raise ValueError("Additional unpaired reads are supported only for Illumina inputs")
        orphan_bam = work / "orphan_alignments.bam"
        alignments.extend(map_reads_to_candidates_bam(
            paths["fasta"], reads_unpaired, None, contexts, orphan_bam, threads, technology,
            executable=minimap2_bin, max_secondary=max(100, len(contexts)),
            include_unknown_repeats=bool(database_path), retain_all_competitors=bool(database_path),
        ))
    mapped_at = perf_counter()
    if database_path and reference_alignments is not None:
        reference_alignments.extend(alignments)
    from .mapped_reconstruction import recruit_mapping_fragments

    ambiguous_assignments = {}
    if technology == "illumina":
        recruited_fragments = recruit_mapping_fragments(
            alignments, contexts, recruited_fragments, unmapped_mates,
            ambiguous_assignments=ambiguous_assignments,
        )
        owners = {name: locus for locus, pool in recruited_fragments.items() for name in pool}
        inference_alignments = [row for row in alignments if owners.get(row.molecule_id) == row.locus_id]
        evidence = extract_short_read_evidence(
            inference_alignments, contexts, loci, round_tolerance=round_tolerance,
            max_primer_mismatches=max_primer_mismatches,
            recruited_fragments=recruited_fragments,
        )
    else:
        pools = recruit_mapping_fragments(alignments, contexts, ambiguous_assignments=ambiguous_assignments,
                                         allow_multi_locus=True)
        owners = {(locus, name) for locus, pool in pools.items() for name in pool}
        inference_alignments = [row for row in alignments if (row.locus_id, row.molecule_id) in owners]
        evidence = extract_long_read_evidence(inference_alignments, contexts, loci, technology,
            round_tolerance=round_tolerance, limits=thresholds, max_primer_mismatches=max_primer_mismatches)
        if rescue_reads is not None:
            from .in_silico_pcr import read_pcr_results, run_in_silico_pcr_loci
            from .locus_assignment import assignments_from_pcr

            complete = {}
            for row in evidence:
                if row.direct_product_measurement:
                    complete[row.molecule_id] = max(complete.get(row.molecule_id, 0), len(row.metadata.get("product_sequence", "")))
            minimum_product = min((locus.expected_amplicon_min_bp or len(locus.forward_primer) + len(locus.reverse_primer)
                                   for locus in loci), default=1)
            rescue_fasta = outdir / "primer_rescue.fasta.gz"
            with ReadSpool() as unresolved:
                def rescue_records():
                    for read in rescue_reads:
                        measured_length = complete.get(normalize_read_id(read.read_id)[0], 0)
                        if not measured_length or len(read.sequence) >= measured_length + max(1, minimum_product):
                            unresolved.append(read)
                            yield read.read_id, read.sequence
                write_fasta(rescue_records(), rescue_fasta)
                if not unresolved:
                    rescued = []
                else:
                    pcr = run_in_silico_pcr_loci(rescue_fasta, loci, outdir / "in_silico_pcr",
                                                max_errors=max_primer_mismatches, threads=threads)
                    pcr_rows = read_pcr_results(pcr["stats"], pcr["products"])
                    # Failed rescue records have no sequence evidence to retain.
                    # Keep their compact assignments, releasing original bases.
                    rescued = assignments_from_pcr(unresolved, loci, pcr_rows, sample_id,
                                                   retain_unassigned_sequence=False, allow_multi_locus=True)
                if primer_assignments is None:
                    primer_assignments = []
                primer_assignments.extend(rescued)
    if primer_assignments:
        from .locus_measurement import measure_locus_product

        by_locus = {locus.locus_id: locus for locus in loci}
        error_model = flank_error_model(inference_alignments, contexts) if technology in {"ont", "ont-hq"} else None
        refined = {locus.locus_id: {row.molecule_id for row in evidence
                   if row.locus_id == locus.locus_id and row.metadata.get("inference_tier") == 2}
                   for locus in loci}
        for assignment in primer_assignments:
            if not assignment.passes_assignment_qc or assignment.assigned_locus not in by_locus:
                continue
            measurement = measure_locus_product(
                assignment.oriented_sequence, by_locus[assignment.assigned_locus],
                assignment.oriented_quality, source="primer_recovery",
                round_tolerance=round_tolerance,
                max_primer_mismatches=max_primer_mismatches,
            )
            if measurement.called_allele is not None and measurement.status == "FULL_PRODUCT":
                molecule = normalize_read_id(assignment.read_id)[0]
                locus_id = assignment.assigned_locus
                metadata = long_read_measurement_metadata(measurement, by_locus[locus_id], error_model,
                    thresholds, molecule in refined[locus_id] or len(refined[locus_id]) < thresholds.maximum_refinement_reads)
                if metadata.get("inference_tier") == 2:
                    refined[locus_id].add(molecule)
                evidence.append(CandidateEvidence(
                    assignment.assigned_locus, measurement.called_allele,
                    molecule,
                    technology=technology, locus_confidence=1.0,
                    direct_product_measurement=True, full_repeat_span=True,
                    measured_repeat_count=measurement.called_allele,
                    evidence_tier="primer_recovery",
                    metadata={"product_sequence": measurement.product_sequence,
                              "product_quality": measurement.product_quality, **metadata},
                    raw_repeat_count=measurement.raw_repeat_count,
                    repeat_sigma=metadata.get("repeat_sigma"),
                    orientation=assignment.orientation,
                    quality_flags=tuple(flag for flag, present in (
                        ("boundary_ambiguous", metadata.get("boundary_ambiguous")),
                        ("refinement_limited", metadata.get("refinement_fallback")),
                    ) if present),
                ))
    for molecule, candidates in sorted(ambiguous_assignments.items()):
        for locus_id in candidates:
            evidence.append(CandidateEvidence(locus_id, None, molecule, technology=technology,
                candidate_loci=candidates, quality_flags=("ambiguous_locus",), evidence_tier="ambiguous_locus"))
    evidence_at = perf_counter()
    assembled, assembly_reasons = {}, {}
    if technology == "illumina" and not short_no_assembly:
        # Short reads rarely span a whole product, so rebuild it from the
        # locus's recruited fragments as an assembler would.
        from .short_read_fragments import assemble_fragments

        complete = defaultdict(set)
        for row in evidence:
            if row.direct_product_measurement and row.metadata.get("product_sequence"):
                complete[row.locus_id].add(row.molecule_id)
        contexts_by_locus, mapped_by_locus = defaultdict(list), defaultdict(list)
        for context in contexts:
            contexts_by_locus[context.locus_id].append(context)
        for row in inference_alignments:
            mapped_by_locus[row.locus_id].append(row)
        for locus in loci:
            pool = recruited_fragments.get(locus.locus_id, {})
            if not pool or len(complete[locus.locus_id]) >= minimum_molecules:
                continue
            sequence, support, reason = assemble_fragments(
                pool, contexts_by_locus[locus.locus_id], minimum_molecules, mapped_by_locus[locus.locus_id])
            if sequence:
                assembled[locus.locus_id] = (sequence, support)
            else:
                assembly_reasons[locus.locus_id] = reason
    calls, molecule_calls, query_products = product_calls(
        evidence, loci, sample_id, technology, assembled=assembled, assembly_reasons=assembly_reasons,
        minimum_molecules=minimum_molecules, round_tolerance=round_tolerance,
        max_primer_mismatches=max_primer_mismatches, limits=thresholds)
    if geometries:
        from .allele_inference import apply_length_estimates
        from .repeat_length_model import estimate_repeat_lengths

        # Loci with a rebuilt product have a known tract: they calibrate the library.
        known = {locus_id: len(query_products[locus_id]) - geometry.left_length - geometry.right_length
                 for locus_id, geometry in geometries.items()
                 if locus_id in query_products and any(call["locus"] == locus_id and call["status"] == "called"
                                                       for call in calls)}
        estimates, library = estimate_repeat_lengths(
            geometries, recruited_fragments or {}, {name: length for name, length in known.items() if length >= 0},
            repeat_pairs)
        apply_length_estimates(calls, loci, geometries, estimates, library, round_tolerance)
    fragment_paths = {}
    if landmarks is not None:
        from .landmark_call import write_landmark_distances
        fragment_paths["landmark_distances"] = write_landmark_distances(
            loci, contexts if database_path else [], landmarks, outdir, round_tolerance)
    if keep_alignments and assembled:
        fragment_paths["short_read_microassembly"] = outdir / "short_read_microassembly.fasta"
        write_fasta(((name, sequence) for name, (sequence, _support) in assembled.items()),
                    fragment_paths["short_read_microassembly"])
    inferred_at = perf_counter()
    common_calls = outdir / "common_locus_calls.tsv"
    evidence_path = outdir / "molecule_candidate_evidence.tsv"
    from .evidence_reporting import write_evidence_reports
    supplemental_paths = write_evidence_reports(calls, evidence, loci, outdir, thresholds,
        round_tolerance=round_tolerance, max_primer_mismatches=max_primer_mismatches)
    supplemental_paths["fastq_performance"] = outdir / "fastq_performance.tsv"
    performance = [
        {"metric": "competitive_mapping_seconds", "value": mapped_at - started},
        {"metric": "recruitment_and_extraction_seconds", "value": evidence_at - mapped_at},
        {"metric": "product_reconstruction_seconds", "value": inferred_at - evidence_at},
        {"metric": "mapped_molecules", "value": len({row.molecule_id for row in alignments})},
        {"metric": "mapped_molecules_per_second", "value": len({row.molecule_id for row in alignments}) / max(1e-9, inferred_at - started)},
    ]
    if landmarks is not None:
        performance.extend({"metric": key, "value": value} for key, value in landmarks.metrics.items())
    write_tsv(performance, supplemental_paths["fastq_performance"], ["metric", "value"])
    write_tsv(calls, common_calls, COMMON_LOCUS_CALL_FIELDS)
    write_tsv(
        (evidence_row(sample_id, row, molecule_calls.get((row.locus_id, row.molecule_id))) for row in evidence),
        evidence_path,
        EVIDENCE_FIELDS,
    )
    query_sequences = taxonomic_query_sequences(calls, query_products)
    query_path = outdir / "query_loci.fasta"
    write_fasta(query_sequences.items(), query_path)
    # Compatibility filename now contains sample sequence only. Rewrite even
    # when empty so an earlier reference proxy cannot survive a rerun.
    taxonomic_queries = outdir / "taxonomic_query_sequences.fasta"
    write_fasta(query_sequences.items(), taxonomic_queries)
    if not keep_alignments:
        bam.unlink(missing_ok=True)
        if orphan_bam is not None:
            orphan_bam.unlink(missing_ok=True)
    return calls, evidence, molecule_calls, {
        "query_loci": query_path,
        "common_locus_calls": common_calls,
        "molecule_evidence": evidence_path,
        "candidate_contexts": paths["fasta"],
        "candidate_metadata": paths["metadata"],
        "candidate_provenance": paths["provenance"],
        **({"taxonomic_query_sequences": taxonomic_queries} if database_path else {}),
        **({"candidate_alignments": bam} if keep_alignments else {}),
        **({"orphan_alignments": orphan_bam} if keep_alignments and orphan_bam is not None else {}),
        **fragment_paths,
        **supplemental_paths,
    }


def common_calls_to_compatibility(calls: list[dict[str, object]]) -> list[dict[str, object]]:
    """Project shared calls into the established compact ``calls.tsv`` schema."""
    statuses = {
        "called": "PASS",
        "low_coverage": "LOW_DEPTH",
        "detected_unresolved": "PRESENT_COUNT_UNKNOWN",
        "not_found": "NOT_FOUND",
        "estimated": "ESTIMATED",
    }
    output = []
    for row in calls:
        output.append({
            "sample_id": row["sample"],
            "locus_id": row["locus"],
            "present": "no" if row["status"] == "not_found" else "yes",
            "repeat_count": row["repeat_count"],
            "repeat_count_raw": row["repeat_count_raw"],
            "product_size_bp": row["product_size_bp"],
            "read_depth": row["presence_support"],
            "primary_read_depth": row["molecule_support"],
            "mean_coverage": "",
            "allele_confidence": row["best_probability"],
            "second_best_repeat_count": row["secondary_repeat"],
            "second_best_probability": row["secondary_fraction"],
            "inference_method": row["inference_method"],
            **{field: row.get(field, "") for field in ESTIMATION_FIELDS + CONFIDENCE_FIELDS},
            "dominant_variant_fraction": row["dominant_fraction"],
            "num_candidate_variants": len(str(row["candidate_distribution"]).split(";")) if row["candidate_distribution"] else 0,
            "num_confirmed_secondary_variants": 0,
            "secondary_alleles": row["secondary_repeat"],
            "allele_distribution": row["candidate_distribution"],
            "status": statuses[str(row["status"])],
            "evidence": (
                f"{row['molecule_support']} molecule(s) support the product; "
                f"{row['direct_product_support']} complete product read(s)"
                + (f"; {row['estimation_reason']}" if row.get("estimation_reason") else "")
            ),
        })
    return output
