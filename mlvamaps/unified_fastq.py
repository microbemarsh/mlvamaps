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
    single_genome: bool = True,
) -> tuple[list[dict[str, object]], list[CandidateEvidence], dict[tuple[str, str], int | float], dict[str, Path]]:
    """Map observed loci, measure molecules, and optionally retain mappings for typing.

    ``reference_alignments`` is filled in place with the recruited molecules'
    alignments, so classification reuses this mapping without mapping FASTQ twice.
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
    from .mapped_reconstruction import recruit_mapping_fragments

    ambiguous_assignments, shared_pools = {}, {}
    if technology == "illumina":
        recruited_fragments = recruit_mapping_fragments(
            alignments, contexts, recruited_fragments, unmapped_mates,
            ambiguous_assignments=ambiguous_assignments, shared_pools=shared_pools,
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
                                         allow_multi_locus=True, shared_pools=shared_pools)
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
    if database_path and reference_alignments is not None:
        # Classification scores the molecules recruited to each locus; reads that
        # merely share a seed with a locus are not evidence about its references.
        reference_alignments.extend(inference_alignments)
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

    def local_assemblies(evidence, pools, mapped, target_loci):
        # Short reads rarely span a whole product, so rebuild it from the
        # locus's recruited fragments as an assembler would.
        assembled, reasons = {}, {}
        if technology != "illumina" or short_no_assembly:
            return assembled, reasons
        from .short_read_fragments import assemble_fragments

        complete = defaultdict(set)
        for row in evidence:
            if row.direct_product_measurement and row.metadata.get("product_sequence"):
                complete[row.locus_id].add(row.molecule_id)
        mapped_by_locus = defaultdict(list)
        for row in mapped:
            mapped_by_locus[row.locus_id].append(row)
        for locus in target_loci:
            pool = pools.get(locus.locus_id, {})
            if not pool or len(complete[locus.locus_id]) >= minimum_molecules:
                continue
            sequence, support, reason = assemble_fragments(
                pool, [context for context in contexts if context.locus_id == locus.locus_id],
                minimum_molecules, mapped_by_locus[locus.locus_id])
            if sequence:
                assembled[locus.locus_id] = (sequence, support)
            else:
                reasons[locus.locus_id] = reason
        return assembled, reasons

    def call_products(evidence, target_loci, assembled, reasons):
        return product_calls(
            evidence, target_loci, sample_id, technology, assembled=assembled, assembly_reasons=reasons,
            minimum_molecules=minimum_molecules, round_tolerance=round_tolerance,
            max_primer_mismatches=max_primer_mismatches, limits=thresholds)

    assembled, assembly_reasons = local_assemblies(evidence, recruited_fragments or {}, inference_alignments, loci)
    calls, molecule_calls, query_products = call_products(evidence, loci, assembled, assembly_reasons)
    # Loci with identical primers/flanks share reads that fit both equally.
    # When nothing else resolves such a locus, rebuild it from those reads:
    # the product is the same whichever copy they came from.
    by_locus = {locus.locus_id: locus for locus in loci}
    for index, call in enumerate(calls):
        pool = shared_pools.get(call["locus"])
        if call["status"] != "detected_unresolved" or not pool:
            continue
        locus = by_locus[call["locus"]]
        rows = [row for row in alignments if row.locus_id == locus.locus_id and row.molecule_id in pool]
        if technology == "illumina":
            shared_evidence = extract_short_read_evidence(
                rows, contexts, [locus], round_tolerance=round_tolerance,
                max_primer_mismatches=max_primer_mismatches, recruited_fragments={locus.locus_id: pool})
        else:
            shared_evidence = extract_long_read_evidence(
                rows, contexts, [locus], technology, round_tolerance=round_tolerance,
                limits=thresholds, max_primer_mismatches=max_primer_mismatches)
        shared_assembled, shared_reasons = local_assemblies(shared_evidence, {locus.locus_id: pool}, rows, [locus])
        retried, _molecule_calls, retried_products = call_products(shared_evidence, [locus], shared_assembled, shared_reasons)
        if retried[0]["repeat_count"] == "":
            continue
        partners = sorted({other for molecule in pool for other in ambiguous_assignments.get(molecule, ())}
                          - {locus.locus_id})
        retried[0].update(
            status="ambiguous", confidence="moderate" if retried[0]["status"] == "called" else "low",
            presence_support=call["presence_support"],
            estimation_reason=(f"Reads fit {', '.join(partners) or 'another locus'} equally well; "
                               f"the product rebuilt from them is reported for each. "
                               + str(retried[0].get("estimation_reason", ""))).strip())
        calls[index] = retried[0]
        query_products.update(retried_products)
    from .allele_inference import apply_landmark_estimates, apply_mapping_estimates
    landmark_table = []
    if landmarks is not None:
        from .landmark_call import landmark_rows
        landmark_table = landmark_rows(loci, contexts if database_path else [], landmarks, round_tolerance)
    # A read spanning both flank landmarks measures the tract directly.
    apply_landmark_estimates(calls, landmark_table, direct_only=True)
    unresolved = {call["locus"] for call in calls if call["status"] == "detected_unresolved"}
    recruited = recruited_fragments or {}
    pools = {locus_id: {**recruited.get(locus_id, {}),
                        **(shared_pools.get(locus_id, {}) if locus_id in unresolved else {})}
             for locus_id in set(recruited) | unresolved}
    estimates, library, scorers = {}, None, {}
    if geometries:
        from .repeat_length_model import estimate_repeat_lengths

        # Loci with a rebuilt product or a direct landmark span have a known
        # tract: they calibrate the library.
        known = {locus_id: len(query_products[locus_id]) - geometry.left_length - geometry.right_length
                 for locus_id, geometry in geometries.items()
                 if locus_id in query_products and any(call["locus"] == locus_id and call["status"] == "called"
                                                       for call in calls)}
        direct = {call["locus"] for call in calls if call["inference_method"] == "landmark_direct_span"}
        for row in landmark_table:
            geometry = geometries.get(row["locus_id"])
            if (row["locus_id"] in direct and geometry is not None
                    and row["reference_nonrepeat_bp"] != "" and row["direct_tract_bp"] is not None):
                known.setdefault(row["locus_id"], int(row["reference_nonrepeat_bp"]) + int(row["direct_tract_bp"])
                                 - geometry.left_length - geometry.right_length)
        estimates, library = estimate_repeat_lengths(
            geometries, pools, {name: length for name, length in known.items() if length >= 0},
            repeat_pairs, scorers)
    if technology == "illumina" and not short_no_assembly:
        # Where the locus graph forks or cycles, weigh every bounded path
        # through it instead of giving up on the product.
        from .allele_inference import apply_candidate_estimates, apply_mixture_estimates
        from .short_read_fragments import (RecruitedFragment, candidate_paths, fragment_log_likelihoods,
                                           path_log_likelihoods)

        candidates = {}
        for locus in loci:
            pool = pools.get(locus.locus_id)
            # A mixture is also looked for where a product was rebuilt: the
            # product is one strain's, and the others still need reporting.
            rebuilt = not single_genome and locus.locus_id in query_products
            if not pool or (locus.locus_id not in unresolved and not rebuilt):
                continue
            locus_contexts = [context for context in contexts if context.locus_id == locus.locus_id]
            geometry, estimate = geometries.get(locus.locus_id) if geometries else None, estimates.get(locus.locus_id)
            unit = locus.repeat_unit_length_bp or len(locus.repeat_motif) or 1
            if geometry is not None and estimate is not None:
                # Search one long fragment past the read-pair estimate: its
                # motif-based read classes run short on imperfect repeats.
                tract = max(estimate.high_bp or 0, estimate.best_bp, estimate.low_bp) + library[0] + 4 * library[1]
                bound = geometry.left_length + geometry.right_length + int(tract) + 3 * unit + 30
            elif rebuilt:
                bound = len(query_products[locus.locus_id]) + 3 * unit + int(
                    library[0] + 4 * library[1] if library is not None else 300)
            else:
                bound = max((len(context.sequence) for context in locus_contexts), default=0) + 300
            # Pairs lying inside the tract have no flank to recruit them, but
            # they join long tracts across the middle and measure their depth.
            interior = {name: RecruitedFragment(pair, False, False, False, "repeat_interior")
                        for name, pair in (repeat_pairs.interior.get(locus.locus_id, {}) if repeat_pairs else {}).items()
                        if name not in pool}
            pool = {**pool, **interior}
            walks, word_size = candidate_paths(
                pool, locus_contexts, [row for row in alignments if row.locus_id == locus.locus_id
                                       and row.molecule_id in pool],
                minimum_fragments=minimum_molecules, max_length=min(bound, 10000),
                # A second strain at a low share must survive as a branch, and
                # joins up only in the smaller graphs.
                minor_fraction=0.1 if single_genome else 0.05, every_size=not single_genome)
            if single_genome:
                candidates[locus.locus_id] = (walks, path_log_likelihoods(walks, pool, library), word_size,
                                              library is not None)
            elif walks:
                import numpy as np

                scores, stride = fragment_log_likelihoods(walks, pool, library)
                lengths = np.array([len(walk) for walk in walks], dtype=float)
                scorer = scorers.get(locus.locus_id)
                if scorer is not None and geometry is not None:
                    charges = scorer(np.maximum(lengths - geometry.left_length - geometry.right_length, 0), False)
                else:
                    # Without the sample's rate, use this locus's own fragments per base.
                    charges = -(scorers.get(None) or len(scores) * stride / (np.median(lengths) + 300)) * lengths
                candidates[locus.locus_id] = (walks, scores, stride, word_size, charges, library is not None)
        if single_genome:
            apply_candidate_estimates(calls, loci, candidates, scorers, geometries or {}, sample_id,
                                      round_tolerance, max_primer_mismatches)
        else:
            apply_mixture_estimates(calls, loci, candidates, sample_id, round_tolerance, max_primer_mismatches)
    if geometries:
        from .allele_inference import apply_length_estimates
        apply_length_estimates(calls, loci, geometries, estimates, library, round_tolerance)
    lower_bounds = apply_landmark_estimates(calls, landmark_table)
    apply_mapping_estimates(calls, loci, alignments, contexts, technology, lower_bounds, round_tolerance)
    fragment_paths = {}
    if landmarks is not None:
        from .landmark_call import write_landmark_distances
        fragment_paths["landmark_distances"] = write_landmark_distances(
            loci, contexts if database_path else [], landmarks, outdir, round_tolerance, landmark_table or None)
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
        "not_found": "NOT_FOUND",
        "estimated": "ESTIMATED",
        "out_of_range": "OUT_OF_RANGE",
        "ambiguous": "AMBIGUOUS",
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
            "status": statuses.get(str(row["status"]), str(row["status"]).upper()),
            "call_confidence": row["confidence"],
            "evidence": (
                f"{row['molecule_support']} molecule(s) support the product; "
                f"{row['direct_product_support']} complete product read(s)"
                + (f"; {row['estimation_reason']}" if row.get("estimation_reason") else "")
            ),
        })
    return output
