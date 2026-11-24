"""Reconcile measured landmark distances with FASTQ calls on the panel allele scale."""
from collections import defaultdict

from .calling import assembly_equivalent_product_allele, repeat_unit_length
from .io import write_tsv
from .landmark_distances import LandmarkAccumulator
from .locus_measurement import reference_nonrepeat_lengths


def call_landmarks(loci, contexts, minimum_molecules, *, read_end_spans=False, fragment_bounds=None):
    references = defaultdict(list)
    for context in contexts:
        if context.observed_or_synthetic == "observed" and context.source != "panel_synthetic":
            references[context.locus_id].append((context.reference_id.split(";")[0], context.sequence))
    return LandmarkAccumulator(loci, references, min_support=max(2, minimum_molecules),
                               read_end_spans=read_end_spans, fragment_bounds=fragment_bounds)


_CONFLICTS = {"conflicting_lower_bound", "conflicting_distances", "conflicting_mates",
              "inconsistent_cycle", "inconsistent_geometry", "overlapping_boundaries",
              "repeated_or_reversed_landmark"}


def _withhold(call, reason):
    call.update(repeat_count="", repeat_count_raw="", call_accepted=False, call_rejection_reason=reason,
                landmark_conflict=True, confidence="unresolved",
                status="mixed" if call["status"] == "mixed" else "ambiguous")


def _select_landmark(call, allele, raw, source, support):
    direct = source == "landmark_direct_span"
    finite = direct or source == "landmark_fragment_range"
    if direct:
        reason, rejection = "Replicated flank-to-flank read distances on the calibrated panel scale.", ""
    elif finite:
        reason = "Opposite-flank pairs admit one tract length under the supplied physical fragment limits."
        rejection = "Fragment limits are externally supplied. No direct spanning measurement."
    else:
        reason = "Connected distances assume one copy of each internal landmark."
        rejection = "Conditional landmark chain lacks a replicated direct span."
    # Existing likelihoods describe a different estimator. Retain them only
    # when the model actually fits the selected allele from measured molecules.
    if (not direct or call.get("predicted_repeat_count") != allele
            or call.get("estimate_source") not in {"joint_measurement_likelihood", "reconstructed_product"}):
        call.update(best_probability="", second_best_probability="", margin="", candidate_distribution="",
                    model_support="", data_evidence_confidence="", second_best_repeat_count="",
                    second_best_support="", log_likelihood_gap="", allele_fractions="",
                    probability_kind="unscored_landmark_measurement", dominant_fraction="")
    call.update(estimate_source=source, inference_method=source, estimation_method=source,
                prior_only=False, predicted_repeat_count=allele, predicted_repeat_count_raw=raw,
                best_candidate_repeat=allele, repeat_count=allele if direct else "",
                repeat_count_raw=raw if direct else "", call_accepted=direct,
                status="called" if direct else "detected_unresolved",
                confidence="measured" if direct else "unresolved",
                estimate_support=support, independent_support=support if direct else 0,
                upper_unbounded=not finite, finite_length_support=finite,
                repeat_interval_low=raw if finite else call.get("repeat_lower_bound", ""),
                repeat_interval_high=raw if finite else "", candidate_grid_low="", candidate_grid_high="",
                estimation_reason=reason, call_rejection_reason=rejection)
    if direct:
        call.update(dominant_repeat=allele, primary_molecule_support=support,
                    molecule_support=max(call["molecule_support"], support),
                    full_span_support=max(call["full_span_support"], support))


def apply_call_landmarks(calls, loci, contexts, accumulator, outdir, round_tolerance):
    rows = accumulator.rows(round_tolerance=round_tolerance)
    by_locus = {locus.locus_id: locus for locus in loci}
    targets = {row["locus_id"] for row in rows if row["direct_tract_bp"] is not None
               or row["conditional_tract_bp"] is not None or row["tract_lower_bound_bp"] is not None
               or row["fragment_range_status"] == "singleton"}
    lengths = reference_nonrepeat_lengths(
        [by_locus[name] for name in targets],
        [ctx for ctx in contexts if ctx.locus_id in targets and ctx.observed_or_synthetic == "observed"
         and ctx.source != "panel_synthetic"])
    by_call = {call["locus"]: call for call in calls}
    for row in rows:
        name = row["locus_id"]
        locus, call = by_locus[name], by_call[name]
        status = row["status"]
        direct = row["direct_tract_bp"] is not None
        bp = row["direct_tract_bp"] if direct else row["conditional_tract_bp"]
        lower = row["tract_lower_bound_bp"]
        raw = allele = lower_units = None
        fragment_raw = fragment_allele = None
        offsets = lengths.get(name, ())
        if len(offsets) == 1:
            if row["fragment_range_status"] == "singleton":
                fragment_raw, fragment_allele = assembly_equivalent_product_allele(
                    locus, offsets[0] + row["fragment_tract_low_bp"], round_tolerance)
            if bp is not None:
                raw, allele = assembly_equivalent_product_allele(locus, offsets[0] + bp, round_tolerance)
            if lower is not None:
                lower_units = assembly_equivalent_product_allele(locus, offsets[0] + lower, 0)[0]
                if (locus.expected_product_size_bp and locus.nominal_repeat_units
                        and offsets[0] + lower < locus.expected_product_size_bp - locus.nominal_repeat_units * repeat_unit_length(locus)):
                    lower_units = 0  # Minimum of the historical absolute-value calibration over this open interval.
        row.update(reference_nonrepeat_bp=offsets[0] if len(offsets) == 1 else "",
                   calibrated_fragment_range_count=fragment_allele,
                   calibrated_direct_repeat_count=allele if direct else "",
                   calibrated_conditional_repeat_count=allele if not direct else "",
                   calibrated_repeat_lower_bound=lower_units)
        call.update(landmark_status=status, landmark_direct_molecules=row["direct_molecules"],
                    landmark_conditional_repeat=row["calibrated_conditional_repeat_count"],
                    landmark_repeat_lower_bound=lower_units)
        call["presence_support"] = max(call["presence_support"], row["informative_molecules"])
        if lower_units is not None:
            call["repeat_lower_bound"] = max(float(call.get("repeat_lower_bound") or 0), lower_units)
        accepted = call.get("call_accepted")
        prior_raw = call.get("repeat_count_raw")
        if status in _CONFLICTS:
            _withhold(call, f"Landmark evidence conflicts ({status}).")
        elif accepted and lower_units is not None and prior_raw not in ("", None) and float(prior_raw) + 1e-6 < lower_units:
            _withhold(call, "Replicated landmark lower bound exceeds the selected length.")
        elif call["status"] == "mixed" or call.get("possible_secondary"):
            continue
        elif direct and allele is not None:
            disagreement = (accepted and call["repeat_count"] != allele
                or call.get("consensus_status") in {"disagrees", "resolved_ambiguity"}
                or call.get("estimate_source") == "conflicting_measurements"
                or any(other != allele and n >= row["min_molecules"]
                       for other, n in call.get("molecule_allele_counts", {}).items()))
            if disagreement:
                _withhold(call, "Direct landmark span and supported molecule or product sizes disagree.")
            elif (not call.get("computational_fallback")
                  and call.get("conflicting_bound_support", 0) < row["min_molecules"]):
                _select_landmark(call, allele, raw, "landmark_direct_span", row["direct_molecules"])
        elif not accepted and status == "conditional_chain" and allele is not None:
            _select_landmark(call, allele, raw, "landmark_conditional_chain", row["chain_min_edge_molecules"])
        elif (not accepted and fragment_allele is not None and status in {"disconnected", "lower_bound_only"}
              and not call.get("computational_fallback") and call.get("estimate_source") != "conflicting_measurements"
              and call.get("consensus_status") not in {"disagrees", "resolved_ambiguity"}
              and call.get("conflicting_bound_support", 0) < row["min_molecules"]
              and all(other == fragment_allele or n < row["min_molecules"]
                      for other, n in call.get("molecule_allele_counts", {}).items())
              and (call.get("repeat_lower_bound") in ("", None) or fragment_raw >= float(call["repeat_lower_bound"]))):
            _select_landmark(call, fragment_allele, fragment_raw, "landmark_fragment_range", row["opposite_flank_pairs"])
        elif not accepted and status == "lower_bound_only" and lower_units is not None:
            prediction = call.get("predicted_repeat_count_raw")
            if (not call.get("prior_only") and prediction not in (None, "")
                    and float(prediction) + 1e-6 >= lower_units):
                # Censoring can coexist with a calibrated insert-length or
                # partial-read diagnostic. It supplies no replacement point.
                if call.get("upper_unbounded"):
                    call["repeat_interval_low"] = call["repeat_lower_bound"]
                continue
            call.update(predicted_repeat_count="", predicted_repeat_count_raw="", best_candidate_repeat="",
                        candidate_distribution="", best_probability="", second_best_probability="",
                        margin="", second_best_support="", second_best_repeat_count="", model_support="",
                        data_evidence_confidence="", probability_kind="unscored_landmark_bound")
            call.update(status="detected_unresolved", prior_only=False, upper_unbounded=True,
                        estimate_source="landmark_lower_bound", estimation_method="landmark_lower_bound",
                        estimation_reason="Replicated terminal motif spans have no measured upper endpoint.",
                        estimate_support=row["lower_bound_molecules"], independent_support=row["lower_bound_molecules"],
                        repeat_interval_low=call["repeat_lower_bound"], repeat_interval_high="", finite_length_support=False,
                        call_rejection_reason="Partial landmark reads establish a lower bound only.")
    path = outdir / "landmark_distances.tsv"
    write_tsv(rows, path, list(rows[0]))
    return path
