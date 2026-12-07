"""FASTQ repeat counts sized exactly like an assembly.

Each locus gets one primer-to-primer product rebuilt from the reads: a
consensus of complete products (long reads, or short reads spanning the
product), or else a short-read local assembly. That product then goes
through the assembly caller's Sassy PCR, MLVA_finder product-size formula
and rounding, so FASTQ and an assembly of the same sample share one rule.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass


@dataclass(frozen=True)
class InferenceThresholds:
    minimum_molecules: int = 3
    maximum_candidates: int = 2048
    maximum_refinement_reads: int = 100
    maximum_sequence_length: int = 10000
    maximum_alignment_cells: int = 2000000

    def __post_init__(self):
        for name in ("minimum_molecules", "maximum_candidates", "maximum_refinement_reads",
                     "maximum_sequence_length", "maximum_alignment_cells"):
            if getattr(self, name) < 1:
                raise ValueError(f"{name} must be positive")


CONFIDENCE_FIELDS = ["predicted_repeat_count", "repeat_interval_low", "repeat_interval_high",
                     "call_rejection_reason", "genotype_status", "independent_support", "confidence_reason"]
ESTIMATION_FIELDS = ["estimation_method", "estimation_reason", "estimate_support"]
COMMON_LOCUS_CALL_FIELDS = [
    "sample", "locus", "repeat_count", "repeat_count_raw", "product_size_bp", "status", "confidence",
    "best_probability", "molecule_support", "presence_support",
    "direct_product_support", "full_span_support", "junction_support",
    "left_anchor_support", "right_anchor_support", "both_anchor_support",
    "candidate_distribution", "technology", "inference_method",
    "dominant_repeat", "secondary_repeat", "dominant_fraction", "secondary_fraction",
] + ESTIMATION_FIELDS + CONFIDENCE_FIELDS


def _measured_value(rows):
    """One molecule's measured allele; a molecule disagreeing with itself has none."""
    if any("ambiguous_locus" in row.quality_flags for row in rows):
        return None
    measured = [row for row in rows if row.measured_repeat_count is not None]
    # A complete product sets the assembly scale for that molecule.
    selected = [row for row in measured if row.direct_product_measurement] or measured
    values = {row.measured_repeat_count for row in selected}
    return next(iter(values)) if len(values) == 1 else None


def _complete_product(rows):
    products = {row.metadata["product_sequence"] for row in rows
                if row.direct_product_measurement and row.metadata.get("product_sequence")}
    return next(iter(products)) if len(products) == 1 else None


def product_calls(evidence, loci, sample_id, technology, *, assembled=None, assembly_reasons=None,
                  minimum_molecules=3, round_tolerance=0.25, max_primer_mismatches=2, limits=None):
    """Call every locus from one rebuilt product, using the assembly caller.

    The product is the first of these with ``minimum_molecules`` support:
    a consensus of complete products; the short-read local assembly
    (``assembled`` maps locus IDs to ``(sequence, molecule IDs)``); a
    consensus of mapped locus windows, which corrects read errors in the
    primers the way an assembly's consensus would. Failing all three, the
    complete-product consensus is reported as a low-coverage prediction.
    Returns ``(calls, molecule_calls, products)``; ``products`` maps locus IDs
    to the called product sequence.
    """
    from .mapped_reconstruction import call_query_products

    limits = limits or InferenceThresholds()
    assembled, assembly_reasons = assembled or {}, assembly_reasons or {}
    grouped = defaultdict(lambda: defaultdict(list))
    for row in evidence:
        grouped[row.locus_id][row.molecule_id].append(row)

    calls, molecule_calls, pending = [], {}, {}
    for locus in loci:
        molecules = grouped[locus.locus_id]
        measured = {}
        for molecule, rows in molecules.items():
            value = _measured_value(rows)
            if value is not None:
                measured[molecule] = value
                if not all(row.evidence_tier == "microassembly" for row in rows):
                    molecule_calls[(locus.locus_id, molecule)] = value
        complete = {molecule: product for molecule, rows in molecules.items()
                    if molecule in measured and (product := _complete_product(rows))}
        counts = Counter(measured[molecule] for molecule in complete)
        ranked = sorted(counts.items(), key=lambda item: (-item[1], float(item[0])))
        support, sequence, method = set(), "", ""
        if ranked:
            # Sequencing errors scatter one allele across neighbours; a real
            # second allele is further away and stays out of the consensus.
            modal = float(ranked[0][0])
            support = {molecule for molecule in complete if abs(float(measured[molecule]) - modal) <= 1}
            sequence = _consensus(complete, support, molecules, limits)
            method = "complete_product_consensus"
        if len(support) < minimum_molecules and locus.locus_id in assembled:
            sequence, support = assembled[locus.locus_id]
            method = "local_assembly"
        elif len(support) < minimum_molecules:
            windows = {molecule: window for molecule, rows in molecules.items()
                       if (window := _locus_window(rows))}
            lengths = Counter(len(window) for window in windows.values())
            if lengths:
                modal = min(lengths, key=lambda length: (-lengths[length], length))
                unit = locus.repeat_unit_length_bp or len(locus.repeat_motif) or 1
                near = {molecule for molecule, window in windows.items() if abs(len(window) - modal) <= unit}
                if len(near) >= minimum_molecules:
                    sequence, support = _consensus(windows, near, molecules, limits), near
                    method = "mapped_window_consensus"
        if sequence:
            pending[locus.locus_id] = (locus, sequence)
        total = sum(counts.values())
        presence = set(molecules)
        calls.append({
            "sample": sample_id, "locus": locus.locus_id, "technology": technology,
            "repeat_count": "", "repeat_count_raw": "", "product_size_bp": "",
            "status": "detected_unresolved" if presence else "not_found",
            "confidence": "unresolved", "best_probability": "",
            "molecule_support": len(support), "presence_support": len(presence),
            "independent_support": len(support),
            "direct_product_support": len(complete),
            "full_span_support": len({m for m, rows in molecules.items() if any(r.full_repeat_span for r in rows)}),
            "junction_support": len({m for m, rows in molecules.items()
                                     if any(r.left_boundary_span or r.right_boundary_span for r in rows)}),
            "candidate_distribution": ";".join(f"{allele}:{count / total:.8f}" for allele, count in ranked),
            "dominant_repeat": ranked[0][0] if ranked else "",
            "secondary_repeat": ranked[1][0] if len(ranked) > 1 else "",
            "dominant_fraction": round(ranked[0][1] / total, 8) if ranked else "",
            "secondary_fraction": round(ranked[1][1] / total, 8) if len(ranked) > 1 else "",
            "inference_method": method, "estimation_method": method,
            "estimation_reason": (
                "" if sequence else "No reads at this locus." if not presence
                else "No complete product" + (f"; local assembly: {assembly_reasons[locus.locus_id].replace('_', ' ')}"
                                              if locus.locus_id in assembly_reasons else "") + "."),
            "estimate_support": len(support),
        })

    products = {}
    pcr = call_query_products(list(pending.values()), sample_id, round_tolerance, max_primer_mismatches)
    by_locus = {locus.locus_id: locus for locus in loci}
    for call in calls:
        if call["locus"] not in pcr:
            continue
        assembly_call, product = pcr[call["locus"]]
        if assembly_call["status"] != "PASS":
            _measure_out_of_range(call, by_locus[call["locus"]], pending[call["locus"]][1],
                                  round_tolerance, max_primer_mismatches)
            continue
        products[call["locus"]] = product
        allele = assembly_call["repeat_count"]
        accepted = call["molecule_support"] >= minimum_molecules
        call.update(predicted_repeat_count=allele, repeat_count=allele,
                    repeat_count_raw=assembly_call["repeat_count_raw"],
                    product_size_bp=assembly_call["product_size_bp"],
                    best_probability=call["dominant_fraction"] if call["dominant_fraction"] != "" else 1.0)
        if accepted:
            call.update(status="called", confidence="high")
        else:
            call.update(status="low_coverage", confidence="low",
                        estimation_reason=f"Product rebuilt from {call['molecule_support']} molecule(s); "
                                          f"{minimum_molecules} required for a confident call.")
    return calls, molecule_calls, products


def _measure_out_of_range(call, locus, sequence, round_tolerance, max_primer_mismatches):
    """Size a rebuilt product the assembly PCR search rejects for its length."""
    from .locus_measurement import measure_locus_product

    measurement = measure_locus_product(sequence, locus, round_tolerance=round_tolerance,
                                        max_primer_mismatches=max_primer_mismatches)
    if measurement.status != "FULL_PRODUCT" or measurement.called_allele is None:
        call["estimation_reason"] = "Rebuilt product has no primer pair inside assembly product bounds."
        return
    call.update(status="out_of_range", confidence="moderate",
                repeat_count=measurement.called_allele, predicted_repeat_count=measurement.called_allele,
                repeat_count_raw=measurement.raw_repeat_count, product_size_bp=len(measurement.product_sequence),
                best_probability=1.0,
                estimation_reason=("Rebuilt product is outside the panel's assembly PCR size bounds; "
                                   "sized directly from its primers."))


def apply_length_estimates(calls, loci, geometries, estimates, library, round_tolerance=0.25):
    """Fill unresolved short-read loci from the read-pair length model.

    The most likely count is always reported. Confidence is ``moderate`` when
    the whole 95% interval rounds to that one allele and ``low`` otherwise;
    when the data bound only the lower end, the count is that lower bound.
    """
    from .calling import assembly_equivalent_product_allele

    by_locus = {locus.locus_id: locus for locus in loci}
    for call in calls:
        estimate = estimates.get(call["locus"])
        if estimate is None or call["status"] != "detected_unresolved":
            continue
        locus, geometry = by_locus[call["locus"]], geometries[call["locus"]]

        def allele(length):
            return assembly_equivalent_product_allele(
                locus, geometry.left_length + length + geometry.right_length, round_tolerance)

        raw, best = allele(estimate.best_bp)
        low = allele(estimate.low_bp)[1]
        high = allele(estimate.high_bp)[1] if estimate.high_bp is not None else ""
        if best is None or low is None:
            continue
        single = high != "" and low == high == best
        support = estimate.support
        informative = sum(support.get(kind, 0) for kind in (
            "spanning", "repeat", "repeat_flank", "flank_repeat", "other", "enclosing"))
        note = ("" if single else " Only a lower bound: the reads do not limit the upper end."
                if high == "" else " The 95% interval spans more than one allele.")
        call.update(
            status="estimated", confidence="moderate" if single else "low",
            predicted_repeat_count=best, repeat_interval_low=low, repeat_interval_high=high,
            repeat_count=best, repeat_count_raw=raw,
            inference_method="read_pair_length_model", estimation_method="read_pair_length_model",
            estimate_support=informative, independent_support=informative,
            estimation_reason=(
                f"{support.get('spanning', 0)} flank-spanning pairs, {support.get('repeat', 0)} pure-repeat mates, "
                f"{support.get('repeat_pairs') or 0} pure-repeat pairs{support.get('pair_note', '')}; "
                f"fragments {library[0]:.0f} +/- {library[1]:.0f} bp; "
                f"95% interval {low}-{high if high != '' else 'unbounded'}.{note}"))


def apply_candidate_estimates(calls, loci, candidates, scorers, geometries, sample_id, round_tolerance=0.25,
                              max_primer_mismatches=2):
    """Call unresolved short-read loci from candidate paths through the locus graph.

    ``candidates`` maps locus IDs to ``(paths, read_scores, k, paired)``:
    paths from ``candidate_paths``, their ``path_log_likelihoods``, the graph
    word size, and whether fragment lengths were scored. ``scorers`` adds the
    depth evidence for each path's tract length (``depth_log_likelihood``).
    Each allele takes its best path's score, which gives a posterior over
    alleles; the best path of the best allele is sized by the assembly caller.

    The scores assume one genome; ``apply_mixture_estimates`` handles samples
    that may hold several strains.
    """
    import numpy as np

    from .calling import assembly_equivalent_product_allele
    from .mapped_reconstruction import call_query_products

    by_locus = {locus.locus_id: locus for locus in loci}
    chosen = {}
    for call in calls:
        paths, read_scores, k, paired = candidates.get(call["locus"]) or ((), (), 0, False)
        if call["status"] != "detected_unresolved" or not paths:
            continue
        locus = by_locus[call["locus"]]
        scores = np.asarray(read_scores, dtype=float)
        scorer, geometry = scorers.get(call["locus"]), geometries.get(call["locus"])
        if scorer is not None and geometry is not None:
            tracts = np.array([len(path) - geometry.left_length - geometry.right_length for path in paths])
            scores = scores + scorer(np.maximum(tracts, 0))
        best_by_allele = {}
        for index, path in enumerate(paths):
            allele = assembly_equivalent_product_allele(locus, len(path), round_tolerance)[1]
            if allele is not None and (allele not in best_by_allele or scores[index] > scores[best_by_allele[allele]]):
                best_by_allele[allele] = index
        if not best_by_allele:
            continue
        peak = max(scores[index] for index in best_by_allele.values())
        weights = {allele: float(np.exp(scores[index] - peak)) for allele, index in best_by_allele.items()}
        total = sum(weights.values())
        ranked = sorted(weights, key=lambda allele: (-weights[allele], float(allele)))
        probability = weights[ranked[0]] / total
        if not paired and probability < 0.9:
            continue  # Read content alone cannot count turns of a cycle.
        credible, mass = [], 0.0
        for allele in ranked:
            credible.append(float(allele))
            mass += weights[allele] / total
            if mass >= 0.95:
                break
        chosen[call["locus"]] = (call, paths[best_by_allele[ranked[0]]], ranked, weights, total, credible, k,
                                 len(paths), paired)
    if not chosen:
        return
    pcr = call_query_products([(by_locus[name], item[1]) for name, item in chosen.items()], sample_id,
                              round_tolerance, max_primer_mismatches)
    for name, (call, path, ranked, weights, total, credible, k, count, scored) in chosen.items():
        allele, raw, size = ranked[0], ranked[0], len(path)
        assembly_call = pcr.get(name, ({}, ""))[0]
        if assembly_call.get("status") == "PASS":
            allele, raw, size = (assembly_call["repeat_count"], assembly_call["repeat_count_raw"],
                                 assembly_call["product_size_bp"])
        probability = weights[ranked[0]] / total
        call.update(
            status="estimated",
            confidence="high" if probability >= 0.99 else "moderate" if probability >= 0.9 else "low",
            repeat_count=allele, predicted_repeat_count=allele, repeat_count_raw=raw, product_size_bp=size,
            best_probability=round(probability, 6),
            secondary_repeat=ranked[1] if len(ranked) > 1 else "",
            secondary_fraction=round(weights[ranked[1]] / total, 6) if len(ranked) > 1 else "",
            candidate_distribution=";".join(f"{item}:{weights[item] / total:.8f}" for item in ranked[:10]),
            repeat_interval_low=_number(min(credible)), repeat_interval_high=_number(max(credible)),
            inference_method="graph_path_likelihood", estimation_method="graph_path_likelihood",
            estimate_support=call["presence_support"],
            estimation_reason=(
                f"No single product path; {count} candidate path(s) through the k={k} locus graph give "
                f"{len(ranked)} allele(s). Scored by read content"
                + (", fragment lengths and repeat depth" if scored else " only")
                + f": posterior {probability:.3f}."))


def apply_mixture_estimates(calls, loci, candidates, sample_id, round_tolerance=0.25, max_primer_mismatches=2,
                            minimum_share=0.05):
    """Call short-read loci in a sample that may hold several strains.

    ``candidates`` maps locus IDs to ``(paths, scores, stride, k, charges,
    paired)``: paths from ``candidate_paths``, their ``fragment_log_likelihoods``,
    the graph word size, each path's exposure charge (``fit_shares``) and
    whether fragment lengths were scored. ``fit_mixture`` picks the fewest
    paths that explain the fragments and their shares of genome copies.

    An unresolved locus takes the allele with the largest share as its count
    and reports the others as secondary alleles; confidence compares the fit
    with the best one whose major allele differs. A locus already called from
    a product keeps its count and only gains the secondary alleles, and only
    when the mixture's major allele is that same count.
    """
    import math

    from .calling import assembly_equivalent_product_allele
    from .mapped_reconstruction import call_query_products
    from .short_read_fragments import fit_mixture, fit_shares

    by_locus = {locus.locus_id: locus for locus in loci}
    chosen = {}
    for call in calls:
        paths, scores, stride, k, charges, paired = candidates.get(call["locus"]) or ((), (), 1, 0, (), False)
        if call["status"] not in {"detected_unresolved", "called"} or not len(paths) or not len(scores):
            continue
        locus = by_locus[call["locus"]]
        alleles = [assembly_equivalent_product_allele(locus, len(path), round_tolerance)[1] for path in paths]
        components, shares, fitted, gains = fit_mixture(scores, charges, stride)
        by_allele = defaultdict(float)
        for index, share in zip(components, shares):
            if alleles[index] is not None:
                by_allele[alleles[index]] += share
        by_allele = {allele: share for allele, share in by_allele.items() if share >= minimum_share}
        if not by_allele:
            continue
        total = sum(by_allele.values())
        shares_by_allele = {allele: share / total for allele, share in by_allele.items()}
        ranked = sorted(shares_by_allele, key=lambda allele: (-shares_by_allele[allele], float(allele)))
        major = ranked[0]
        # Alleles that would serve as the second strain almost as well as the one chosen.
        plausible = ""
        if len(ranked) > 1 and gains is not None:
            near = [float(alleles[index]) for index in range(len(paths)) if alleles[index] not in (None, major)
                    and gains[index] >= gains[components[1]] - 3]
            if near and min(near) != max(near):
                plausible = f"{_number(min(near))}-{_number(max(near))}"
        summary = (("Mixture of " + ", ".join(f"{item} ({shares_by_allele[item]:.0%})" for item in ranked)
                    + (f"; the second allele could be {plausible}" if plausible else ""))
                   if len(ranked) > 1 else f"One allele explains the reads ({major})")
        mixed = dict(
            dominant_repeat=major, dominant_fraction=round(shares_by_allele[major], 6),
            secondary_repeat=ranked[1] if len(ranked) > 1 else "",
            secondary_fraction=round(shares_by_allele[ranked[1]], 6) if len(ranked) > 1 else "",
            candidate_distribution=";".join(f"{item}:{shares_by_allele[item]:.8f}" for item in ranked),
            mixture_status="MIXED" if len(ranked) > 1 else "SINGLE")
        if call["status"] == "called":
            if len(ranked) > 1 and float(major) == float(call["repeat_count"]):
                call.update(mixed, estimation_reason=f"{summary} (candidate paths, k={k}).")
            continue
        # Best fit whose largest share is another allele: swap the major paths for one rival.
        kept = [index for index in components if alleles[index] != major]
        order = (scores.sum(axis=0) * stride + charges).argsort()[::-1]
        rivals = [int(index) for index in order if alleles[index] not in (None, major)][:20]
        alternative = max((fit_shares(scores, charges, [rival] + [index for index in kept if index != rival],
                                      stride)[1] for rival in rivals), default=-math.inf)
        probability = 1 / (1 + math.exp(min(700, alternative - fitted)))
        if not paired and probability < 0.9:
            continue  # Read content alone cannot count turns of a cycle.
        path = paths[max((index for index in components if alleles[index] == major),
                         key=lambda index: shares[components.index(index)])]
        chosen[call["locus"]] = (call, path, major, mixed, summary, probability, k, len(paths), paired)
    if not chosen:
        return
    pcr = call_query_products([(by_locus[name], item[1]) for name, item in chosen.items()], sample_id,
                              round_tolerance, max_primer_mismatches)
    for name, (call, path, major, mixed, summary, probability, k, count, paired) in chosen.items():
        allele, raw, size = major, major, len(path)
        assembly_call = pcr.get(name, ({}, ""))[0]
        if assembly_call.get("status") == "PASS":
            allele, raw, size = (assembly_call["repeat_count"], assembly_call["repeat_count_raw"],
                                 assembly_call["product_size_bp"])
        call.update(
            mixed, status="estimated",
            confidence="high" if probability >= 0.99 else "moderate" if probability >= 0.9 else "low",
            repeat_count=allele, predicted_repeat_count=allele, repeat_count_raw=raw, product_size_bp=size,
            best_probability=round(probability, 6),
            inference_method="graph_path_mixture", estimation_method="graph_path_mixture",
            estimate_support=call["presence_support"],
            estimation_reason=(
                f"No single product path; {count} candidate path(s) through the k={k} locus graph. {summary}; "
                "scored by read content" + (" and fragment lengths" if paired else " only")
                + f". Major allele posterior {probability:.3f}."))


def apply_landmark_estimates(calls, rows, direct_only=False):
    """Fill unresolved loci from landmark distances; return tract lower bounds.

    A read spanning both flank landmarks measures the tract directly; a chain
    of overlapping reads or a fragment-length range measures it indirectly.
    Landmark evidence also counts as presence for a locus with no mapped reads.
    """
    def value(row, field):
        return "" if row.get(field) in ("", None) else row[field]

    lower_bounds = {}
    by_locus = {row["locus_id"]: row for row in rows}
    for call in calls:
        row = by_locus.get(call["locus"])
        if row is None or call["status"] not in {"detected_unresolved", "not_found"}:
            continue
        if str(row["status"]).startswith("conflicting"):
            if call["status"] == "not_found":
                call.update(status="detected_unresolved", estimation_reason="Landmark reads conflict.")
            continue
        sources = (("calibrated_direct_repeat_count", "moderate", "landmark_direct_span",
                    f"{row.get('direct_molecules', 0)} read(s) span both flank landmarks"),
                   ("calibrated_conditional_repeat_count", "low", "landmark_chain",
                    "overlapping reads chain the flank landmarks"),
                   ("calibrated_fragment_range_count", "low", "landmark_fragment_range",
                    "opposite-flank read pairs bound the fragment length"))
        for field, confidence, method, reason in sources[:1] if direct_only else sources:
            count = value(row, field)
            if count != "":
                call.update(status="estimated", confidence=confidence, repeat_count=count,
                            predicted_repeat_count=count, repeat_count_raw=count,
                            inference_method=method, estimation_method=method,
                            estimate_support=row.get("direct_molecules") or "",
                            estimation_reason=f"No product could be rebuilt; {reason}.")
                break
        else:
            if not direct_only and value(row, "calibrated_repeat_lower_bound") != "":
                lower_bounds[call["locus"]] = float(row["calibrated_repeat_lower_bound"])
                if call["status"] == "not_found":
                    call["status"] = "detected_unresolved"
    return lower_bounds


def _number(value):
    return int(value) if float(value).is_integer() else value


def apply_mapping_estimates(calls, loci, alignments, contexts, technology="illumina", lower_bounds=None,
                            round_tolerance=0.25):
    """Last resort for loci with reads but no product and no length model.

    Each read's best alignment score to each known allele context is a log
    likelihood (minimap2 scores ~ 2 per match; mismatches and gaps cost more),
    so summing per allele over the locus's reads gives an allele likelihood.
    The number of reference observations of an allele is its prior. Reads that
    never touch the repeat tie every allele, leaving the prior to decide; an
    even tie goes to the allele nearest the panel's nominal count. Alleles
    below a measured tract lower bound are excluded; if none is left, the
    lower bound itself is reported.
    """
    from .calling import legacy_round_repeat_count

    import math

    nominal = {locus.locus_id: locus.nominal_repeat_units for locus in loci}
    prior = defaultdict(Counter)
    for context in contexts:
        if context.repeat_count is not None:
            prior[context.locus_id][context.repeat_count] += max(1, context.provenance_count)
    unresolved = {call["locus"] for call in calls if call["status"] == "detected_unresolved"}
    scores = defaultdict(lambda: defaultdict(dict))  # locus -> (molecule, mate) -> allele -> score
    for row in alignments:
        if row.locus_id in unresolved and row.repeat_count is not None:
            read = scores[row.locus_id][(row.molecule_id, row.mate)]
            read[row.repeat_count] = max(read.get(row.repeat_count, -math.inf), row.alignment_score)
    # Natural-log scale: minimap2 short-read scoring is ~2 per matched base, and
    # a read's score differences are mostly indel penalties of a few units.
    scale = 0.5 if technology == "illumina" else 0.1
    for call in calls:
        if call["status"] != "detected_unresolved":
            continue
        reads = scores.get(call["locus"], {})
        bound = (lower_bounds or {}).get(call["locus"])
        alleles = Counter({allele: count for allele, count in prior.get(call["locus"], {}).items()
                           if bound is None or float(allele) >= bound - 0.5})
        if not alleles:
            if bound is not None:
                count = legacy_round_repeat_count(bound, round_tolerance)
                call.update(status="estimated", confidence="low", repeat_count=count, predicted_repeat_count=count,
                            repeat_count_raw=round(bound, 6), repeat_interval_low=count, repeat_interval_high="",
                            inference_method="landmark_lower_bound", estimation_method="landmark_lower_bound",
                            estimation_reason=("No product could be rebuilt; reads show the tract is at least "
                                               f"{count} units and no known allele is that long."))
            continue
        total = sum(alleles.values())
        log_posterior = {}
        for allele, count in alleles.items():
            value = math.log(count / total)
            for read in reads.values():
                floor = min(read.values()) - 10  # The read did not align to this allele.
                value += scale * (read.get(allele, floor) - max(read.values()))
            log_posterior[allele] = value
        peak = max(log_posterior.values())
        weights = {allele: math.exp(value - peak) for allele, value in log_posterior.items()}
        norm = sum(weights.values())
        centre = float(nominal[call["locus"]] or 0)
        ranked = sorted(weights, key=lambda allele: (-round(weights[allele], 9), abs(float(allele) - centre),
                                                      float(allele)))
        best, probability = ranked[0], weights[ranked[0]] / norm
        plausible = [float(allele) for allele, value in log_posterior.items() if value >= peak - 1.92]
        call.update(
            repeat_interval_low=_number(min(plausible)), repeat_interval_high=_number(max(plausible)),
            status="estimated", confidence="low", repeat_count=best, predicted_repeat_count=best,
            repeat_count_raw=best, best_probability=round(probability, 6),
            secondary_repeat=ranked[1] if len(ranked) > 1 else "",
            secondary_fraction=round(weights[ranked[1]] / norm, 6) if len(ranked) > 1 else "",
            candidate_distribution=";".join(f"{allele}:{weights[allele] / norm:.8f}" for allele in ranked[:10]),
            inference_method="reference_allele_likelihood", estimation_method="reference_allele_likelihood",
            estimate_support=len(reads),
            estimation_reason=(
                f"No product could be rebuilt; best of {len(alleles)} known allele(s) by read alignment "
                f"likelihood x reference frequency over {len(reads)} read(s) (posterior {probability:.2f}; "
                f"plausible {_number(min(plausible))}-{_number(max(plausible))}). "
                "Only alleles present in the reference contexts can be reported."))


def _locus_window(rows):
    windows = {row.metadata["locus_sequence"] for row in rows
               if row.metadata.get("locus_sequence") and "ambiguous_locus" not in row.quality_flags}
    return next(iter(windows)) if len(windows) == 1 else None


def _consensus(sequences, support, molecules, limits):
    # POA is order-sensitive: highest-quality reads first, then by name.
    selected = sorted(support, key=lambda name: (-_mean_quality(molecules[name]), name))
    return sequence_consensus((sequences[name] for name in selected), limits)


def _mean_quality(rows):
    quality = next((row.metadata.get("product_quality") or row.metadata.get("locus_quality")
                    for row in rows if row.metadata.get("product_quality") or row.metadata.get("locus_quality")), "")
    if not quality:
        return 0.0
    return sum(map(ord, quality) if isinstance(quality, str) else quality) / len(quality)


def sequence_consensus(sequences, limits=None) -> str:
    """Correct observed, consistently oriented sequences with the native POA."""
    from itertools import islice

    import spoars

    limits = limits or InferenceThresholds()
    sequences = list(islice(sequences, limits.maximum_refinement_reads))
    if not sequences:
        return ""
    if len(set(sequences)) == 1:
        return sequences[0].upper()
    longest = max(map(len, sequences))
    if longest > limits.maximum_sequence_length:
        return ""
    # Callers pass the best reads first: keep as many as the alignment budget
    # allows. Native POA fills ~250M cells per second, so 50 budgets is <0.5 s.
    kept, bases = [], 0
    for sequence in sequences:
        if longest * (bases + len(sequence)) > 50 * limits.maximum_alignment_cells:
            break
        kept.append(sequence)
        bases += len(sequence)
    if not kept:
        return ""
    sequences = kept
    graph = spoars.Poa(alignment_type="global", scoring=spoars.Scoring.default())
    # POA is order-sensitive: callers pass highest-quality reads first.
    for sequence in sequences:
        graph.add(sequence.upper())
    return str(graph.consensus()).upper()
