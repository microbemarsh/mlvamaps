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
    for call in calls:
        if call["locus"] not in pcr:
            continue
        assembly_call, product = pcr[call["locus"]]
        if assembly_call["status"] != "PASS":
            call["estimation_reason"] = "Rebuilt product has no primer pair inside assembly product bounds."
            continue
        products[call["locus"]] = product
        allele = assembly_call["repeat_count"]
        accepted = call["molecule_support"] >= minimum_molecules
        call.update(predicted_repeat_count=allele, repeat_count_raw=assembly_call["repeat_count_raw"],
                    product_size_bp=assembly_call["product_size_bp"],
                    best_probability=call["dominant_fraction"] if call["dominant_fraction"] != "" else 1.0)
        if accepted:
            call.update(repeat_count=allele, status="called", confidence="high")
        else:
            call.update(status="low_coverage", confidence="low",
                        call_rejection_reason=f"{call['molecule_support']} supporting molecule(s); "
                                              f"{minimum_molecules} required.")
    return calls, molecule_calls, products


def apply_length_estimates(calls, loci, geometries, estimates, library, round_tolerance=0.25):
    """Fill unresolved short-read loci from the read-pair length model.

    The count is kept only when the whole 95% interval rounds to one allele;
    otherwise the estimate and interval are reported without a count.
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
        if high == "":
            raw, best = "", ""  # Only a lower bound: the likelihood is flat above it.
        support = estimate.support
        informative = sum(support.get(kind, 0) for kind in (
            "spanning", "repeat", "repeat_flank", "flank_repeat", "other", "enclosing"))
        call.update(
            status="estimated", confidence="moderate" if single else "unresolved",
            predicted_repeat_count=best, repeat_interval_low=low, repeat_interval_high=high,
            repeat_count=best if single else "", repeat_count_raw=raw if single else "",
            inference_method="read_pair_length_model", estimation_method="read_pair_length_model",
            estimate_support=informative, independent_support=informative,
            estimation_reason=(
                f"{support.get('spanning', 0)} flank-spanning pairs, {support.get('repeat', 0)} pure-repeat mates, "
                f"{support.get('repeat_pairs') or 0} pure-repeat pairs; fragments {library[0]:.0f} +/- {library[1]:.0f} bp; "
                f"95% interval {low}-{high if high != '' else 'unbounded'}."),
            call_rejection_reason="" if single else "The 95% interval spans more than one allele.")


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
    if longest > limits.maximum_sequence_length or longest * sum(map(len, sequences)) > limits.maximum_alignment_cells:
        return ""
    graph = spoars.Poa(alignment_type="global", scoring=spoars.Scoring.default())
    # POA is order-sensitive: callers pass highest-quality reads first.
    for sequence in sequences:
        graph.add(sequence.upper())
    return str(graph.consensus()).upper()
