"""Landmark distances on the panel allele scale.

A diagnostic table, and the fallback estimate for loci with no rebuilt product
and no read-pair length estimate.
"""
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


def landmark_rows(loci, contexts, accumulator, round_tolerance):
    rows = accumulator.rows(round_tolerance=round_tolerance)
    by_locus = {locus.locus_id: locus for locus in loci}
    targets = {row["locus_id"] for row in rows if row["direct_tract_bp"] is not None
               or row["conditional_tract_bp"] is not None or row["tract_lower_bound_bp"] is not None
               or row["fragment_range_status"] == "singleton"}
    lengths = reference_nonrepeat_lengths(
        [by_locus[name] for name in targets],
        [ctx for ctx in contexts if ctx.locus_id in targets and ctx.observed_or_synthetic == "observed"
         and ctx.source != "panel_synthetic"])
    for row in rows:
        locus = by_locus[row["locus_id"]]
        direct = row["direct_tract_bp"] is not None
        bp = row["direct_tract_bp"] if direct else row["conditional_tract_bp"]
        lower = row["tract_lower_bound_bp"]
        allele = lower_units = fragment_allele = None
        offsets = lengths.get(row["locus_id"], ())
        if len(offsets) == 1:
            if row["fragment_range_status"] == "singleton":
                fragment_allele = assembly_equivalent_product_allele(
                    locus, offsets[0] + row["fragment_tract_low_bp"], round_tolerance)[1]
            if bp is not None:
                allele = assembly_equivalent_product_allele(locus, offsets[0] + bp, round_tolerance)[1]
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
    return rows


def write_landmark_distances(loci, contexts, accumulator, outdir, round_tolerance, rows=None):
    if rows is None:
        rows = landmark_rows(loci, contexts, accumulator, round_tolerance)
    path = outdir / "landmark_distances.tsv"
    write_tsv(rows, path, list(rows[0]))
    return path
