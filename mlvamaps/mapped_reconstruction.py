"""Recruit mapping-supported molecules and retain observed query products."""

from collections import defaultdict
import re

from .models import ReadPair, ReadRecord
from .short_read_fragments import RecruitedFragment

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def query_interval_groups(rows, interval):
    """Keep overlapping query windows competitive and distant loci independent."""
    end, group = -1, []
    for row in sorted(rows, key=interval):
        start, stop = interval(row)
        if group and start >= end:
            yield group
            group = []
        group.append(row)
        end = max(end, stop)
    if group:
        yield group


def aligned_flanks(row, context):
    """Count aligned query bases outside the repeat; deletions are not anchors."""
    position = row.reference_start
    left = right = 0
    for size, operation in _CIGAR.findall(row.cigar):
        size = int(size)
        end = position + size
        if operation in "M=X":
            left += max(0, min(end, context.repeat_start) - position)
            right += max(0, end - max(position, context.repeat_end))
        if operation in "MDN=X":
            position = end
    return left, right


def recruitment_identity(row, context):
    """Do not penalize locus recruitment for an observed repeat-length change."""
    position, deletions, repeat_gaps = row.reference_start, 0, 0
    phase_padding = max(0, context.repeat_unit_length - 1)
    for size, operation in _CIGAR.findall(row.cigar):
        size = int(size)
        if operation == "I" and context.repeat_start - phase_padding <= position <= context.repeat_end + phase_padding:
            repeat_gaps += size
        if operation == "D":
            deletions += size
            repeat_gaps += max(0, min(position + size, context.repeat_end) - max(position, context.repeat_start))
        if operation in "MDN=X":
            position += size
    denominator = row.query_end - row.query_start + deletions
    return min(1.0, row.alignment_identity * denominator / max(1, denominator - repeat_gaps))


def recruit_mapping_fragments(alignments, contexts, fragments=None, unmapped_mates=None,
                              *, minimum_identity=.9, minimum_margin=10, ambiguous_assignments=None,
                              allow_multi_locus=False, shared_pools=None):
    """Resolve locus identity across references, retaining each molecule once.

    Reference alleles within one locus remain competitors. Repeat-only matches
    cannot recruit, and conflicting anchored mates cannot create a chimeric pool.
    Molecules tied between loci are left out of ``pools``; when ``shared_pools``
    is given they are kept there under every locus they tie.
    """
    pools = {locus: dict(pool) for locus, pool in (fragments or {}).items()}
    context_by_id = {context.candidate_id: context for context in contexts}
    grouped = defaultdict(list)
    for row in alignments:
        grouped[row.molecule_id].append(row)
    if allow_multi_locus:
        # A long genomic molecule can cover several loci. Only alignments that
        # overlap on the original query compete for the same locus assignment.
        def query_interval(row):
            start, end = row.query_offset + row.query_start, row.query_offset + row.query_end
            if row.reverse:
                length = getattr(row, "query_length", 0) or len(row.query_sequence)
                start, end = length - end, length - start
            return start, end

        components = {}
        for molecule, rows in grouped.items():
            for component in query_interval_groups(rows, query_interval):
                components[(molecule, len(components))] = component
        grouped = components
    seed_owners = {name: locus for locus, pool in pools.items() for name in pool}
    for rows in grouped.values():
        molecule = rows[0].molecule_id
        seed_locus = seed_owners.get(molecule)
        if seed_locus and all(row.locus_id == seed_locus for row in rows):
            # Independent seed recruitment already retained the complete pair;
            # same-locus allele competitors cannot change its locus assignment.
            continue
        scores, anchors, reads = defaultdict(dict), defaultdict(dict), {}
        for row in rows:
            mate = row.mate or 1
            if row.query_sequence and (mate not in reads or row.primary):
                reads[mate] = ReadRecord(row.read_id, row.query_sequence, row.query_quality)
            context = context_by_id[row.candidate_id]
            if row.alignment_identity < minimum_identity and recruitment_identity(row, context) < minimum_identity:
                continue
            scores[row.locus_id][mate] = max(scores[row.locus_id].get(mate, -float("inf")), row.alignment_score)
            left, right = aligned_flanks(row, context)
            if max(left, right) >= 21:
                old = anchors[row.locus_id].get(mate)
                if old is None or row.alignment_score > old[0]:
                    anchors[row.locus_id][mate] = (row.alignment_score, left >= 21, right >= 21)
        if not anchors:
            continue  # Keep independent seed/PCR recovery when mapping is uninformative.
        ranked = sorted(scores, key=lambda locus: (-sum(scores[locus].values()), locus))
        winner = ranked[0]
        ambiguous = (winner not in anchors or (len(ranked) > 1 and
                     sum(scores[winner].values()) - sum(scores[ranked[1]].values()) < minimum_margin))
        for mate in (1, 2):
            anchored = {locus: values[mate][0] for locus, values in anchors.items() if mate in values}
            if anchored and winner not in {locus for locus, score in anchored.items() if score == max(anchored.values())}:
                ambiguous = True
        if ambiguous_assignments is not None and (ambiguous or (seed_locus and seed_locus != winner)):
            ambiguous_assignments[molecule] = tuple(sorted(set(ambiguous_assignments.get(molecule, ()))
                | set(anchors) | ({seed_locus} if seed_locus else set())))
        contested = ambiguous or (seed_locus and seed_locus != winner)
        if seed_locus and contested:
            seeded = pools[seed_locus].pop(molecule, None)
            if shared_pools is not None and seeded is not None:
                for locus in set(anchors) | {seed_locus}:
                    shared_pools.setdefault(locus, {})[molecule] = seeded
            continue
        if seed_locus:
            continue  # Already have both original mates, including unmapped sequence.
        if ambiguous and shared_pools is None:
            continue
        for mate in (1, 2):
            recovered = (unmapped_mates or {}).get((molecule, mate))
            if mate not in reads and recovered is not None:
                reads[mate] = recovered
        if not reads:
            continue
        ordered = [reads[mate] for mate in sorted(reads)]
        pair = ReadPair(molecule, ordered[0], ordered[1] if len(ordered) > 1 else None)
        for locus in (sorted(anchors) if ambiguous else [winner]):
            support = anchors[locus].values()
            fragment = RecruitedFragment(pair, any(item[1] for item in support), any(item[2] for item in support),
                                         len(reads) > len(anchors[locus]), "mapping")
            # Tied molecules wait in shared_pools for loci nothing else resolves.
            (shared_pools if ambiguous else pools).setdefault(locus, {})[molecule] = fragment
    return pools


def call_query_products(queries, sample_id, round_tolerance, max_primer_mismatches=2):
    """Batch sample contigs through the assembly PCR selection and calibration."""
    from .assembly_call import legacy_amplicon_bounds, legacy_assembly_call_rows, pcr_rows_to_products
    from .in_silico_pcr import _record_batch_product_rows

    if not queries:
        return {}
    loci = [locus for locus, sequence in queries]
    tasks = [
        ("mapped_query", locus.locus_id, sequence, [locus], max_primer_mismatches,
         *legacy_amplicon_bounds([locus]), True, False, 1.0)
        for locus, sequence in queries
    ]
    # Bound the primer/contig cross product for large panels.
    rows = [row for start in range(0, len(tasks), 32)
            for row in _record_batch_product_rows(tasks[start:start + 32])]
    products = pcr_rows_to_products(rows, loci, sample_id,
                                   enforce_locus_bounds=False, measure_products=False)
    calls = legacy_assembly_call_rows(loci, products, sample_id, round_tolerance=round_tolerance)
    sequences = {product["product_id"]: product["sequence"] for product in products}
    return {call["locus_id"]: (call, sequences.get(call["evidence"], "")) for call in calls}
