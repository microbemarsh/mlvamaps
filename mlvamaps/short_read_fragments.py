"""Short-read flank recruitment and bounded, evidence-only local assembly."""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from dataclasses import dataclass
import math
import re

import regex

from .candidate_contexts import CandidateContext
from .models import ReadPair
from .sequence import mean_qscore, revcomp


@dataclass(frozen=True)
class RecruitedFragment:
    pair: ReadPair
    left: bool
    right: bool
    rescued: bool
    source: str = "flank_seed"


def _seed_matcher(seeds):
    # Share literal prefixes explicitly: a flat regex alternation scans every
    # seed at every base. The trie still executes entirely in the native engine.
    if not seeds:
        return None
    trie = {}
    for seed in seeds:
        node = trie
        for base in seed:
            node = node.setdefault(base, {})

    def pattern(node):
        choices = [base + pattern(child) for base, child in sorted(node.items())]
        return "(?:" + "|".join(choices) + ")" if len(choices) > 1 else "".join(choices)

    return re.compile("(?=(" + pattern(trie) + "))")


class FlankRecruiter:
    """Scan with the installed native regex engine; retain relevant molecules."""

    def __init__(self, contexts: list[CandidateContext], seed_length: int = 21, *, loci=()):
        owners = defaultdict(set)
        flanks = set()
        repeats = set()
        for context in contexts:
            flanks.add((context.locus_id, "left", context.sequence[:context.repeat_start], seed_length))
            flanks.add((context.locus_id, "right", context.sequence[context.repeat_end:], seed_length))
            repeats.add(context.sequence[context.repeat_start:context.repeat_end])
            if context.repeat_motif and set(context.repeat_motif) <= set("ACGT"):
                repeats.add(context.repeat_motif * (2 + seed_length // len(context.repeat_motif)))
        for locus in loci:
            # Panel anchors also recruit loci absent from the reference bank.
            # Shorter complete primers need at least 15 exact bases; their
            # products still pass the shared molecule measurement checks.
            for side, sequence in (("left", locus.forward_primer + locus.left_flank_sequence),
                                   ("right", locus.right_flank_sequence + revcomp(locus.reverse_primer))):
                if len(sequence) >= 15:
                    flanks.add((locus.locus_id, side, sequence, min(seed_length, len(sequence))))
            if locus.repeat_motif and set(locus.repeat_motif) <= set("ACGT"):
                repeats.add(locus.repeat_motif * (2 + seed_length // len(locus.repeat_motif)))
        for locus, side, sequence, length in flanks:
            for start in range(len(sequence) - length + 1):
                seed = sequence[start:start + length]
                if set(seed) <= set("ACGT") and len(set(seed)) >= 3:
                    owners[min(seed, revcomp(seed))].add((locus, side))
        # A short primer inside another locus's longer flank is also shared.
        # Check its ownership without creating shorter seeds for every flank.
        for length in {len(seed) for seed in owners}:
            for locus, side, sequence, own_length in flanks:
                if length == own_length:
                    continue
                for start in range(len(sequence) - length + 1):
                    seed = sequence[start:start + length]
                    canonical = min(seed, revcomp(seed))
                    if canonical in owners:
                        owners[canonical].add((locus, side))
        self.seeds = {}
        for seed, locations in owners.items():
            if len({locus for locus, _side in locations}) == 1:
                self.seeds[seed] = self.seeds[revcomp(seed)] = locations
        # A flank-like seed found inside any configured repeat is not unique.
        # Separate lengths keep a short primer from masking longer trie seeds.
        lengths = sorted({len(seed) for seed in self.seeds})
        for length in lengths:
            matcher = _seed_matcher([seed for seed in self.seeds if len(seed) == length])
            if matcher is None:
                continue
            for sequence in repeats:
                for match in matcher.finditer(sequence):
                    seed = match.group(1)
                    self.seeds.pop(seed, None)
                    self.seeds.pop(revcomp(seed), None)
        self.matchers = [matcher for length in lengths
                         if (matcher := _seed_matcher([seed for seed in self.seeds if len(seed) == length]))]
        self.fragments: dict[str, dict[str, RecruitedFragment]] = defaultdict(dict)
        self.ambiguous_fragments = 0

    def add(self, pair: ReadPair) -> None:
        if not self.matchers:
            return
        hits = [
            {location for matcher in self.matchers for match in matcher.finditer(read.sequence)
             for location in self.seeds[match.group(1)]}
            for read in (pair.read1, pair.read2) if read is not None
        ]
        locations = set().union(*hits)
        loci = {locus for locus, _side in locations}
        if len(loci) != 1:
            self.ambiguous_fragments += bool(loci)
            return
        locus = next(iter(loci))
        self.fragments[locus].setdefault(pair.molecule_id, RecruitedFragment(
            pair, (locus, "left") in locations, (locus, "right") in locations,
            len(hits) == 2 and (not hits[0] or not hits[1]),
        ))


def _graph_fragments(fragments, maximum=2000):
    """Keep graph-equivalent representatives without discarding sequence diversity.

    Two original molecules per sequence-pair pattern retain every edge with
    support >=2. Both mates stay together; strand/mate order do not change the
    bidirectional graph. Quality and molecule ID choose stable representatives.
    """
    if len(fragments) <= maximum:
        return fragments
    groups = defaultdict(list)
    count = 0
    for name, fragment in fragments.items():
        reads = [read for read in (fragment.pair.read1, fragment.pair.read2) if read is not None]
        pattern = tuple(sorted(min(read.sequence, revcomp(read.sequence)) for read in reads))
        group = groups[pattern]
        count += len(group) < 2
        if count > maximum:
            return None
        quality = min(mean_qscore(read.quality) for read in reads)
        group.append((-quality, name))
        group.sort()
        del group[2:]
    return {name: fragments[name] for name in sorted(name for group in groups.values() for _, name in group)}


def _terminal_seeds(fragments, contexts, minimum_fragments, mapped_alignments):
    """21-base (left, right) path ends, or ``(None, reason)``."""
    anchors = {
        (context.sequence[:context.repeat_start], context.sequence[context.repeat_end:])
        for context in contexts
    }
    if not anchors or any(len(anchor) < 21 for pair in anchors for anchor in pair):
        return None, "short_anchors"
    # Only the terminal seeds locate a path; the interior flanks are recovered
    # from reads, so sample SNPs/indels are not replaced by reference sequence.
    anchors = {(left[:21], right[-21:]) for left, right in anchors}
    # Mappings reaching the reference ends can locate sample-derived terminal
    # seeds, including variants absent from every database flank.
    lengths = {context.candidate_id: len(context.sequence) for context in contexts}
    observed_left, observed_right = defaultdict(set), defaultdict(set)
    for row in mapped_alignments or ():
        if row.molecule_id not in fragments or row.candidate_id not in lengths or row.alignment_identity < .9:
            continue
        sequence = revcomp(row.query_sequence) if row.reverse else row.query_sequence
        if row.query_end - row.query_start < 21:
            continue
        if row.reference_start == 0:
            observed_left[sequence[row.query_start:row.query_start + 21]].add(row.molecule_id)
        if row.reference_end == lengths[row.candidate_id]:
            observed_right[sequence[row.query_end - 21:row.query_end]].add(row.molecule_id)
    left_seeds = {seed for seed, names in observed_left.items() if len(seed) == 21 and len(names) >= minimum_fragments}
    right_seeds = {seed for seed, names in observed_right.items() if len(seed) == 21 and len(names) >= minimum_fragments}
    if left_seeds and right_seeds:
        if len(left_seeds) * len(right_seeds) > 8:
            return None, "ambiguous_flanks"
        anchors = {(left, right) for left in left_seeds for right in right_seeds}
    if len(anchors) > 8:
        return None, "ambiguous_flanks"
    return anchors, ""


def assemble_fragments(
    fragments: dict[str, RecruitedFragment], contexts: list[CandidateContext],
    minimum_fragments: int = 3,
    mapped_alignments=None,
    diagnostics=None,
) -> tuple[str, set[str], str]:
    """Return only a unique, covered, acyclic flank-to-flank path.

    Increase word length when shorter overlaps collapse a repeat. Neither
    reference length nor depth chooses how often to traverse a repeat cycle.
    """
    if len(fragments) < max(3, minimum_fragments):
        return "", set(), "insufficient_coverage"
    # ponytail: cap this Python graph at 2,000 exact-sequence representatives /
    # 50,000 edges. More diverse pools require a native graph, not subsampling
    # that can erase a supported competing branch and manufacture uniqueness.
    selected = _graph_fragments(fragments)
    if diagnostics is not None:
        diagnostics.update(microassembly_selected_fragment_count=len(selected) if selected is not None else 0,
                           microassembly_selection="fragment_diversity_limit" if selected is None else
                           "all_fragments" if selected is fragments else "exact_sequence_representatives")
    if selected is None:
        return "", set(), "fragment_diversity_limit"
    anchors, reason = _terminal_seeds(fragments, contexts, minimum_fragments, mapped_alignments)
    if anchors is None:
        return "", set(), reason
    sequences = {
        name: tuple(read.sequence for read in (fragment.pair.read1, fragment.pair.read2)
                    if read is not None)
        for name, fragment in selected.items()
    }
    longest = max(len(read) for reads in sequences.values() for read in reads)
    # ponytail: at most seven graph sizes, capped at 151 bases. Longer-read
    # assembly belongs in a native assembler if this bounded fallback grows.
    maximum_k = min(151, longest - 10)
    if maximum_k < 22:
        return "", set(), "short_anchors"
    failure = "no_path"
    for k in sorted(set(range(min(41, maximum_k), maximum_k, 20)) | {maximum_k}):
        # Native overlapping extraction; a molecule contributes once per edge,
        # including when both mates cover it or contain repeated copies.
        kmers = regex.compile(f"(?=([ACGT]{{{k}}}))")
        counts = Counter()
        for reads in sequences.values():
            observed = {word for read in reads for word in kmers.findall(read)}
            counts.update(observed | {revcomp(word) for word in observed})
            if len(counts) > 50000:
                return "", set(), "graph_limit"
        edges = defaultdict(set)
        starts = defaultdict(set)
        left_seeds = {left for left, _right in anchors}
        for word, count in counts.items():
            if count >= 2:
                edges[word[:-1]].add(word[1:])
                if word[:21] in left_seeds:
                    starts[word[:21]].add(word[:-1])
        products = set()
        for left, right in sorted(anchors):
            for start in sorted(starts[left]):
                node, path, visited = start, [start], set()
                while not node.endswith(right):
                    if node in visited:
                        if failure != "competing_paths":
                            failure = "repeat_cycle"
                        break
                    visited.add(node)
                    successors = edges.get(node, set())
                    if len(successors) != 1:
                        if successors:
                            failure = "competing_paths"
                        break
                    node = next(iter(successors))
                    path.append(node[-1])
                else:
                    products.add("".join(path))
        if len(products) > 1:
            return "", set(), "competing_paths"
        if products:
            sequence = products.pop()
            support = {
                name for name, fragment in fragments.items()
                if any(read.sequence in sequence or revcomp(read.sequence) in sequence
                       for read in (fragment.pair.read1, fragment.pair.read2) if read is not None)
            }
            if len(support) >= max(3, minimum_fragments):
                return sequence, support, "assembled"
            failure = "insufficient_coverage"
    return "", set(), failure


BASE_ERROR = 0.005  # Chance that a read base differs from the sequence it came from.
MAX_MISMATCHES = 3


def candidate_paths(fragments, contexts, mapped_alignments=None, *, minimum_fragments=3, max_length=1000,
                    minor_fraction=0.1, max_paths=512, max_steps=2_000_000, every_size=False):
    """Every bounded flank-to-flank walk through the locus graph.

    Where ``assemble_fragments`` stops at a fork or a repeat cycle, this follows
    each well-supported branch and each number of turns around a cycle, up to
    ``max_length`` bases. A branch needs two molecules and ``minor_fraction`` of
    its strongest sibling, which drops recurrent sequencing errors.

    Returns ``(paths, k)``; empty when no graph size joins the flanks within
    the limits. ``path_log_likelihoods`` chooses between the paths.

    By default the largest graph that joins the flanks supplies the paths.
    ``every_size`` pools the walks of every graph size instead: a strain at a
    low share is too thinly covered to join up at the largest sizes.
    """
    if len(fragments) < max(3, minimum_fragments):
        return [], 0
    selected = _graph_fragments(fragments)
    if selected is None:
        # Too diverse for exact representatives. Paths are scored afterwards, so
        # an even sample is safe here (unlike in the single-path assembler).
        names = sorted(fragments)
        selected = {name: fragments[name] for name in names[::len(names) // 2000 + 1]}
    anchors, _reason = _terminal_seeds(fragments, contexts, minimum_fragments, mapped_alignments)
    if anchors is None:
        return [], 0
    left_seeds, right_seeds = {left for left, _ in anchors}, {right for _, right in anchors}
    sequences = [tuple(read.sequence for read in (fragment.pair.read1, fragment.pair.read2) if read is not None)
                 for fragment in selected.values()]
    maximum_k = min(151, max(len(read) for reads in sequences for read in reads) - 10)
    pooled, largest = set(), 0
    # Largest graph first: longer words resolve more forks and cycles.
    for k in sorted({size for size in {25, 31, maximum_k, *range(41, maximum_k, 20)} if 25 <= size <= maximum_k},
                    reverse=True):
        kmers = regex.compile(f"(?=([ACGT]{{{k}}}))")
        counts = Counter()
        for reads in sequences:
            observed = {word for read in reads for word in kmers.findall(read)}
            counts.update(observed | {revcomp(word) for word in observed})
        if len(counts) > 200000:
            continue
        options = defaultdict(list)
        for word, count in counts.items():
            if count >= 2:
                options[word[:-1]].append((count, word[1:]))
        successors, predecessors = {}, defaultdict(list)
        for node, branches in options.items():
            strongest = max(count for count, _ in branches)
            successors[node] = [target for count, target in sorted(branches, reverse=True)
                                if count >= minor_fraction * strongest]
            for target in successors[node]:
                predecessors[target].append(node)
        # Steps from each node to a right seed prune walks that cannot finish in time.
        distance = {node: 0 for node in set(successors) | set(predecessors) if node[-21:] in right_seeds}
        queue = deque(distance)
        while queue:
            node = queue.popleft()
            for previous in predecessors.get(node, ()):
                if previous not in distance:
                    distance[previous] = distance[node] + 1
                    queue.append(previous)
        limit = max_length - (k - 1)
        paths, steps, overflow = [], 0, False
        for start in sorted(node for node in successors if node[:21] in left_seeds and node in distance):
            trail, cursor = [start], [0]
            while trail and not overflow:
                node = trail[-1]
                finished = node[-21:] in right_seeds
                if finished and cursor[-1] == 0:
                    paths.append(start + "".join(step[-1] for step in trail[1:]))
                branches = () if finished else successors.get(node, ())
                index = cursor[-1]
                while index < len(branches) and (branches[index] not in distance
                                                 or len(trail) + distance[branches[index]] > limit):
                    index += 1
                cursor[-1] = index + 1
                if index >= len(branches):
                    trail.pop()
                    cursor.pop()
                    continue
                steps += 1
                overflow = steps > max_steps or len(paths) > max_paths
                trail.append(branches[index])
                cursor.append(0)
            if overflow:
                break
        if overflow and not every_size:
            return [], 0
        if overflow or not paths:
            continue  # Too tangled, or no join, at this size.
        if not every_size:
            return sorted(set(paths)), k
        if len(pooled | set(paths)) <= max_paths:
            pooled |= set(paths)
            largest = largest or k
    return sorted(pooled), largest


def _placements(read, path, seed=20, minimum_overlap=30):
    """``{offset: mismatches}`` for each place the read fits the path.

    The read may hang over either end of the path (genome beyond the product).
    """
    offsets = set()
    for position in (0, len(read) - seed, (len(read) - seed) // 2):
        word = read[position:position + seed]
        found = path.find(word)
        while found != -1:
            offsets.add(found - position)
            found = path.find(word, found + 1)
        if len(offsets) > 3:
            break  # Inside a repeat: one word already finds every period.
    placed = {}
    for offset in offsets:
        start, end = max(0, -offset), min(len(read), len(path) - offset)
        if end - start < minimum_overlap:
            continue
        observed, expected = read[start:end], path[offset + start:offset + end]
        mismatches = 0 if observed == expected else sum(a != b for a, b in zip(observed, expected))
        if mismatches <= MAX_MISMATCHES:
            placed[offset] = mismatches
    return placed


def path_log_likelihoods(paths, fragments, library=None, maximum_fragments=3000):
    """Log likelihood of all recruited fragments under each candidate path (one genome)."""
    scores, stride = fragment_log_likelihoods(paths, fragments, library, maximum_fragments)
    # The stride stands in for the fragments skipped by the sample.
    return [float(value) * stride for value in scores.sum(axis=0)] if len(scores) else [0.0] * len(paths)


def fragment_log_likelihoods(paths, fragments, library=None, maximum_fragments=3000):
    """Log likelihood of each recruited fragment under each candidate path.

    Returns ``(scores, stride)``: one row per scored fragment, one column per
    path; every ``stride``-th fragment was scored.

    A fragment's likelihood under a path sums, over every way its reads can be
    placed on that path, the base-error probability of the placement times the
    density of the implied fragment length (``library`` = ``(mean, sd)``; no
    length term without it). A read that fits some other path but not this one
    counts as more than ``MAX_MISMATCHES`` errors. A mate fitting no path lies
    beyond the product, which bounds the fragment length from below. Fragments
    with no read fitting any path say nothing and are skipped.
    """
    import numpy as np

    names = sorted(fragments)
    stride = len(names) // maximum_fragments + 1
    misfit = (MAX_MISMATCHES + 1) * math.log(BASE_ERROR)
    error = math.log(BASE_ERROR)
    if library is not None:
        mean, deviation = library
        peak = -math.log(deviation * math.sqrt(2 * math.pi))
        floor = peak - 30  # A pair whose placement implies an impossible fragment.
    rows = []
    for name in names[::stride]:
        pair = fragments[name].pair
        reads = [read.sequence.upper() for read in (pair.read1, pair.read2) if read is not None]
        # Read i lies on the path's strand in orientation 0, reversed in 1.
        oriented = [(read, revcomp(read)) for read in reads]
        placed = [[[_placements(text, path) for text in both] for both in oriented] for path in paths]
        fits_somewhere = [any(placed[index][read][0] or placed[index][read][1] for index in range(len(paths)))
                          for read in range(len(reads))]
        if not any(fits_somewhere):
            continue
        row = []
        for index in range(len(paths)):
            spots = placed[index]
            best = None
            if len(reads) == 2 and library is not None:
                # FR pair: one read forward at the fragment start, its mate reversed at the end.
                values = []
                for left, right in ((0, 1), (1, 0)):
                    forward, reverse = spots[left][0], spots[right][1]
                    if not forward or not reverse:
                        continue
                    starts, ends = np.fromiter(forward, float), np.fromiter(reverse, float) + len(reads[right])
                    sizes = ends[None, :] - starts[:, None]
                    density = np.maximum(floor, peak - 0.5 * ((sizes - mean) / deviation) ** 2)
                    density[sizes < len(reads[left])] = floor
                    mismatches = (np.fromiter(forward.values(), float)[:, None]
                                  + np.fromiter(reverse.values(), float)[None, :])
                    values.append((density + mismatches * error).ravel())
                if values:
                    values = np.concatenate(values)
                    best = float(values.max() + np.log(np.exp(values - values.max()).sum()))
            if best is None:
                # No pair placement: score each read alone, at a neutral fragment length.
                best = peak if library is not None else 0.0
                for read in range(len(reads)):
                    options = [*spots[read][0].values(), *spots[read][1].values()]
                    if options:
                        best += min(options) * error
                    elif fits_somewhere[read]:
                        best += misfit
                    elif library is not None and len(reads) == 2:
                        # The mate fits no path: it lies in the genome beyond the
                        # product, so the fragment is at least long enough to
                        # carry it past this path's end.
                        mate, reach = 1 - read, len(reads[read]) - 30
                        needed = [len(paths[index]) - start + reach for start in spots[mate][0]]
                        needed += [offset + len(reads[mate]) + reach for offset in spots[mate][1]]
                        if needed:
                            tail = 0.5 * math.erfc((min(needed) - mean) / (deviation * math.sqrt(2)))
                            best += math.log(0.98 * tail + 0.02)
            row.append(best)
        rows.append(row)
    return np.array(rows, dtype=float).reshape(len(rows), len(paths)), stride


def fit_shares(scores, charges, columns, stride=1):
    """Genome-copy shares of the given paths that best explain the fragments.

    Maximises ``sum_f log(sum_c share_c * exp(scores[f, c])) + sum_c share_c *
    charges[c]`` over shares summing to one. ``charges`` is each path's Poisson
    exposure term (``-rate * tract length``): the strains' fragment rates add
    up to the sample's known rate, so a longer path must pay for the fragments
    it should have produced. Returns ``(shares, log likelihood)``.
    """
    import numpy as np

    chosen, charge = scores[:, columns], np.asarray(charges, dtype=float)[columns]
    shares = np.full(len(columns), 1 / len(columns))
    for _ in range(100):
        joint = chosen + np.log(np.maximum(shares, 1e-300))[None, :]
        top = joint.max(axis=1, keepdims=True)
        total = top[:, 0] + np.log(np.exp(joint - top).sum(axis=1))
        weight = np.exp(joint - total[:, None]).sum(axis=0) * stride
        # Shares maximising sum(weight * log share) + sum(share * charge) on the
        # simplex are weight / (level - charge); bisect for the level.
        low, high = charge.max() + 1e-9, charge.max() + weight.sum() + 1e-9
        for _ in range(60):
            level = (low + high) / 2
            if (weight / (level - charge)).sum() > 1:
                low = level
            else:
                high = level
        updated = weight / (high - charge)
        updated /= updated.sum()
        converged = np.abs(updated - shares).max() < 1e-6
        shares = updated
        if converged:
            break
    joint = chosen + np.log(np.maximum(shares, 1e-300))[None, :]
    top = joint.max(axis=1, keepdims=True)
    fitted = float((top[:, 0] + np.log(np.exp(joint - top).sum(axis=1))).sum()) * stride + float(shares @ charge)
    return shares, fitted


def _extra_component_gains(scores, charges, components, shares, stride):
    """Log likelihood gain of adding each path to a mixture, over a grid of shares."""
    import numpy as np

    joint = scores[:, components] + np.log(np.maximum(shares, 1e-300))[None, :]
    top = joint.max(axis=1, keepdims=True)
    current = top[:, 0] + np.log(np.exp(joint - top).sum(axis=1))
    ratio = np.exp(np.clip(scores - current[:, None], -700, 700))
    held = float(np.asarray(shares) @ charges[components])
    gain = np.full(scores.shape[1], -np.inf)
    for share in (0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5):
        gain = np.maximum(gain, np.log((1 - share) + share * ratio).sum(axis=0) * stride
                          + share * (charges - held))
    gain[components] = -np.inf
    return gain


def fit_mixture(scores, charges, stride=1, maximum_components=3, minimum_gain=10.0):
    """Fewest candidate paths that together explain the fragments.

    ``scores`` is fragments x paths (``fragment_log_likelihoods``); ``charges``
    as in ``fit_shares``. A path joins the mixture only if it raises the log
    likelihood by ``minimum_gain``: neighbouring copy numbers of a perfect
    repeat score almost alike and must not pass for two strains.

    The best single path of a two-strain sample is often a hybrid of both, and
    no path added to a hybrid recovers the strains. So the best pair is searched
    directly among the paths that score well alone or beside the best one.

    Returns ``(components, shares, log_likelihood, gains)``: path indices, each
    one's share of genome copies, the fit, and each path's gain as a stand-in
    for the last component (how firmly that component is pinned).
    """
    import numpy as np

    charges = np.asarray(charges, dtype=float)
    single = scores.sum(axis=0) * stride + charges
    components = [int(single.argmax())]
    shares, best = fit_shares(scores, charges, components, stride)
    gains = None
    if scores.shape[1] > 1:
        beside = _extra_component_gains(scores, charges, components, shares, stride)
        short_list = list(dict.fromkeys([*np.argsort(-single)[:16].tolist(), *np.argsort(-beside)[:16].tolist()]))
        pairs = [(fit_shares(scores, charges, [first, second], stride), [first, second])
                 for position, first in enumerate(short_list) for second in short_list[position + 1:]]
        (pair_shares, fitted), pair = max(pairs, key=lambda item: item[0][1])
        if fitted - best >= minimum_gain:
            order = np.argsort(-pair_shares)
            components, shares, base = [pair[index] for index in order], pair_shares[order], best
            best = fitted
            # How well each other path would do in the minor component's place.
            alone, _ = fit_shares(scores, charges, components[:1], stride)
            gains = _extra_component_gains(scores, charges, components[:1], alone, stride)
            gains[components[1]] = best - base
    while gains is not None and len(components) < min(maximum_components, scores.shape[1]):
        gain = _extra_component_gains(scores, charges, components, shares, stride)
        extra = int(gain.argmax())
        if gain[extra] < minimum_gain:
            break
        refitted, fitted = fit_shares(scores, charges, components + [extra], stride)
        if fitted - best < minimum_gain:
            break
        components, shares, best = components + [extra], refitted, fitted
    return components, [float(value) for value in shares], best, gains
