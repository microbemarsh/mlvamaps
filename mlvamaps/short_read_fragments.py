"""Short-read flank recruitment and bounded, evidence-only local assembly."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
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
    anchors = {
        (context.sequence[:context.repeat_start], context.sequence[context.repeat_end:])
        for context in contexts
    }
    if not anchors or any(len(anchor) < 21 for pair in anchors for anchor in pair):
        return "", set(), "short_anchors"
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
            return "", set(), "ambiguous_flanks"
        anchors = {(left, right) for left in left_seeds for right in right_seeds}
    if len(anchors) > 8:
        return "", set(), "ambiguous_flanks"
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
