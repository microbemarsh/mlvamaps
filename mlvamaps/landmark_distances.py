"""Streaming FASTQ sizing by differences between landmark coordinates."""
import json
from collections import Counter, OrderedDict, defaultdict
from functools import lru_cache
from heapq import heappop, heappush
from itertools import chain, pairwise
from pathlib import Path

import regex

from .calling import legacy_round_repeat_count, repeat_unit_length
from .io import read_fastq_pairs, read_loci, write_tsv
from .reference_database import read_sequence_database
from .sequence import revcomp, terminal_motif_span


def _words(seq, k):
    for start in range(len(seq) - k + 1):
        yield start, seq[start:start + k]


def _tract(sequence, left, right):
    for oriented in (sequence, revcomp(sequence)):
        pos = oriented.find(left)
        if pos >= 0:
            start = pos + len(left)
            end = oriented.find(right, start)
            if end >= 0:
                return oriented[start:end]
    return None


def _internal_words(tract, motif, k):
    """List possible landmarks wholly inside a reference tract."""
    if not motif or set(motif) - set("ACGT"):
        return []
    periodic = motif * (k // len(motif) + 2)
    multiplicity = Counter(word for _, word in _words(tract, k))
    return [(pos, word) for pos, word in _words(tract, k)
            if multiplicity[word] == 1 and word not in periodic and revcomp(word) not in periodic
            and set(word) <= set("ACGT")]


def _junction_words(left, right, tract, shift):
    if 0 < shift <= len(tract):
        return {"end_left": left[shift:] + tract[:shift], "end_right": tract[-shift:] + right[:-shift]}
    return {}


def _substitution_neighbors(word):
    for i, base in enumerate(word):
        for other in "ACGT":
            if other != base:
                yield word[:i] + other + word[i+1:]


def _marker_index(loci, database, k, exact_boundaries, read_end_spans=False):
    candidates = {}
    invalid = {}
    # Shift a full-length word across the junction, keeping at least 11 flank bases.
    shift = min(6, k - 11)
    near_end_words = defaultdict(set)
    for locus in loci:
        name = locus.locus_id
        left = locus.left_flank_sequence[-k:]
        right = locus.right_flank_sequence[:k]
        if min(len(left), len(right)) != k or set(left + right) - set("ACGT") or repeat_unit_length(locus) <= 0:
            invalid[name] = "missing_boundary_or_unit"
            continue
        words = {"left": left, "right": right}
        if not exact_boundaries:
            for label, outer in (("guard_left", locus.left_flank_sequence[-2 * k:-k]),
                                 ("guard_right", locus.right_flank_sequence[k:2 * k])):
                if len(outer) == k and not set(outer) - set("ACGT"):
                    words[label] = outer
        refs = database.get(name, [])
        if refs:
            guide = _tract(min(refs)[1], left, right)
            if guide is None:
                invalid[name] = "ambiguous_boundary"
                continue
            if read_end_spans and not exact_boundaries:
                for label, word in _junction_words(left, right, guide, shift).items():
                    if set(word) - set("ACGT"):
                        continue
                    words[label] = word
                    # Hamming distance one from another panel position would
                    # let a single substitution manufacture this exact word.
                    for oriented in (word, revcomp(word)):
                        for neighbor in _substitution_neighbors(oriented):
                            near_end_words[neighbor].add((name, label))
            for pos, word in _internal_words(guide, locus.repeat_motif, k):
                words[pos] = word
        candidates[name] = words

    if not candidates:
        return {}, invalid
    # Check both strands of every supplied panel product, including other loci.
    owners = defaultdict(set)
    for name, words in candidates.items():
        for label, word in words.items():
            for oriented in (word, revcomp(word)):
                owners[oriented].add((name, label))
    excluded = set()
    for locus in loci:
        name = locus.locus_id
        words = candidates.get(name, {})
        # N separators prevent artificial words between the two panel flanks.
        panel_sequence = "N".join((locus.forward_primer, locus.left_flank_sequence,
                                   locus.right_flank_sequence, revcomp(locus.reverse_primer)))
        if near_end_words and locus.repeat_motif:
            # A novel pure expansion can contain words absent in a short reference.
            motif = locus.repeat_motif
            periodic = motif * (2 + k // len(motif))
            for phase in range(len(motif)):
                word = periodic[phase:phase + k]
                excluded.update(near_end_words.get(word, ()))
                excluded.update(key for key in owners.get(word, ()) if str(key[1]).startswith("end_"))
        # Identical products from multiple references impose the same constraint.
        sequences = dict.fromkeys(seq for _, seq in database.get(name, []))
        products = ((seq, True) for seq in sequences)
        for sequence, is_product in chain([(panel_sequence, False)], products):
            if is_product and words:
                for label, context in (("guard_left", locus.left_flank_sequence[-2 * k:]),
                                       ("guard_right", locus.right_flank_sequence[:2 * k])):
                    if label in words and context not in sequence and revcomp(context) not in sequence:
                        excluded.add((name, label))
                tract = _tract(sequence, words["left"], words["right"])
                if tract is None:
                    invalid[name] = "ambiguous_boundary"
                else:
                    if "end_left" in words or "end_right" in words:
                        at_boundary = _junction_words(words["left"], words["right"], tract, shift)
                        excluded.update((name, label) for label in ("end_left", "end_right")
                                        if label in words and words[label] != at_boundary.get(label))
                    tract_words = {word for _, word in _words(tract, k)}
                    excluded.update((name, label) for label, word in words.items()
                                    if isinstance(label, int) and word not in tract_words)
            hits = Counter()
            for _, word in _words(sequence, k):
                if word in owners:
                    hits.update(owners[word])
                if word in near_end_words:
                    excluded.update(near_end_words[word])
            excluded.update(key for key, n in hits.items() if key[0] != name or n > 1)
            for label in words:
                if (is_product or label in ("left", "right")) and hits[name, label] != 1:
                    excluded.add((name, label))
    index = {}
    for name, words in candidates.items():
        if name in invalid:
            continue
        if any((name, label) in excluded or len(owners[words[label]]) != 1 for label in ("left", "right")):
            invalid[name] = "ambiguous_boundary"
            continue
        next_start = 0
        for label, word in words.items():
            if isinstance(label, int) and label < next_start:
                continue
            if (name, label) not in excluded and len(owners[word]) == 1 and word != revcomp(word):
                if isinstance(label, int):
                    next_start = label + k
                    label = word
                index[word] = name, label, 1
                index[revcomp(word)] = name, label, -1
    return index, invalid


def _verified_boundary(sequence, pos, k, strand, side, locus):
    """Extend an outer seed towards the tract, rejecting alternative indel endpoints."""
    left = side == "left"
    step = strand if left else -strand
    expected = locus.left_flank_sequence[-k:] if left else revcomp(locus.right_flank_sequence[:k])
    observed = (sequence[pos + k:pos + 2 * k + 1] if step == 1 else
                revcomp(sequence[max(0, pos - k - 1):pos]))
    if len(observed) != k + 1 or set(observed) - set("ACGT"):
        return None
    if sum(a != b for a, b in zip(expected, observed)) != 1:
        return None
    if (regex.fullmatch(f"(?:{expected}){{d<=1}}", observed[:k - 1])
            or regex.fullmatch(f"(?:{expected}){{i<=1}}", observed)):
        return None
    return pos + step * k


@lru_cache(maxsize=2048)
def _opposite_flank_overhang(motif, flank):
    """Longest periodic prefix of an entering flank allowing one base edit.

    A complete flank compatible with the repeat leaves the endpoint unbounded.
    The one-edit band tracks consumed reference and observed bases separately.
    """
    template = motif * (2 + (len(flank) + 1) // len(motif))
    longest = 0
    for phase in range(len(motif)):
        periodic = template[phase:phase + len(flank) + 1]
        previous = {0: 0, 1: 1}
        for i, base in enumerate(flank, 1):
            current = {}
            for j in range(max(0, i - 1), i + 2):
                substitution = previous.get(j - 1, 2) + (base != periodic[j - 1]) if j else 2
                cost = min(previous.get(j, 2) + 1, current.get(j - 1, 2) + 1, substitution)
                if cost <= 1:
                    current[j] = cost
            if not current:
                break
            if i == len(flank):
                return None
            longest = max(longest, max(current))
            previous = current
    return max(1, longest)


def _partial_bound(sequence, k, locus, coords, strand):
    left = "left" in coords
    if left == ("right" in coords):
        return 0
    pos = coords["left" if left else "right"] * strand
    into_tract = strand if left else -strand
    terminal = sequence[pos + k:] if into_tract == 1 else sequence[:pos]
    if strand == -1:
        terminal = revcomp(terminal)
    motif = locus.repeat_motif
    span = terminal_motif_span(terminal, motif, left=left)
    if not span:
        return 0
    if left:
        overhang = _opposite_flank_overhang(motif, locus.right_flank_sequence[:k])
    else:
        overhang = _opposite_flank_overhang(revcomp(motif), revcomp(locus.left_flank_sequence[-k:]))
    return max(0, span - overhang) if overhang is not None else 0


def _clipped_boundary(sequence, pos, k, strand, side, locus):
    """Return the virtual full-flank start only when its missing bases fall off this read."""
    step = strand if side == "left" else -strand
    start = pos - step * min(6, k - 11)
    if 0 <= start <= len(sequence) - k:
        return None
    flank = locus.left_flank_sequence[-k:] if side == "left" else locus.right_flank_sequence[:k]
    if strand < 0:
        flank = revcomp(flank)
    low, high = max(0, start), min(len(sequence), start + k)
    if sequence[low:high] != flank[low-start:high-start]:
        return None
    word = sequence[pos:pos+k]
    if sequence.find(word) != pos or sequence.find(word, pos + 1) >= 0 or revcomp(word) in sequence:
        return None
    return start


def _observe(sequence, k, index, loci, fragment, conflicts, bounds, rescued, *, hits=None, span_sequences=None):
    positions = defaultdict(dict)
    strands = {}
    invalid_read = set()
    extended = set()
    clipped = {}
    if hits is None:
        hits = ((pos, index[word]) for pos, word in _words(sequence, k) if word in index)
    for pos, (locus, marker, strand) in hits:
        if marker.startswith("end_"):
            side = marker[4:]
            start = _clipped_boundary(sequence, pos, k, strand, side, loci[locus])
            if start is not None:
                clipped.setdefault(locus, []).append((side, start * strand, strand))
            continue
        if marker.startswith("guard_"):
            marker = marker.removeprefix("guard_")
            pos = _verified_boundary(sequence, pos, k, strand, marker, loci[locus])
            if pos is None:
                continue
            extended.add(locus)
        coordinate = pos * strand
        previous = positions[locus].setdefault(marker, coordinate)
        if previous != coordinate or strands.setdefault(locus, strand) != strand:
            invalid_read.add(locus)
    for locus, endpoints in clipped.items():
        if {"left", "right"} <= (positions.get(locus, {}).keys() | {side for side, _, _ in endpoints}):
            coords = positions[locus]
            for side, coordinate, strand in endpoints:
                if coords.setdefault(side, coordinate) != coordinate or strands.setdefault(locus, strand) != strand:
                    invalid_read.add(locus)
    conflicts.update(invalid_read)
    for locus, coords in positions.items():
        if locus in invalid_read:
            continue
        # Consecutive differences specify all within-read distances. Retain the
        # direct flank pair separately so spanning support can be audited.
        edges = set(pairwise(sorted(coords, key=coords.get)))
        if "left" in coords and "right" in coords:
            edges.add(("left", "right"))
            if span_sequences is not None:
                tract = (sequence[coords["left"] + k:coords["right"]] if strands[locus] == 1
                         else revcomp(sequence[-coords["right"] + k:-coords["left"]]))
                span_sequences.append((locus, tract, locus in clipped))
        bound = _partial_bound(sequence, k, loci[locus], coords, strands[locus])
        if bound:
            bounds[locus] = max(bounds.get(locus, 0), bound)
        if locus in extended and (edges or bound):
            rescued.add(locus)
        for a, b in edges:
            a, b = sorted((a, b))
            fragment[locus, a, b].add(coords[b] - coords[a])


def _solve(edges, min_support):
    """Equality-only temporal network. Propagate potentials and check closure."""
    graph = defaultdict(list)
    for (a, b), counts in edges.items():
        if len(counts) > 1:
            # ponytail: exact equalities abstain on indels; interval constraints
            # need independently calibrated platform-specific error bounds.
            return "conflicting_distances", None
        (distance, n), = counts.items()
        if n >= min_support:
            graph[a].append((b, distance))
            graph[b].append((a, -distance))
    offsets, component = {}, {}
    for root in graph:
        if root in offsets:
            continue
        offsets[root], component[root] = 0, root
        pending = [root]
        while pending:
            a = pending.pop()
            for b, distance in graph[a]:
                value = offsets[a] + distance
                if b not in offsets:
                    offsets[b], component[b] = value, root
                    pending.append(b)
                elif offsets[b] != value:
                    return "inconsistent_cycle", None
    # Even an under-supported edge can contradict a well-supported path.
    for (a, b), counts in edges.items():
        if a in component and component[a] == component.get(b) and offsets[b] - offsets[a] not in counts:
            return "inconsistent_cycle", None
    if "left" not in component or component["left"] != component.get("right"):
        return "disconnected", None
    if any(not offsets["left"] <= value <= offsets["right"] for marker, value in offsets.items()
           if component[marker] == component["left"]):
        return "inconsistent_geometry", None
    direct = sum(edges.get(("left", "right"), {}).values()) >= min_support
    return ("direct_span" if direct else "conditional_chain"), offsets["right"] - offsets["left"]


def _supported_bound(counts, min_support):
    molecules = 0
    for length in sorted(counts, reverse=True):
        molecules += counts[length]
        if molecules >= min_support:
            return length, molecules
    return None, 0


def _chain_edge_support(edges):
    """Maximum weakest-edge support across all left-to-right paths."""
    graph = defaultdict(list)
    for (a, b), counts in edges.items():
        support = sum(counts.values())
        graph[a].append((b, support))
        graph[b].append((a, support))
    pending = [(-float("inf"), "left")]
    visited = set()
    while pending:
        negative_support, marker = heappop(pending)
        if marker in visited:
            continue
        if marker == "right":
            return -negative_support
        visited.add(marker)
        for neighbor, support in graph[marker]:
            if neighbor not in visited:
                heappush(pending, (max(negative_support, -support), neighbor))
    return None


def _fragment_arm(sequence, hits, loci, k):
    """Count bases from the original 5' end to one exact, inward-facing boundary."""
    names = {name for _, (name, _, _) in hits}
    boundaries = {(pos, name, side, strand) for pos, (name, side, strand) in hits
                  if side in ("left", "right")}
    if len(names) != 1 or len(boundaries) != 1:
        return None
    pos, name, side, strand = boundaries.pop()
    length = pos + k
    observed = sequence[:length]
    locus = loci[name]
    if ((side == "left" and strand == 1 and locus.left_flank_sequence.endswith(observed))
            or (side == "right" and strand == -1 and locus.right_flank_sequence.startswith(revcomp(observed)))):
        return name, side, length
    return None


def _fragment_interval(arms, limits, support):
    """Intersect physical fragment limits after subtracting the two observed arms."""
    if not limits or not arms:
        return "no_pairs" if limits else "not_requested", None, None
    minimum, maximum = limits
    shortest, longest = min(arms), max(arms)
    low, high = max(0, minimum - shortest), maximum - longest
    if low > high:
        return "inconsistent", None, None
    if arms.total() < support:
        return "insufficient_pairs", None, None
    if low < high:
        return "interval", low, high
    # Each determining endpoint must survive removal of any support-1 pairs.
    if (low and arms[shortest] < support) or arms[longest] < support:
        return "unreplicated_endpoint", low, high
    return "singleton", low, high


class LandmarkAccumulator:
    """Count fragment votes in a single pass. Caller supplies each QC-passing molecule once."""

    def __init__(self, loci, database, *, k=17, min_support=3, exact_boundaries=False,
                 read_end_spans=False, fragment_bounds=None):
        if k < 3 or k % 2 == 0 or min_support < 2:
            raise ValueError("Use an odd landmark length of at least 3 and support of at least 2")
        self.loci = tuple(loci)
        self.by_name = {locus.locus_id: locus for locus in self.loci}
        if not self.loci or len(self.loci) != len(self.by_name) or "" in self.by_name:
            raise ValueError("Panel must contain unique, nonempty locus IDs")
        self.k = k
        self.min_support = min_support
        if fragment_bounds is not None and (len(fragment_bounds) != 2
                or any(type(n) is not int for n in fragment_bounds)
                or not 0 < fragment_bounds[0] <= fragment_bounds[1]):
            raise ValueError("Physical fragment bounds must be two increasing or equal positive integers")
        self.fragment_bounds = fragment_bounds
        self.fragment_arms = defaultdict(Counter)
        self.index, self.invalid = _marker_index(self.loci, database, k, exact_boundaries, read_end_spans)
        self.block_width = min(8, k)
        self.stride = k - self.block_width + 1
        offsets = defaultdict(set)
        for word in self.index:
            for offset in range(self.stride):
                offsets[word[offset:offset + self.block_width]].add(offset)
        self.offsets = {block: tuple(positions) for block, positions in offsets.items()}
        self.votes = defaultdict(lambda: defaultdict(Counter))
        self.partial_spans = defaultdict(Counter)
        self.informative_molecules = Counter()
        self.rescued_molecules = Counter()
        self.read_end_molecules = Counter()
        self.full_word_molecules = Counter()
        self.span_sequence = {}  # One oriented sequence per locus. None records any disagreement.
        self.check_read_ends = read_end_spans and not exact_boundaries
        self.conflicts = set()
        self.mate_conflicts = set()
        self.pending = OrderedDict()
        self.pending_bases = 0
        self.fragments = 0
        self.scanned_fragments = 0
        self.reused_fragments = 0

    def _hits(self, sequence):
        # Every k-mer contains exactly one complete block on this grid.
        # A block match selects offsets; only an exact full word emits a hit.
        for pos in range(self.stride - 1, len(sequence) - self.block_width + 1, self.stride):
            block = sequence[pos:pos + self.block_width]
            for offset in self.offsets.get(block, ()):
                start = pos - offset
                hit = self.index.get(sequence[start:start + self.k])
                if hit is not None:
                    yield start, hit

    def _count(self, sequences, copies):
        self.scanned_fragments += 1
        fragment, bounds, rescued = defaultdict(set), {}, set()
        span_sequences = [] if self.check_read_ends else None
        arms = []
        for sequence in sequences:
            if sequence is not None:
                hits = self._hits(sequence)
                if self.fragment_bounds and sequences[1] is not None:
                    hits = list(hits)
                    arm = _fragment_arm(sequence, hits, self.by_name, self.k)
                    if arm:
                        arms.append(arm)
                _observe(sequence, self.k, self.index, self.by_name, fragment, self.conflicts,
                         bounds, rescued, hits=hits, span_sequences=span_sequences)
        informative = set(bounds)
        if len(arms) == 2:
            (name, side, first), (other, second_side, second) = arms
            if name == other and side != second_side:
                self.fragment_arms[name][first + second] += copies
                informative.add(name)
        if span_sequences:
            for name, tract, clipped in span_sequences:
                if name not in self.span_sequence:
                    self.span_sequence[name] = None if set(tract) - set("ACGT") else tract
                elif self.span_sequence[name] != tract:
                    self.span_sequence[name] = None
            for name, clipped in {(name, clipped) for name, _, clipped in span_sequences}:
                counts = self.read_end_molecules if clipped else self.full_word_molecules
                counts[name] += copies
        for name in rescued:
            self.rescued_molecules[name] += copies
        for name, span in bounds.items():
            self.partial_spans[name][span] += copies
        for (name, a, b), distances in fragment.items():
            if len(distances) == 1:
                distance, = distances
                self.votes[name][a, b][distance] += copies
                informative.add(name)
            else:
                self.mate_conflicts.add(name)
        for name in informative:
            self.informative_molecules[name] += copies

    def _flush_one(self):
        sequences, copies = self.pending.popitem(last=False)
        first, second = sequences
        self.pending_bases -= len(first) + len(second or "")
        self._count(sequences, copies)

    def add(self, sequence1: str, sequence2: str | None = None) -> None:
        self.fragments += 1
        if not self.index:
            return
        sequences = (sequence1, sequence2)
        bases = len(sequence1) + len(sequence2 or "")
        # ponytail: bounded grouping saves repeated scans at high depth. Oversize
        # reads and evicted groups are counted immediately with full multiplicity.
        if bases > 65536:
            self._count(sequences, 1)
            return
        if sequences in self.pending:
            self.pending[sequences] += 1
            self.pending.move_to_end(sequences)
            self.reused_fragments += 1
            return
        while self.pending and (len(self.pending) >= 1024 or self.pending_bases + bases > 4 * 1024 * 1024):
            self._flush_one()
        self.pending[sequences] = 1
        self.pending_bases += bases

    @property
    def metrics(self) -> dict[str, int]:
        return dict(landmark_fragments=self.fragments, landmark_scanned_fragments=self.scanned_fragments,
                    landmark_reused_fragments=self.reused_fragments, landmark_searchable_words=len(self.index))

    def rows(self, round_tolerance: float = 0.25) -> list[dict]:
        while self.pending:
            self._flush_one()
        rows = []
        for locus in self.loci:
            name = locus.locus_id
            edges = self.votes[name]
            status, distance = _solve(edges, self.min_support)
            lower, bound_molecules = _supported_bound(self.partial_spans[name], self.min_support)
            if lower is not None:
                if distance is not None and distance - self.k < lower:
                    status, distance = "conflicting_lower_bound", None
                elif status == "disconnected":
                    status = "lower_bound_only"
            if name in self.mate_conflicts:
                status, distance = "conflicting_mates", None
            if name in self.invalid or name in self.conflicts:
                status, distance = self.invalid.get(name, "repeated_or_reversed_landmark"), None
            if name in self.invalid or name in self.conflicts or name in self.mate_conflicts:
                lower, bound_molecules = None, 0
            if distance is not None and distance < self.k:
                status, distance = "overlapping_boundaries", None
            if (status == "direct_span" and self.read_end_molecules[name]
                    and self.full_word_molecules[name] < self.min_support and self.span_sequence[name] is None):
                status, distance = "read_end_sequence_disagreement", None
            bp = distance - self.k if distance is not None else None
            units = bp / repeat_unit_length(locus) if bp is not None else None
            rounded = legacy_round_repeat_count(units, round_tolerance) if units is not None else None
            arms = self.fragment_arms[name]
            interval, low, high = _fragment_interval(arms, self.fragment_bounds, self.min_support)
            if low is not None:
                if status not in {"direct_span", "conditional_chain", "disconnected", "lower_bound_only"}:
                    interval = "conflicting_evidence"
                elif (lower is not None and lower > high or
                      any(not low <= dist - self.k <= high for dist in edges.get(("left", "right"), ()))):
                    interval = "conflicting_evidence"
            rows.append(dict(locus_id=name, status=status,
                             direct_tract_bp=bp if status == "direct_span" else None,
                             direct_tract_units=units if status == "direct_span" else None,
                             direct_rounded_units=rounded if status == "direct_span" else None,
                             conditional_tract_bp=bp if status == "conditional_chain" else None,
                             conditional_tract_units=units if status == "conditional_chain" else None,
                             conditional_rounded_units=rounded if status == "conditional_chain" else None,
                             direct_molecules=sum(edges.get(("left", "right"), {}).values()),
                             informative_molecules=self.informative_molecules[name],
                             chain_min_edge_molecules=_chain_edge_support(edges) if status == "conditional_chain" else None,
                             supported_edges=sum(max(counts.values()) >= self.min_support for counts in edges.values()),
                             landmark_bp=self.k, min_molecules=self.min_support,
                             tract_lower_bound_bp=lower,
                             tract_lower_bound_units=lower / repeat_unit_length(locus) if lower is not None else None,
                             lower_bound_molecules=bound_molecules, rescued_boundary_molecules=self.rescued_molecules[name],
                             read_end_span_molecules=self.read_end_molecules[name],
                             fragment_range_status=interval, opposite_flank_pairs=arms.total(),
                             fragment_min_bp=self.fragment_bounds[0] if self.fragment_bounds else None,
                             fragment_max_bp=self.fragment_bounds[1] if self.fragment_bounds else None,
                             fragment_tract_low_bp=low, fragment_tract_high_bp=high,
                             edge_distances_bp=json.dumps({f"{a}|{b}": dict(sorted(counts.items()))
                                 for (a, b), counts in sorted(edges.items())}, separators=(",", ":"))))
        return rows


def run_landmark_distances(panel, reads, mates, database_path, output, *, k=17, min_support=3,
                           exact_boundaries=False):
    loci = read_loci(panel)
    if database_path and (Path(database_path) / "database").is_dir():
        database_path = Path(database_path) / "database"
    database = read_sequence_database(database_path, {locus.locus_id for locus in loci}) if database_path else {}
    accumulator = LandmarkAccumulator(loci, database, k=k, min_support=min_support,
                                      exact_boundaries=exact_boundaries, read_end_spans=mates is not None)
    for pair in read_fastq_pairs(reads, mates):
        accumulator.add(pair.read1.sequence, pair.read2.sequence if pair.read2 is not None else None)
    rows = accumulator.rows()
    write_tsv(rows, output, list(rows[0]))
