"""Short-read repeat length from read-pair geometry (GangSTR-style likelihood).

Used only where no locus product could be rebuilt. One likelihood over the
physical tract length L combines, per paired fragment:

* pairs anchored in both flanks: fragment length = flanks + L + offsets;
* a flank-anchored read with a pure-repeat mate: the fragment ends inside L;
* a flank-anchored read with an unanchored, non-repeat mate: it ends past L;
* reads that cross a flank into the repeat: L is at least that long;
* (optionally) pairs whose two reads are both pure repeat: their count grows
  with L, which is the only signal once L exceeds the fragment length.

Each fragment is scored conditional on the position of its flank-anchored
read, so which fragments happen to be anchored does not bias L. The library
fragment-length distribution is calibrated in the same sample from loci whose
product (and so L) is already known. Coordinates: the product is
``left flank + L + right flank``, flanks taken from one observed reference.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field
import math

import numpy as np

from .sequence import revcomp

ANCHOR_K = 21  # A read must share this many flank bases to be placed.
REPEAT_K = 15
REPEAT_MIN = 0.6  # Fraction of motif k-mers for a pure-repeat read.
REPEAT_SLACK = 2  # bp a pure-repeat read's end words may reach past the motif.
NON_REPEAT_MAX = 0.1
EPSILON = 0.02  # Weight of a misclassified/chimeric observation.
LENGTH_SIGMA = 2.0  # bp; a read enclosing the tract still has indel errors.


@dataclass
class LocusGeometry:
    locus_id: str
    left_length: int
    right_length: int
    left_index: dict[str, int]
    right_index: dict[str, int]
    motif_kmers: frozenset[str]
    left_slack: int = REPEAT_SLACK  # Plus flank bases that continue the motif.
    right_slack: int = REPEAT_SLACK


@dataclass
class LengthEstimate:
    best_bp: int
    low_bp: int
    high_bp: int | None  # None: the upper end is not bounded by the data.
    support: dict[str, int] = field(default_factory=dict)


def _kmer_positions(sequence, k):
    positions = defaultdict(set)
    for start in range(len(sequence) - k + 1):
        positions[sequence[start:start + k]].add(start)
    return positions


def _motif_kmers(motif):
    if not motif or set(motif) - set("ACGT"):
        return frozenset()
    text = motif * (REPEAT_K // len(motif) + 3)
    words = {text[start:start + REPEAT_K] for start in range(len(motif))}
    return frozenset(words | {revcomp(word) for word in words})


def _motif_run(flank, motif, *, suffix):
    """Bases of a flank end that read as a continuation of the motif."""
    text = "".join(unit * (len(flank) // len(unit) + 2) for unit in (motif, revcomp(motif)))
    for length in range(len(flank), 0, -1):
        if (flank[-length:] if suffix else flank[:length]) in text:
            return length
    return 0


def locus_geometries(loci, contexts):
    """One flank coordinate system per locus, from its most common flank lengths."""
    by_locus = defaultdict(list)
    for context in contexts:
        by_locus[context.locus_id].append(context)
    geometries = {}
    for locus in loci:
        group = by_locus.get(locus.locus_id, [])
        motif = locus.repeat_motif or next((context.repeat_motif for context in group if context.repeat_motif), "")
        motif_kmers = _motif_kmers(motif.upper())
        if not group or not motif_kmers:
            continue
        shapes = Counter((context.repeat_start, len(context.sequence) - context.repeat_end) for context in group)
        left_length, right_length = shapes.most_common(1)[0][0]
        if min(left_length, right_length) < ANCHOR_K:
            continue
        left, right = defaultdict(set), defaultdict(set)
        for context in group:
            if (context.repeat_start, len(context.sequence) - context.repeat_end) != (left_length, right_length):
                continue
            for word, starts in _kmer_positions(context.sequence[:context.repeat_start].upper(), ANCHOR_K).items():
                left[word] |= starts
            for word, starts in _kmer_positions(context.sequence[context.repeat_end:].upper(), ANCHOR_K).items():
                right[word] |= starts
        repeat_like = {word for word in set(left) | set(right)
                       if any(word[i:i + REPEAT_K] in motif_kmers for i in range(0, ANCHOR_K - REPEAT_K + 1, 3))}
        # Place a read only by words with one position, on one side, outside the repeat.
        clashes = set(left) & set(right) | {revcomp(word) for word in set(left) | set(right)} | repeat_like
        reference = next(context for context in group
                         if (context.repeat_start, len(context.sequence) - context.repeat_end) == (left_length, right_length))
        geometries[locus.locus_id] = LocusGeometry(
            locus.locus_id, left_length, right_length,
            {word: next(iter(starts)) for word, starts in left.items() if len(starts) == 1 and word not in clashes},
            {word: next(iter(starts)) for word, starts in right.items() if len(starts) == 1 and word not in clashes},
            motif_kmers,
            REPEAT_SLACK + _motif_run(reference.sequence[:left_length].upper(), motif.upper(), suffix=True),
            REPEAT_SLACK + _motif_run(reference.sequence[len(reference.sequence) - right_length:].upper(),
                                      motif.upper(), suffix=False),
        )
    return geometries


def repeat_fraction(sequence, motif_kmers):
    words = len(sequence) - REPEAT_K + 1
    if words <= 0:
        return 0.0
    return sum(sequence[i:i + REPEAT_K] in motif_kmers for i in range(words)) / words


def _end_words(sequence):
    # Three words per end tolerate one sequencing error in the terminal bases.
    last = len(sequence) - REPEAT_K
    return [sequence[i:i + REPEAT_K] for i in range(3)], [sequence[last - i:last - i + REPEAT_K] for i in range(3)]


def inside_repeat(sequence, motif_kmers):
    """Both read ends are motif, so the read lies wholly within the tract."""
    first, last = _end_words(sequence)
    return (any(word in motif_kmers for word in first) and any(word in motif_kmers for word in last)
            and repeat_fraction(sequence, motif_kmers) >= REPEAT_MIN)


def _anchor(sequence, index):
    """Coordinate of read base 0 in the flank, from the first unique word."""
    for offset in range(len(sequence) - ANCHOR_K + 1):
        position = index.get(sequence[offset:offset + ANCHOR_K])
        if position is not None:
            return position - offset
    return None


class RepeatPairCounter:
    """Count pairs whose two reads are both pure motif, per locus.

    shortcut: any genomic copy of a panel motif outside the locus also counts,
    which inflates very long estimates; mask such motifs if they occur.
    """

    def __init__(self, geometries):
        owners = defaultdict(set)
        for locus_id, geometry in geometries.items():
            for word in geometry.motif_kmers:
                owners[word].add(locus_id)
        self.owners = owners
        self.shared = {locus for loci in owners.values() if len(loci) > 1 for locus in loci}
        self.motifs = {locus_id: geometry.motif_kmers for locus_id, geometry in geometries.items()}
        self.counts = Counter()
        # Loci joined by shared motif words pool their pairs; the pool is split
        # after loci of known length take their expected share.
        self.group_of = {}
        for loci in owners.values():
            merged = frozenset(loci).union(*(self.group_of.get(locus, ()) for locus in loci))
            if len(merged) > 1:
                for locus in merged:
                    self.group_of[locus] = merged
        self.group_counts = Counter()
        # Pairs lying inside one locus's tract, kept for its candidate paths.
        self.interior = defaultdict(dict)

    def _keep_interior(self, pair, reads, limit=5000):
        """Keep a pair whose reads are both mostly one locus's motif.

        Looser than the count below, so imperfect units pass: three in ten
        sampled words in each read must belong to a motif no other locus shares.
        """
        loci = None
        for sequence in reads:
            hits, sampled = Counter(), 0
            for position in range(0, len(sequence) - REPEAT_K + 1, REPEAT_K):
                sampled += 1
                for locus_id in self.owners.get(sequence[position:position + REPEAT_K], ()):
                    hits[locus_id] += 1
            found = {locus_id for locus_id, count in hits.items()
                     if 10 * count >= 3 * sampled and locus_id not in self.shared}
            loci = found if loci is None else loci & found
            if not loci:
                return
        for locus_id in loci:
            if len(self.interior[locus_id]) < limit:
                self.interior[locus_id][pair.molecule_id] = pair

    def add(self, pair):
        if pair.read2 is None:
            return
        self._keep_interior(pair, (pair.read1.sequence.upper(), pair.read2.sequence.upper()))
        candidates = None
        for read in (pair.read1, pair.read2):
            for words in _end_words(read.sequence.upper()):
                loci = set().union(*(self.owners.get(word, ()) for word in words))
                candidates = loci if candidates is None else candidates & loci
                if not candidates:
                    return
        for locus_id in candidates - self.shared:
            if all(inside_repeat(read.sequence.upper(), self.motifs[locus_id]) for read in (pair.read1, pair.read2)):
                self.counts[locus_id] += 1
        groups = {self.group_of[locus_id] for locus_id in candidates & self.shared}
        for group in groups:
            if any(all(inside_repeat(read.sequence.upper(), self.motifs[locus_id]) for read in (pair.read1, pair.read2))
                   for locus_id in candidates & group):
                self.group_counts[group] += 1


def _orient(read, geometry):
    """(placement, sequence along the locus) for a read, trying both strands."""
    for strand, sequence in ((1, read.sequence.upper()), (-1, revcomp(read.sequence.upper()))):
        left, right = _anchor(sequence, geometry.left_index), _anchor(sequence, geometry.right_index)
        if left is not None or right is not None:
            return strand, sequence, left, right
    return 0, read.sequence.upper(), None, None


def fragment_terms(pair, geometry):
    """Likelihood terms for one fragment; see the module docstring for classes.

    Terms (F = fragment length, L = tract length):
      ("point", c, k)              F = c + k*L
      ("range", c0, k0, c1, k1)    F in [c0 + k0*L, c1 + k1*L] (c1 may be inf)
      ("given", c0, k0, c1, k1, n0, nk0, n1, nk1)
                                   the range, conditional on F not in the n-range
      ("given_point", c, k, n0, nk0, n1, nk1)   likewise for a point
      ("min", m)                   L >= m
      ("length", v)                L = v (a read enclosing the tract)
    Returns (terms, kind, anchored): kind names the fragment class and anchored
    is (left read in the left flank, right read in the right flank).
    """
    lf, rf, j = geometry.left_length, geometry.right_length, ANCHOR_K
    dl, dr = geometry.left_slack, geometry.right_slack
    reads = [read for read in (pair.read1, pair.read2) if read is not None]
    placed = [_orient(read, geometry) for read in reads]
    # Forward-strand read = left end of the fragment, reverse = right end.
    forward = next((item for item in placed if item[0] == 1), None)
    reverse = next((item for item in placed if item[0] == -1), None)
    unplaced = [read for read, item in zip(reads, placed) if item[0] == 0]
    mate = unplaced[0].sequence.upper() if unplaced else None
    terms = []

    def read_constraints(item):
        _strand, sequence, left, right = item
        if left is not None and right is not None:
            terms.append(("length", left - right - lf))
        elif left is not None and left + len(sequence) - lf >= j:
            terms.append(("min", left + len(sequence) - lf - j + 1))
        elif right is not None and right < 0 and -right >= j:
            terms.append(("min", -right - j + 1))

    def layout(oriented):
        """Where an unplaced read lies, read along the locus strand."""
        first, last = _end_words(oriented)
        starts, ends = (any(word in geometry.motif_kmers for word in words) for words in (first, last))
        fraction = repeat_fraction(oriented, geometry.motif_kmers)
        if starts and ends and fraction >= REPEAT_MIN:
            return "repeat"
        if fraction <= NON_REPEAT_MAX:
            return "other"
        # Crosses one tract boundary but shares < ANCHOR_K bases with that flank.
        return "repeat_flank" if starts and not ends else "flank_repeat" if ends and not starts else None

    if forward is not None and forward[2] is not None:
        s = forward[2]  # Absolute start of the fragment.
        read_constraints(forward)
        if forward[3] is not None:
            return terms, "enclosing", (True, reverse is not None and reverse[3] is not None)
        right_anchored = reverse is not None and reverse[3] is not None
        if reverse is not None:
            read_constraints(reverse)
            r = len(reverse[1])
            if reverse[3] is not None and reverse[2] is None:
                terms.append(("point", lf + reverse[3] + r - s, 1))
                return terms, "spanning", (True, True)
            if reverse[3] is None:
                # Both reads in the left flank: no L, but the fragment length is
                # an outcome; dropping it would bias the calibration upwards.
                terms.append(("point", reverse[2] + r - s, 0))
                return terms, "flank", (True, False)
            # The right read encloses the tract: its own length term plus F.
            terms.append(("point", reverse[2] + r - s, 0))
            return terms, "enclosing", (True, right_anchored)
        if mate is not None:
            # The right-end mate reads along the locus strand once reversed.
            r, kind = len(mate), layout(revcomp(mate))
            if kind == "repeat":
                terms.append(("range", lf - dl + r - s, 0, lf + dr - s, 1))
            elif kind == "repeat_flank":
                terms += [("range", lf + 1 - s, 1, lf + j - 1 + dr - s, 1), ("min", r - j + 1 - dr)]
            elif kind == "flank_repeat":
                terms += [("range", lf - j + 1 - dl + r - s, 0, lf - 1 + r - s, 0), ("min", r - j + 1 - dl)]
            elif kind == "other":
                terms.append(("range", lf + rf - j + 1 + r - s, 1, math.inf, 0))
            return terms, kind or "ambiguous", (True, False)
        return terms, "single", (True, False)
    if reverse is not None and reverse[3] is not None:
        read_constraints(reverse)
        end = reverse[3] + len(reverse[1])  # Fragment end, relative to the right flank.
        if reverse[2] is not None:
            return terms, "enclosing", (False, True)
        # Conditional on the left read not being anchored in the left flank.
        excluded = (end + j, 1, lf + end + (len(forward[1]) if forward else len(mate or "")) - j, 1)
        if forward is not None:
            read_constraints(forward)
            if forward[3] is not None:
                terms.append(("given_point", end - forward[3], 0, *excluded))
            return terms, "flank", (False, True)
        if mate is None:
            return terms, "single", (False, True)
        r = len(mate)
        kind = layout(mate)
        if kind == "repeat":
            terms.append(("given", end + r - dr, 0, end + dl, 1, *excluded))
        elif kind == "flank_repeat":
            terms += [("given", end + 1 - dl, 1, end + j - 1, 1, *excluded), ("min", r - j + 1 - dl)]
        elif kind == "repeat_flank":
            terms += [("given", end + r - j + 1 - dr, 0, end + r - 1, 0, *excluded), ("min", r - j + 1 - dr)]
        elif kind == "other":
            terms.append(("given", lf + end - j + 1 + r, 1, math.inf, 0, *excluded))
        return terms, kind or "ambiguous", (False, True)
    return [], "unplaced", (False, False)


def _normal_cdf(z):
    # Abramowitz & Stegun 7.1.26 (|error| < 1.5e-7); EPSILON floors the tails.
    x = np.abs(z) / math.sqrt(2)
    t = 1 / (1 + 0.3275911 * x)
    poly = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))))
    tail = 0.5 * poly * np.exp(-x * x)
    return np.where(z >= 0, 1 - tail, tail)


def _range_probability(low, high, mu, sigma):
    upper = np.where(np.isinf(high), 1.0, _normal_cdf((high - mu) / sigma))
    return np.clip(upper - _normal_cdf((low - mu) / sigma), 0.0, 1.0)


def prepare(terms):
    by_kind = defaultdict(list)
    for kind, *values in terms:
        by_kind[kind].append(values)
    return {kind: np.asarray(values, dtype=float).T for kind, values in by_kind.items()}


def log_likelihood(terms, lengths, mu, sigma):
    """Sum of term log-likelihoods for each tract length in ``lengths``."""
    by_kind = terms if isinstance(terms, dict) else prepare(terms)
    lengths = np.asarray(lengths, dtype=float)[:, None]
    total = np.zeros(lengths.shape[0])
    if "point" in by_kind:
        c, k = by_kind["point"]
        z = (c + k * lengths - mu) / sigma
        density = np.exp(-0.5 * z * z) / (sigma * math.sqrt(2 * math.pi))
        total += np.log((1 - EPSILON) * density + EPSILON / 1000).sum(axis=1)
    if "range" in by_kind:
        c0, k0, c1, k1 = by_kind["range"]
        probability = _range_probability(c0 + k0 * lengths, c1 + k1 * lengths, mu, sigma)
        total += np.log((1 - EPSILON) * probability + EPSILON * 0.01).sum(axis=1)
    if "given_point" in by_kind:
        c, k, n0, nk0, n1, nk1 = by_kind["given_point"]
        z = (c + k * lengths - mu) / sigma
        density = np.exp(-0.5 * z * z) / (sigma * math.sqrt(2 * math.pi))
        allowed = 1 - _range_probability(n0 + nk0 * lengths, n1 + nk1 * lengths, mu, sigma)
        total += np.log((1 - EPSILON) * np.minimum(density / np.maximum(allowed, 1e-300), 1.0)
                        + EPSILON / 1000).sum(axis=1)
    if "given" in by_kind:
        c0, k0, c1, k1, n0, nk0, n1, nk1 = by_kind["given"]
        probability = _range_probability(c0 + k0 * lengths, c1 + k1 * lengths, mu, sigma)
        allowed = 1 - _range_probability(n0 + nk0 * lengths, n1 + nk1 * lengths, mu, sigma)
        conditional = np.minimum(1.0, probability / np.maximum(allowed, 1e-300))
        total += np.log((1 - EPSILON) * conditional + EPSILON * 0.01).sum(axis=1)
    if "min" in by_kind:
        minimum = by_kind["min"]
        total += np.where(lengths >= minimum, math.log(1 - EPSILON), math.log(EPSILON)).sum(axis=1)
    if "length" in by_kind:
        value = by_kind["length"]
        z = (lengths - value) / LENGTH_SIGMA
        density = np.exp(-0.5 * z * z) / (LENGTH_SIGMA * math.sqrt(2 * math.pi))
        total += np.log((1 - EPSILON) * density + EPSILON / 1000).sum(axis=1)
    return total


def _fixed(terms, length):
    """Substitute a known L so a term depends only on the library."""
    fixed = []
    for kind, *values in terms:
        if kind == "point":
            fixed.append(("point", values[0] + values[1] * length, 0))
        elif kind == "range":
            c0, k0, c1, k1 = values
            fixed.append((kind, c0 + k0 * length, 0, c1 + k1 * length, 0))
        elif kind == "given_point":
            c, k, n0, nk0, n1, nk1 = values
            fixed.append((kind, c + k * length, 0, n0 + nk0 * length, 0, n1 + nk1 * length, 0))
        elif kind == "given":
            c0, k0, c1, k1, n0, nk0, n1, nk1 = values
            fixed.append((kind, c0 + k0 * length, 0, c1 + k1 * length, 0,
                          n0 + nk0 * length, 0, n1 + nk1 * length, 0))
    return fixed


def calibrate_fragment_length(known_terms, minimum_spanning=20):
    """Fit the library's normal fragment length from loci with known L."""
    if sum(term[0] == "point" for term in known_terms) < minimum_spanning:
        return None
    terms, zero = prepare(known_terms), [0.0]

    def best(mus, sigmas):
        scores = {(mu, sigma): log_likelihood(terms, zero, mu, sigma)[0] for mu in mus for sigma in sigmas}
        return max(scores, key=scores.get)

    mu, sigma = best(range(50, 1501, 20), range(5, 401, 20))
    return best(np.arange(max(20, mu - 20), mu + 21, 2), np.arange(max(2, sigma - 20), sigma + 21, 2))


def repeat_pair_positions(lengths, mu, sigma, slack):
    """Expected fragment start positions with both reads inside a tract of each length."""
    lengths = np.atleast_1d(np.asarray(lengths, dtype=float))
    sizes = np.arange(max(1, int(mu - 5 * sigma)), int(mu + 5 * sigma) + 1)
    weights = np.exp(-0.5 * ((sizes - mu) / sigma) ** 2)
    weights /= weights.sum()
    return (np.maximum(0, lengths[:, None] + slack - sizes[None, :] + 1) * weights).sum(axis=1)


def tract_log_likelihood(terms, lengths, mu, sigma, repeat_pairs=None, anchored=0, windows=0,
                         slack=2 * REPEAT_SLACK):
    """Log likelihood of each tract length: fragment terms plus the pure-repeat pair count.

    ``repeat_pairs`` counts pairs with both reads inside the tract. ``anchored``
    flank-anchored reads over ``windows`` anchorable positions measure the
    fragment start rate; together they bound tracts longer than a fragment.
    """
    rate = anchored / windows if anchored and windows else 0
    lengths = np.atleast_1d(np.asarray(lengths, dtype=float))
    score = log_likelihood(terms, lengths, mu, sigma)
    if repeat_pairs is not None and rate:
        # Pairs with both reads inside the tract: Poisson in the start positions
        # available to them. 0.5 pairs of background tolerate stray copies.
        positions = repeat_pair_positions(lengths, mu, sigma, slack) + 0.5 / rate
        # Poisson count with a Gamma-distributed rate (from anchored reads):
        # negative binomial, so a noisily measured coverage widens the interval.
        score += repeat_pairs * np.log(positions) - (repeat_pairs + anchored) * np.log(windows + positions)
    return score


def depth_log_likelihood(lengths, rate, mu, sigma, slack=2 * REPEAT_SLACK, interior_scored=True, pooled_pairs=None):
    """Depth evidence for candidate tract lengths, to add to per-fragment placement scores.

    Fragments start at ``rate`` per base. Scoring every way a fragment fits a
    candidate rewards longer tracts, so each base of tract is charged the
    fragments it should have produced (the Poisson exposure term).
    ``interior_scored`` says pairs lying wholly inside the tract were among the
    scored fragments. When they could not be kept (a motif shared between
    loci), their positions are not charged; ``pooled_pairs``, this locus's
    share of the pooled count, is scored instead.
    """
    lengths = np.atleast_1d(np.asarray(lengths, dtype=float))
    if not rate:
        return np.zeros(len(lengths))
    if interior_scored:
        return -rate * lengths
    positions = repeat_pair_positions(lengths, mu, sigma, slack)
    score = -rate * (lengths - positions)
    if pooled_pairs is not None:
        score += pooled_pairs * np.log(positions + 0.5 / rate) - rate * positions
    return score


def estimate_tract(terms, mu, sigma, repeat_pairs=None, anchored=0, windows=0, slack=2 * REPEAT_SLACK):
    """Most likely tract length and its 95% interval on a 1 bp grid."""
    rate = anchored / windows if anchored and windows else 0
    minimum = max([term[1] for term in terms if term[0] == "min"] + [0])
    maximum = int(max(400, minimum + mu + 4 * sigma, 3 * (mu + 4 * sigma)))
    if repeat_pairs and rate:
        maximum = int(max(maximum, 3 * (repeat_pairs / rate + mu + 4 * sigma)))
    maximum = min(maximum, 30000)
    lengths = np.arange(0, maximum + 1)
    score = tract_log_likelihood(terms, lengths, mu, sigma, repeat_pairs, anchored, windows, slack)
    # 95% likelihood-ratio interval: unlike a posterior interval it does not
    # depend on how far a flat (unbounded) likelihood is allowed to extend.
    kept = lengths[score >= score.max() - 1.92]
    open_ended = kept.max() >= 0.9 * maximum
    return LengthEstimate(int(lengths[np.argmax(score)]), int(kept.min()), None if open_ended else int(kept.max()))


def estimate_repeat_lengths(geometries, pools, known_lengths, repeat_counter=None, scorers=None):
    """Estimate L for every geometry locus not in ``known_lengths``.

    ``pools`` maps locus IDs to recruited fragments; ``known_lengths`` maps
    called loci to their tract length, which calibrates the library.
    Returns ``(estimates, library)``; library is ``(mu, sigma)`` or None.
    ``scorers``, when given, is filled with one function per estimated locus,
    ``(tract lengths, one_genome=True) -> depth_log_likelihood`` for candidate
    paths. With ``one_genome`` false it returns only the exposure charge, which
    a mixture weighs by each strain's share. ``scorers[None]`` is the sample's
    fragment start rate, for loci that were not estimated here.
    """
    per_locus, support, lengths, anchored = {}, {}, [], {}
    for locus_id, geometry in geometries.items():
        terms, kinds, anchored[locus_id] = [], Counter(), 0
        for fragment in pools.get(locus_id, {}).values():
            if fragment.source != "flank_seed":
                continue  # Only original FASTQ orientation fixes the fragment geometry.
            lengths.extend(len(read.sequence) for read in (fragment.pair.read1, fragment.pair.read2) if read)
            fragment_terms_, kind, sides = fragment_terms(fragment.pair, geometry)
            terms.extend(fragment_terms_)
            anchored[locus_id] += sum(sides)
            kinds[kind] += 1
        per_locus[locus_id] = terms
        support[locus_id] = dict(kinds)
    read_length = int(np.median(lengths)) if lengths else 0
    # Fragment starts per base, pooled over loci present in the sample (one
    # genome has near-even coverage). A read is anchored when it shares
    # ANCHOR_K bases with a flank.
    present = [locus_id for locus_id, count in anchored.items() if count]
    windows = sum(geometries[locus_id].left_length + geometries[locus_id].right_length
                  + 2 * (read_length - 2 * ANCHOR_K + 1) for locus_id in present)
    library = calibrate_fragment_length(
        [term for locus_id, length in known_lengths.items() if locus_id in per_locus
         for term in _fixed(per_locus[locus_id], length)])
    estimates = {}
    if library is None:
        return estimates, None
    mu, sigma = map(float, library)
    total_anchored = sum(anchored.values())
    rate = total_anchored / windows if total_anchored and windows else 0
    if scorers is not None:
        scorers[None] = rate

    def slack(locus_id):
        return geometries[locus_id].left_slack + geometries[locus_id].right_slack

    def estimate(locus_id, pairs, note=""):
        if scorers is not None:
            kept = repeat_counter is not None and locus_id not in repeat_counter.shared
            scorers[locus_id] = lambda lengths, one_genome=True: depth_log_likelihood(
                lengths, rate, mu, sigma, slack(locus_id), kept, pairs if one_genome else None)
        result = estimate_tract(per_locus[locus_id], mu, sigma, pairs, total_anchored, windows, slack(locus_id))
        result.support = {**support[locus_id], "repeat_pairs": round(pairs) if pairs is not None else "",
                          "pair_note": note}
        estimates[locus_id] = result

    unresolved = [locus_id for locus_id, terms in per_locus.items() if locus_id not in known_lengths and terms]
    for locus_id in unresolved:
        if repeat_counter is not None and locus_id not in repeat_counter.shared:
            estimate(locus_id, repeat_counter.counts.get(locus_id, 0))
        else:
            estimate(locus_id, None)
    if repeat_counter is None or not rate:
        return estimates, (mu, sigma)
    for group, count in repeat_counter.group_counts.items():
        # Loci of known or bounded length take their expected share of the
        # group's pairs; loci bounded only below split what remains equally.
        open_loci = [locus_id for locus_id in unresolved if locus_id in group and estimates[locus_id].high_bp is None]
        if not open_loci:
            continue
        expected = sum(rate * repeat_pair_positions(length, mu, sigma, slack(locus_id))[0]
                       for locus_id, length in known_lengths.items() if locus_id in group and locus_id in geometries)
        expected += sum(rate * repeat_pair_positions(estimates[locus_id].best_bp, mu, sigma, slack(locus_id))[0]
                        for locus_id in unresolved if locus_id in group and locus_id not in open_loci)
        share = max(0.0, count - expected) / len(open_loci)
        note = (f" (motif shared by {len(group)} loci: {count} pooled pairs, {expected:.0f} expected from "
                f"resolved loci" + (f", rest split equally over {len(open_loci)} unresolved loci)"
                                    if len(open_loci) > 1 else ")"))
        for locus_id in open_loci:
            lower = estimates[locus_id].low_bp
            estimate(locus_id, share, note)
            if len(open_loci) > 1:
                # The split is unknown: the interval runs from no pairs at all to
                # every remaining pair at this locus.
                upper = estimate_tract(per_locus[locus_id], mu, sigma, max(0.0, count - expected),
                                       total_anchored, windows, slack(locus_id)).high_bp
                estimates[locus_id].low_bp = min(lower, estimates[locus_id].low_bp)
                estimates[locus_id].high_bp = None if upper is None else max(upper, estimates[locus_id].high_bp or 0)
    return estimates, (mu, sigma)
