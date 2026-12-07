# Allele calling and profiles

## How a FASTQ count is made

FASTQ and assembly counts use one sizing rule. An assembly supplies a
primer-to-primer product from its contigs; a FASTQ sample rebuilds one from its
reads. Either way the product goes through Sassy PCR, the MLVA_finder
product-size formula (configured primer lengths, so primer indels do not shift
the size), the 100-repeat ceiling and `--assembly-round-tolerance` rounding.

For each FASTQ locus the product is the first of these with at least
`--min-depth` supporting molecules (`--short-min-informative-molecules` for
Illumina; default 3):

1. A POA consensus of complete products (reads or merged pairs containing both
   primers) whose measured allele is within one repeat unit of the most common
   one.
2. A short-read local assembly of the locus's recruited fragments.
3. A POA consensus of mapped locus windows, which corrects primer-site read
   errors.

Two mates and repeated reference alignments count as one molecule. A molecule
whose own measurements disagree contributes no allele. Measured alleles outside
the reference catalog, including half alleles, are kept.

## Status logic

| Status | Rule |
| --- | --- |
| `PASS` | Product rebuilt with at least `--min-depth` molecules (`--short-min-informative-molecules` for Illumina) and sized by the assembly caller. |
| `LOW_DEPTH` | Product rebuilt from fewer molecules. The count is reported; `call_confidence` is `low`. |
| `OUT_OF_RANGE` | Product rebuilt but outside the panel's assembly PCR size bounds; sized directly from its primers. |
| `AMBIGUOUS` | The locus shares primers and flanks with another, so its reads fit both equally; the product rebuilt from them is reported for each. |
| `ESTIMATED` | No single product. The most likely count from the first source that gives one: a read spanning both flank landmarks, candidate paths through the locus graph scored against the reads (short reads), the read-pair length model (paired reads), a landmark chain or fragment range, then the reference-allele likelihood (or the measured tract lower bound). `estimation_method` names the source; `repeat_interval_low`/`repeat_interval_high` give the interval where one exists. |
| `NOT_FOUND` | No reads at the locus. |

A locus has one count: the majority product, or for short-read metagenomes the
allele with the largest share of the fitted mixture
([Illumina workflow](../workflows/illumina.md#mixtures-of-strains)). Other
alleles appear in `secondary_alleles` and `allele_distribution`, and
`mixture_status` is `MIXED` when the mixture step found more than one. For a
product call, `allele_confidence` is the share of complete-product molecules at
the called allele: an observed fraction, not a calibrated probability. Reference
classification separately uses isolate support or mixture EM according to
`--sample-mode`.

`landmark_distances.tsv` reports physical tract lengths from landmark words. It
never overrides a rebuilt product, but can supply an `ESTIMATED` count for a
locus with none. [Landmark evidence](../workflows/landmark-distances.md)

Missing data are never zero-filled. `presence_support` records detected
molecules and `molecule_support` records molecules supporting the product.

## Fingerprints

`mlva_fingerprint.tsv` contains one row with one column per panel locus.
`mlva_fingerprint_probabilistic.tsv` contains long-form repeat counts and
posterior values.
Every reported FASTQ count populates the fingerprint, including `LOW_DEPTH` and
`ESTIMATED` ones; only loci with no count stay blank. Filter on `status` or
`call_confidence` to keep `PASS` counts only. The HTML report presents every
panel locus with its status.

Assembly calls use the same fingerprint shape and historical integer/half-unit
rounding convention. Product selection follows the MLVA_finder-compatible rule
described in the assembly workflow. Optional FASTQ/BAM mapping reports depth
for the selected product but does not choose a different product or alter its
size-derived repeat count; the assembly call confidence is therefore `1.0`.

## Profile matching

For every profile and every locus with both a called and expected value,
mlvamaps calculates the absolute repeat-count difference. Exact values count as
matches; nonzero values contribute to distance and appear in
`mismatched_loci`. Both workflows rank by this distance and matched-locus count;
FASTQ probabilities only break otherwise equal matches. Unobserved loci are
not imputed.

Let \(q_\ell\) be the query repeat count at locus \(\ell\), \(p_\ell\) the
profile repeat count, and
\(C(q,p)=\{\ell:q_\ell\text{ and }p_\ell\text{ are both observed}\}\).
The reported MLVA distance is the Manhattan (L1) distance on repeat counts:

```latex
D_{\mathrm{MLVA}}(q,p)
  = \sum_{\ell \in C(q,p)} \left|q_\ell-p_\ell\right|.
```

A one-repeat disagreement therefore contributes 1, while a half-repeat
disagreement contributes 0.5. Missing loci do not contribute a zero or a
penalty; they are listed in `uncompared_loci`. For that reason, distance should
be interpreted together with `compared_loci` and `recovered_loci`.

The exact-match confidence reported alongside distance is:

```latex
\operatorname{confidence}(q,p)
  = \frac{\sum_{\ell \in C(q,p)}
      \mathbf{1}\!\left[q_\ell=p_\ell\right]}
    {|C(q,p)|}.
```

When per-locus allele distributions are available (for FASTQ, the observed
allele shares in `allele_distribution`), mlvamaps also
calculates the mean negative log likelihood over the subset \(S\) of compared
loci that have a distribution.

```latex
\overline{\operatorname{NLL}}(q,p)
  = -\frac{1}{|S|}
      \sum_{\ell \in S}
      \log\!\left(\max(P_\ell(p_\ell),10^{-9})\right).
```

Profiles are ranked by distance ascending, exact matching loci descending and
mean NLL ascending when available. Equal scores share a rank, with profile ID
providing a stable display order. Only a unique closest profile is marked
`is_best_match=yes`. `match_status` records `FULL_MATCH`, `PARTIAL_MATCH`,
`MISMATCH` or `NO_OVERLAP`. Profiles with zero comparable loci have blank
distance and rank. The `confidence` column gives the fraction of compared loci
that match. A value of 1 can describe a single compared locus.

`profile_matches.tsv` contains every ranked reference match. The `match_type`
column distinguishes direct `mlva_profile` comparisons from
`mapping_reference` matches produced by `--database`; the latter retain their
combined SNP/repeat marker fields from the HTML report. Direct profile rows
include aggregate comparison fields and compact per-locus allele vectors.
`profile_match_loci.tsv` expands those comparisons to one machine-readable row
per profile and locus.

Profiles from different panels or repeat-number conventions should not be
compared without a documented conversion.
