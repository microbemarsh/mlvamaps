# Mapping-based VNTR classification and profile trees

`mlvamaps call --database DB` uses original alignment evidence for reference
classification. It does not average the nearest reference distances within a
taxon. The mixture calculation is inspired by
[Emu's alignment-likelihood and EM approach](https://github.com/treangenlab/emu),
with a separate VNTR repeat-length term and molecule-level accounting.
This is an independent implementation using existing NumPy, minimap2, pysam,
and parasail dependencies; installing Emu is unnecessary.

## Evidence and scoring

Read inputs are mapped competitively to **observed reference amplicons**.
FASTQ allele calling and reference classification reuse this same mapping,
including competing sequence backgrounds. Measured molecule repeat counts
are passed to classification alongside the original alignments; reference
sequences are not substituted for read observations.
Identical observed locus sequences share one mapping target and retain all
reference IDs. The classifier requests secondary competitors up to the number
of targets, with minimap2's secondary score-ratio filter disabled; candidates
that the mapper does not report are not assumed to have a measured alignment.

For assemblies, Sassy-backed in silico PCR recovers primer-oriented products.
The selected observed products are aligned end-to-end to corresponding reference
loci with Parasail. Each product contributes one locus observation. The reported
repeat-count tables remain unchanged; reference-relative mismatch counts, CIGARs
and repeat differences are retained in `assembly_reference_evidence.tsv`, with
query sequences in `query_amplicons.fasta`, under `classification/`.

FASTQ classification scores the molecules that allele calling recruited to a
locus (90% identity and 21 aligned flank bases). A read is scored at a locus
when, on at least one of its references, it aligns six bases outside the repeat
and aligns more bases than it leaves clipped where the reference still had
sequence. A read that only shares a short stretch with a locus came from
elsewhere in the genome and is not evidence about the locus's references.

The repeat interval of an observed product comes from the panel's flank
sequences when it has them. A panel that gives only the repeat-unit length,
expected product size and nominal units keeps the nominal product's flank
lengths in every observed product; the repeat takes the rest, so alleles of
different lengths differ in the repeat and not in the flanks.

For each retained alignment:

- Mismatches, including repeat substitutions, and indels outside the repeat
  interval contribute sequence-error terms. Error rates are estimated from the
  best alignment per read using pseudocounts, not from MAPQ. They are credited
  only up to a ceiling on total per-base error for the input type: 0.1% for
  assemblies, 0.5% for Illumina and HiFi, 5% for accurate ONT (`ont-hq`) and
  15% for noisy ONT (`ont`). Differences beyond the ceiling count against the
  reference instead of being explained away as sequencing error.
- Read bases clipped where a reference still had sequence are unexplained by
  that reference. It is penalized for each such base beyond the fewest that
  any reference of the locus leaves.
- The net indel length inside the repeat interval is excluded from the sequence-gap term; opposing indels with no net length change still contribute sequence errors.
  The net repeat-length difference contributes
  `-abs(repeat_delta) / classification_repeat_scale` to the log score. This
  also holds for a read that ends inside the repeat: the units it shows beyond
  those a reference holds are a lower bound on their difference.
- A reference of another repeat length aligns the read with a gap, and the
  gap can swallow the read's own errors. Inside the repeat, such a reference
  is scored no better than the best reference that fits the read without a
  gap of half a unit or more. When no reference has the read's repeat length,
  the scores are left as aligned.
- When independent molecule measurement resolves the count, its difference
  from the reference allele replaces the alignment-derived repeat delta. This
  also lets a resolved merged fragment inform classification when each mate
  covers only part of the repeat. Partial coverage and paired geometry alone
  do not establish repeat length.
- Both mates contribute sequence evidence, but their repeat-length disagreement
  is scored once per molecule. Duplicate alignments do not add observations.
  Molecules tied between different loci are excluded rather than counted twice.

For an isolate, scores are summed across observations **for the same reference**.
Each molecule receives weight `min(locus_depth, 20) / locus_depth`, limiting a
single deep locus to twenty effective observations. References with identical
likelihood columns share one component and one prior. A softmax of the summed
scores gives the relative model weights; indistinguishable references spanning
different taxa remain taxonomically ambiguous.

`--sample-mode metagenome` runs weighted EM over those components. One component
fraction is shared across loci. EM alternates normalized molecule assignments
and fraction updates until fractions change by less than `1e-8`, with a limit
of 500 iterations. The fit counts as converged once its last iteration improves
the objective by less than `1e-6` per effective molecule; small fractions
shared among near-identical references keep draining slowly after that. The
objective history and convergence status are recorded.
These depth-capped fractions describe the retained marker evidence; they are
**not estimates of organism abundance** without a locus sampling/copy-number
model. The historical default sample mode remains `metagenome`; use
`--sample-mode isolate` when one source is expected. Assemblies use isolate mode.

An explicit unclassified component reads each molecule as coming from a
sequence 5% diverged, per base, from its best-scoring reference. Relative to
that reference's alignment, each error costs `log(1 + 0.05 / error_rate)` less
and the aligned bases cost `max(4, 0.05 * aligned_bases)` more; repeat-length
and clipping penalties do not apply. A molecule is therefore unclassified when
its errors are too dense for the credited error rate (about 1.5% of bases for
Illumina-quality reads, about 4% at a 2% error rate), or when every reference
differs from it by more repeat units than the aligned-base cost left after its
errors: 7.5 units for an error-free 150-base read at the default repeat scale.

An unreported reference alignment receives the molecule's lowest reported
score minus eight, and no reference scores a molecule lower than eight below
its unclassified score: one poorly explained molecule costs a reference no more
than a missing locus. These are provisional background/floor settings, not
calibrated novel-taxon probabilities. In simulated Illumina isolates, a strain
1% diverged from its closest reference was still attributed to it, 2% left 30%
of the molecules unclassified in metagenome mode, and 3% left 78%. Noisy long
reads separate near neighbours less sharply. The error-rate pseudocounts are
100 matches and one of each error class; each class is at least `1e-4`.

## Coverage and interpretation

Low depth does not impose a new recovery-fraction requirement. Informative
sequence evidence can support a closest taxon without a resolved repeat count.
The optional missing-locus heuristic requires three informative molecules at
80% of panel loci, then applies eight penalty units for an undetected query
locus recorded in that reference. A locus detected by the shared mapping is
not penalized even if the allele caller had no call. The penalty is subtracted
once from each reference's joint log score; in mixture mode it is distributed
across the weighted observations. It is not evidence of confirmed absence.

Identification follows the highest-ranked **reference group**, using exactly the
same order and support as `mapping_reference_matches.tsv`. Support is never
summed across a species to choose the identification. The `assignment` names the taxon of the
highest-ranked reference group, with its reference IDs retained separately for
traceability. Groups spanning multiple taxa are explicitly ambiguous; missing
metadata do not produce an invented taxon call. Reference identification works without
taxon metadata. The evidence table has one row per reference group.

A model-supported unique reference requires support of at least 0.9, convergence,
at least two catalog references for comparison, and two observed loci by default
(`--taxon-min-loci` overrides the locus count). A strongly supported group of
indistinguishable references is `AMBIGUOUS_REFERENCES`, even when all its members
have the same taxon label. Multiple reference groups with at least 0.05 fraction
in metagenome mode are `MIXED_REFERENCES`, including mixtures within one species;
the headline names the taxon of the highest-ranked group, with other components listed
in the evidence table. Below the support requirement the closest group remains
visible as `CLOSEST_REFERENCE_LOW_CONFIDENCE`. No observations produce
`INSUFFICIENT_EVIDENCE` and an unresolved assignment.

These are model summaries, not calibrated identification probabilities. Mixtures
of distant VNTR loci can also be indistinguishable from an unrepresented mosaic
profile without molecule linkage. The unclassified fraction measures the explicit
background component; ambiguity between named references is represented by the
listed equivalent IDs. Unmapped input reads are outside the fitted matrix.

Distance-based ranking, phylogenetic placement, and calibrated target testing
are not part of the typing workflow.

## Newick trees for MYOGA

Classification and profile similarity answer different questions. EM mixture
fractions and query likelihoods are not symmetric sample-to-sample distances.
They are therefore **not used to construct the tree**.

Each classified sample with at least two numeric, nonmixed repeat calls can
produce `classification/mlva_profiles.tree`. It is a neighbor-joining Newick
tree, using the existing implementation, for the query and up to twenty ranked
reference profiles complete at every selected query locus. All pairs use that
same locus set. Branch-length units are mean absolute repeat-count differences.
Missing calls are not imputed to zero; a status table explains when no tree can
be written. Matching metadata and the distance matrix are also exported.

This is a **phenetic MLVA profile-similarity tree**, not an inferred evolutionary
phylogeny, transmission tree, or time-scaled genealogy. Use it within comparable
panels and taxonomic groups. Repeated profile changes need not imply common
ancestry, and classification rank is not a tree branch length.

For comparing many samples, reuse the existing export rather than rebuilding
reference phylogenies:

```bash
mlvamaps export-myoga --results results/ --metadata metadata.tsv \
  --metadata-id sample_id --distance repeat \
  --min-pairwise-loci 3 --min-pairwise-fraction 0.8 -o myoga_mlva/
```

This writes `mlva_nj.tree` and `mlva_metadata.tsv`, plus matrices, overlap and
exclusion tables. The three-locus/80% example is adjustable to the panel. Low
coverage classification can remain available even when the evidence is too
sparse for a meaningful profile tree. Unlike the per-sample tree, the multi-sample
export uses shared calls per pair and explicitly removes unsupported overlaps.
The `.tree` files are Newick; MYOGA versions may additionally require a GGR
file or a tree-only import mode. No synthetic Parsnp/GGR data is invented.

MAFFT, RAxML-NG and EPA-ng are not required for mapping classification or these
repeat-profile trees. Reference builds and typing do not invoke sequence-tree tools.

## Validation and limits

Regression tests cover repeat-length-only differences, sequence errors,
partially observed repeats, paired molecules, duplicate references, cross-locus
ambiguity, a monotone EM objective, no-match evidence and Newick output. They
also cover repeat-length gaps that hide read errors, reads that only share a
short stretch with a locus, single outlier molecules and the error ceiling. An
optional real-minimap2 test checks synthetic isolates at one and three molecules
per locus and a known 70:30 mixture. These checks verify implementation behavior;
they do not replace held-out, taxon-specific validation across sequencing
technologies, missing-reference scenarios and uneven locus recovery.

The likelihood matrix is currently dense, like the existing alignment evidence
path. Large catalogs/high-depth inputs can require substantial memory. Held-out validation on representative data is still required.

Manifest batches with only legacy classification outputs are rerun with the new classifier. Use `--force` when changing settings on already completed mapping-classification results.
