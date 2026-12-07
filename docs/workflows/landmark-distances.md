# Measuring repeat tracts with FASTQ landmark distances

`mlvamaps call` writes `landmark_distances.tsv` for every short- and long-read
FASTQ sample. The table never overrides a rebuilt product: counts come first
from a product sized by the assembly caller ([FASTQ workflow](fastq.md)), which
keeps them on the assembly's scale. Where no product could be rebuilt, a
landmark span, chain or fragment range can supply an `ESTIMATED` count.
The standalone command below measures the same distances on raw input.

```bash
mlvamaps landmark-distances -p reference_build/reference_panel.tsv --database reference_build \
  -i sample_R1.fastq.gz --mates sample_R2.fastq.gz -o sample.short.landmarks.tsv
mlvamaps landmark-distances -p reference_build/reference_panel.tsv --database reference_build \
  -i sample.long.fastq.gz -o sample.long.landmarks.tsv
```

The panel must specify the sequences adjoining both repeat boundaries and the
unit length or motif. Primer-only panels receive `missing_boundary_or_unit`.
At default settings full flank words contain 17 bases. Short reads can also
use a verified 17-base word across a junction at a read end. A flank
with at least 34 bases can also support substitution rescue on that side.
A concrete motif plus observed reference products enables discovery of internal
landmarks. Omitting the database runs the boundary-only comparison. The output
measures physical length between the two configured boundaries. A historical
MLVA allele based on primer-to-primer product calibration can use a different
zero point. In `call`, the `calibrated_*` columns convert physical spans to the
historical allele scale using observed primer products, requiring one
consistent nonrepeat length across them, then apply the configured rounding.
Missing or inconsistent calibration leaves those columns blank. A sample indel
between a primer and a flank shifts the product size but not the flank-to-flank
span, which is one reason a rebuilt product takes precedence over these values.

During filtering, each accepted short-read fragment or long read contributes
once. An indexed block search verifies candidate words against the full
landmark. Identical sequences in a bounded cache share the scan and keep
their full fragment multiplicity. Late conflicting molecules still vote.
`fastq_performance.tsv` records the fragment, scan and reuse counts.

## Short-read junctions and fragment limits

A short read can cover the whole repeat and end with only 11–16 bases of
flank. The short-read caller indexes a second word at each eligible boundary,
using 11 flank bases and six tract bases from observed references. It excludes
words shared with another screened position, words one substitution away
from a competing position, and words compatible with a pure panel motif.
Every observed reference for the locus must carry the word at that junction.
The design uses the minimum-distance principle from coding theory to detect
ambiguous matches. These checks cover the supplied panel and references.
[Hamming, 1950](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x)

On the read, every available flank base must match, the junction must be
unique on both strands, and both boundaries must occur on that same read.
If the minimum molecule support depends on a read-end junction, all observed
spanning tract sequences must agree base for base in the same orientation.
This matters when several reads have the same length but different errors.
The caller verifies junctions in the existing indexed FASTQ pass. The
standalone `landmark-distances` comparison enables junctions with `--mates`
and a database. `--exact-boundaries` excludes them.

For an unspanned locus in a paired isolate library, the optional
`--short-fragment-bounds MIN_BP MAX_BP` argument takes independently
established physical limits that apply to **every** fragment, measured between
the original 5′ ends. Leave it unset for an ordinary library with only a mean,
percentiles or a nominal size-selection range. For each inward-facing pair,
the caller verifies the sequenced distance from each 5′ end to its boundary
against the corresponding flank. If these two distances sum to `A`, the
tract must lie in `[MIN_BP − A, MAX_BP − A]`. Intersecting the intervals
and excluding negative lengths gives the possible tract sizes. This is a
one-variable application of difference constraints. [Dechter, Meiri and Pearl](https://www.sciencedirect.com/science/article/pii/0004370291900066)

`fragment_range_status` distinguishes a finite interval, an empty intersection,
insufficient pairs, and an interval with one possible length. Each determining
endpoint needs the configured minimum fragment support before a singleton can
supply `calibrated_fragment_range_count`. The point remains conditional on the
supplied limits. An ordinary range has two endpoints in `landmark_distances.tsv`.

### Matched synthetic isolate results (landmarks as calls, historical)

These results were measured when landmark spans could set the count. In the
current caller the same reads give blank counts for all 12 loci, because no
read contains a forward primer and no product can be rebuilt; the landmark
table still reports 21 and 21.5 for the spanned loci.

Three random panels used seeds 813, 1913 and 3019. Each run compared the
same synthetic isolate's assembly and paired gzip FASTQs, using the same
panel for both callers. The assembly returned an allele for all 12 sample–locus
pairs. The previous FASTQ default withheld all 12.

| Paired-end observation | Trials | New accepted counts | Result against the assembly |
| --- | ---: | ---: | --- |
| One read covers the repeat and ends inside both flank words | 6 | 6 | All six matched, including three 21.5-repeat alleles |
| Neither read spans the tract, and the pairs reach both supplied fragment limits | 3 | 0 | Correct limits gave a conditional 60 repeats in all three |
| Neither read spans the tract, and the observed fragment lengths have little variation | 3 | 0 | Feasible tract length was 228–256 bp, including the 240 bp truth |

Shifting both external fragment limits by four bases on the same reads
changed the conditional 60-repeat prediction to 61. The accepted count
remained blank. On the original 14-locus short-read challenge both defaults
correctly called four loci and withheld ten. Accepted counts were also
identical in all 36 earlier paired refinement trials, including the shared
deletion errors. These results measure specific behaviors on synthetic data.
[Per-locus comparison](../reference/short-read-junction-concordance.tsv) ·
[Reproducible gzip and assembly checks](../../tests/test_short_read_junctions.py)

Five alternating fresh-process runs on the 8,000-pair workload (1,000 target
fragments per locus, four target loci, two threads) had median wall times of
5.19 seconds before and 5.22 seconds after the change. All ten runs gave
the same accepted counts. The paired baseline times in seconds were 5.100,
5.193, 5.277, 5.153 and 5.306. The updated times were 5.293, 5.160,
5.309, 5.190 and 5.222. [Runtime benchmark](../../scripts/benchmark_default_landmarks.py)

### Compare your own isolate results

Use the same sample IDs, panel and rounding tolerance for both inputs.
Write the new FASTQ results to a fresh directory. For one isolate, from the
repository root, substitute the appropriate panel, reference build and files.

```bash
mlvamaps call -i sr --fq1 isolate_R1.fastq.gz --fq2 isolate_R2.fastq.gz \
  -p panel.tsv --database reference_build --sample-mode isolate \
  --sample-id isolate -o results/fastq_new/isolate
mlvamaps call -i isolate.fasta -p panel.tsv --sample-id isolate \
  -o results/assemblies/isolate
python scripts/compare_short_read_results.py compare \
  --assembly results/assemblies --reads results/fastq_new > concordance.json
```

The comparison also accepts `--baseline results/fastq_previous`. In the
`updated.overall` summary, check `exact_numeric_pairs`,
`discordant_numeric_pairs` and `missing_reads_given_assembly_count` together.
Review loci with missing assembly counts separately. A FASTQ call at a locus
the assembly failed to resolve needs an independent length measurement for
accuracy assessment.

## From scheduling constraints to read distances

In a simple temporal network, events have unknown times and observations bound
their time differences. Here the unknowns are positions in a sample. A read
seeing landmarks A and B 63 bases apart supplies the equality
`position(B) − position(A) = 63`. A second set of reads can link B to the
right boundary. Assigning the left boundary position zero and propagating the
differences gives the right boundary position. Two routes to the same landmark
must agree. The equality-only case takes linear time in the number of graph
nodes and edges after counting observations. The reference supplies landmark
identities. Every distance comes from a sample read. [Dechter, Meiri and Pearl](https://doi.org/10.1016/0004-3702%2891%2990006-6)

Optical mapping already uses ordered physical distances between landmarks, and
GangSTR already combines several classes of reads to genotype unspanned
repeats. The research question here is narrower. Does a graph of exact
within-read distances at repeat interruptions recover additional, independently
verifiable MLVA lengths from sparse FASTQs? Priority for that application has
yet to be established. [Valouev and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC1635078/)
[GangSTR](https://doi.org/10.1093/nar/gkz501)

### Other candidate algorithms

- **Turnpike reconstruction** asks which point sets yield a supplied multiset of pairwise distances. Sparse FASTQs provide only local distances, and recognizable words give those distances endpoint identities. The equality graph can use both facts directly. Enumerating alternative arrangements would become interesting where a landmark can occur at several positions, as the hidden-duplicate control demonstrates. [Lemke, Skiena and Smith](https://archive.dimacs.rutgers.edu/TechnicalReports/abstracts/2002/2002-37.html)
- **Clock synchronization** uses overlap between bounded measurement intervals from multiple sources. This could extend an edge from a single distance to a range when indels perturb read lengths. The missing input is an independently calibrated bound on length error for each technology and repeat context. The systematic-deletion trials below illustrate why the spread among agreeing reads alone is insufficient. [NTP clock selection](https://www.rfc-editor.org/rfc/rfc5905#section-11.2.1)

## How to read a result

- **`direct_span`** fills the `direct_*` columns. At default settings at least three distinct fragment IDs each locate both boundaries on one read and give the same distance. A boundary can be exact or recovered by the flank alignment described below. Both mates count once. Repeated IDs across pairs are rejected. PCR duplicates with different IDs and systematic sequencing errors can still produce agreement.
- **`conditional_chain`** fills only the `conditional_*` columns. Every link on the connecting path has support from at least three fragment IDs. The result assumes one sample allele and a single corresponding position for each internal landmark. A duplication, a paralog outside the supplied panel, or reads from different alleles can violate that assumption. `direct_molecules` reports the number of fragments with a within-read flank-to-flank measurement, including subthreshold support.
- **`lower_bound_only`** fills `tract_lower_bound_bp` and `tract_lower_bound_units`. At least `--min-molecules` distinct fragments support a tract at least that long. A fragment contributes its stronger side once. Different reads can cover the same bases from opposite ends. Adding their lengths would double count that overlap.
- **`disconnected`** means the evidence supports neither a complete size nor a replicated lower bound. Opposite flanks seen exclusively on separate mates establish no exact distance.
- **Conflicts and ambiguous boundaries** leave point sizes blank. A repeated or strand-inconsistent landmark, contradictory distances, or an inconsistent cycle can cause a conflict. `conflicting_lower_bound` means a replicated partial-read bound exceeds the graph's proposed length in base pairs, even before rounding. A retained bound in a mixed sample describes supporting fragments and cannot be assigned to every allele. Read quality scores and calibrated error probabilities are outside this estimator.

The implementation tests prospective words against both strands of every
supplied product and the panel boundary sequences. An internal word must occur
once in every supplied product for that locus, in the oriented tract, and never
in another supplied locus. It selects nonoverlapping internal words that depart
from the repeated motif. The raw tract length subtracts one boundary-word width
from the distance between boundary starts. Units are tract length divided by
unit length. Rounded units use the package's default MLVA rounding rule.
`edge_distances_bp` records each signed offset (second named landmark minus
first) and how many distinct fragments observed it. Per-edge support can reuse
the same fragment across edges. `informative_molecules` counts each contributing
fragment once per locus. For a conditional chain, `chain_min_edge_molecules`
is the weakest link on the best-supported path. A single read spanning that
entire path is unnecessary, so this statistic describes edge support.

### Recovering boundaries and using partial reads

The caller uses seed-and-extend alignment to locate a boundary with one
substitution. It finds a second exact word immediately outside the boundary,
then compares the adjacent read bases to the expected boundary word. The outer
word must be unique across the supplied panel and its full two-word context
must occur in every supplied reference for that locus. If a one-base insertion
or deletion explains the read equally well with a different endpoint, the
extension is discarded. Internal landmarks continue to use exact matching.
`rescued_boundary_molecules` counts distinct fragments on which an extension
contributed evidence. Use `--exact-boundaries` to disable extension for a
same-read comparison. [Seed-and-extend alignment](https://doi.org/10.1093/nar/25.17.3389)

A read with one boundary can also show an uninterrupted motif through its
end. The method retains partial repeat units and permits any motif phase on a
right-anchored read. Some terminal bases may already belong to the opposite
flank. A banded edit-distance alignment finds how many bases of that flank
could still look periodic with one edit, and the caller subtracts that number.
If the entire opposite boundary word could look periodic, the read supplies
no bound. The reported value is the largest lower bound supported by the
requested number of fragments. As with direct sizes, shared sequence errors
can affect these observations. [Flanking-read evidence in GangSTR](https://doi.org/10.1093/nar/gkz501)

## What the experiment showed

The standalone CLI, a boundary-only ablation, and the FASTQ caller before
default landmark integration received
identical reads in each trial. Three seeds and two layouts give six trials for
each case. The simulated paired layout uses overlapping mates. The long layout
uses longer molecules in both orientations. Every reference carries a different
length from its sample. These are deliberately balanced challenges, so pooled
fractions cannot estimate a server cohort's error rate.

| Simulated evidence | Standard caller | Landmark experiment |
| --- | --- | --- |
| Accurate, directly spanning reads | 3 correct, 3 withheld | 6 correct direct measurements. Boundary-only matched all six. |
| Separate reads linked by a single interruption | 6 withheld | 6 correct conditional counts, zero direct spans. Boundary-only withheld all six. |
| Hidden duplicate of the interruption | 6 withheld | 6 incorrect conditional counts, each half the true length. Boundary-only withheld all six. |
| Pure gap, under-supported link, disagreeing indel, or visible duplicate | 24 withheld | 24 withheld. |
| Every spanning read loses the same whole repeat unit | 3 wrong, 3 withheld | 6 wrong direct measurements. Boundary-only made the same errors. |

The regression constructs two different sample lengths that produce
**byte-identical observed read sequences**. No calculation on those observations
can distinguish the lengths. In the separate pre-existing challenge, both
methods measured the same four paired-read loci. Each measured six of 14
truth-known long-read loci. The graph gained the 400-unit array using 12
spanning reads and withheld an eight-unit noisy locus correctly called by the
standard method. [Per-trial comparison](../reference/landmark-distance-benchmark.tsv)

Run the same 48 challenges against the installed caller from a development checkout with
`minimap2` and `sassy` on PATH. Use a new working directory.

```bash
python scripts/benchmark_landmark_distances.py /tmp/mlvamaps-landmark-study
```

### Refinement trials

Three additional seeds (101, 503 and 1607) were run with both layouts, for
72 sample/locus trials. The exact-boundary comparison used the same FASTQ
bytes and the same partial-read rules. A second comparison reran the earlier
landmark implementation on those inputs. [Per-trial evidence](../reference/landmark-refinement-benchmark.tsv)

| Evidence | Earlier landmark caller | Refined landmark caller |
| --- | --- | --- |
| Spanning reads with one flank substitution | 6 withheld | 6 correct direct counts, including half units |
| Reads linked through an interruption with one flank substitution | 6 withheld | 6 correct conditional counts |
| Spanning reads from a shorter allele alongside longer anchored partial reads | 6 single sizes | 6 single sizes withheld with a conflicting lower bound |
| Unspanned pure repeat | 6 withheld | 6 lower bounds, all at or below truth |
| Deletion at an ambiguous flank junction | 6 withheld | 6 withheld |

The standard FASTQ caller also recovered the six substitution-affected direct
spans and withheld all six substitution-affected chains. Both landmark versions
reported six wrong conditional sizes with hidden duplications and six wrong
direct sizes with shared repeat deletions. All point sizes on the original
48 trials were reproduced. On the separate 14-locus challenge, the refinement
added four lower-bound-only results to the paired reads, including at least
16.75 units at the true 40-unit expansion. The paired and long layouts gained
no additional point sizes in that challenge.

A separate endpoint test placed every single-base substitution, deletion, and
insertion in the inner 17 bases of each flank of eight synthetic loci. It
scored individual read distances in base pairs before rounding. Of 816
substitution placements, extension recovered 752 previously missing correct
distances. Across all 2,176 placements it introduced zero wrong distances.
Both versions still measured a wrong distance on 51 indel placements where
an exact word survived at a misleading position. These controlled cases
measure specific failure modes. They give no estimate of their prevalence in
a sequencing run.

```bash
python scripts/benchmark_landmark_distances.py /tmp/mlvamaps-refinement \
  --refinements --seeds 101 503 1607
```

The command writes `comparison.tsv` for sample/locus results and
`boundary-edit-sweep.tsv` for per-edit outcomes.

### Accuracy and runtime when landmarks set the count (historical)

On the existing 14-locus challenge, the default recovered the correct
400-repeat long-read allele and withheld a previously correct eight-repeat
allele because direct measurements disagreed. The previous and new callers
each reported six correct long-read counts and four correct paired-read
counts, with zero wrong accepted counts in this fixture.

On the 72 refinement trials, the default added three correct long-read
expansion counts. It also added three wrong long-read counts in the stress
case where every molecule lost the same repeat unit. Each was one unit short.
All six hidden-duplication trials kept the conditional value out of the
fingerprint. The archive records the accepted default count separately from
the physical measurement and the conditional estimate. [Per-locus results](../reference/landmark-refinement-benchmark.tsv)

The speed comparison used two threads on Apple silicon, four target loci in
a 15-locus panel, random endpoints and off-target background. Times include
mapping, inference, report generation and output writes. Each value is the
median of three runs in fresh processes, alternating versions.

| Input | Target fragments per locus | Total fragments | Previous | Landmark default |
| --- | ---: | ---: | ---: | ---: |
| Paired, 2 × 150 bp | 200 | 4,800 | 2.51 s | 2.56 s |
| Paired, 2 × 150 bp | 1,000 | 8,000 | 5.29 s | 5.38 s |
| Long reads | 200 | 1,400 | 19.91 s | 20.40 s |

Fingerprints were byte-identical in all nine comparisons. Peak memory rose by
1.1–3.1 MiB. These speed trials used error-free synthetic reads. Sample size,
panel complexity and the need for reconstruction can change real runtimes.
[Individual timings, data hashes and reproduction commands](../reference/default-landmark-runtime.json)

For a real cohort, record direct, conditional, and withheld results separately
by locus, technology, and spanning depth. Resolve discrepant counts against an
independent length measurement with sufficient resolution for one repeat unit.
Include poorly assembled loci and specimens with a reliable comparator even
when both methods abstain. Reads from the same sample or technical replicates
belong on the same side of a development/validation split. The tests here
establish neither cohort accuracy nor a confidence threshold for research calls.
