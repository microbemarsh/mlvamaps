# FASTQ and amplicon sequencing workflow

FASTQ calling requires a completed `--database`. Quality-passing reads enter
landmark sizing and competitive reference mapping. A replicated, calibrated
direct span is the primary count. When landmarks cannot resolve the allele,
supported molecule or reconstruction calls can supply it. Explicit graph
conflicts withhold a single count. For withheld calls `repeat_count` and
`repeat_count_raw` are blank, while `predicted_repeat_count` and
`predicted_repeat_count_raw` retain the diagnostic estimate. `call_accepted` and
`call_rejection_reason` distinguish the two. Presence and observed support remain
available; assembly calling is unchanged.
The default minimum is three independent informative molecules in both read
workflows (`--min-depth` for long reads, `--short-min-informative-molecules`
for Illumina).

```bash
mlvamaps call --database reference_build -i sample.fastq.gz -o results --sample-mode isolate
```

Use `--sample-mode isolate` for the isolate-versus-assembly comparison. The
default `metagenome` mode fits mixtures and should be used for mixed samples.

For paired reads, see the [Illumina workflow](illumina.md).
For current output semantics, see [accepted calls and diagnostic predictions](../reference/outputs.md#complete-fastq-predictions-and-confidence).
The [mandatory-count validation report](fastq-complete-count-validation.md) and
runtime tables below describe earlier implementations; their complete-count
benchmarks do not validate the current acceptance policy.

## Assembly and FASTQ concordance

The `landmark_distances.tsv` table records the physical span, panel-calibrated
count, conditional prediction, and lower bound for each locus. The standalone
`landmark-distances` command can repeat the physical measurement directly from FASTQs.
[Method, commands and benchmark](landmark-distances.md)

Run the audit on the server from the repository root. Supply result trees from
the same panel, primer edit budget and rounding convention. Compare short and
long reads separately, using the exact sample IDs recorded in `calls.tsv`.
The comparison reads existing outputs and requires only the Python standard library.

```bash
python scripts/compare_short_read_results.py compare \
  --assembly /path/to/assembly_results --reads /path/to/short_read_results > short_concordance.json
python scripts/compare_short_read_results.py compare \
  --assembly /path/to/assembly_results --reads /path/to/long_read_results > long_concordance.json
```

Check `sample_matching` first. Within `matched_cohort`, the per-locus and
read-depth summaries give the number of discordant numeric pairs, the
fraction of assembly-counted loci with a FASTQ count, and exact agreement
among paired counts. `fingerprint_outcomes` counts complete matching samples,
samples with a numeric disagreement, incomplete samples and different locus
sets. A sample with matching values at every observed locus can still have an
incomplete fingerprint. Older runs with mandatory numeric predictions include
those predictions in the comparison. Use fresh call outputs to evaluate the
current acceptance rule.

| Observed difference | Evidence to examine |
| --- | --- |
| Assembly calls a count and FASTQ withholds it | Inspect the rejection reason, diagnostic prediction and independent molecule depth. A well-covered flank can leave the opposite boundary unseen. `conflicting_bound_support` counts distinct partial molecules whose lower bound rounds above the selected allele. |
| Both workflows return a count and the counts differ | Compare raw counts and product sizes before rounding. The audit includes the assembly's selected product, its contig, the candidate sizes in the same primer-error round and, for new assemblies, the number of ambiguous bases in the selected sequence. Different sizes or a gap warrant review of the comparator. |
| FASTQ has a count and assembly has none | Look for a contig break through the locus, missing primer sites or the historical assembly ceiling of 100 raw repeats. A read spanning calibrated flanks can measure a locus even when a chromosome assembly yields no eligible primer pair. |
| Locus counts agree but the closest profile differs | Check which profile loci were actually compared and whether several profiles share rank 1. A partial match leaves loci that could distinguish the types unmeasured. |

### Synthetic validation before default landmark integration

The paired, shotgun and long-read clean fixtures each reproduced all 11
assembly counts. The table below uses the harder fixture with 14 truth-known
loci and one genuinely absent locus. The comparator FASTA contains the known
products, including both mixture products and the present locus with zero read
coverage. The commands use isolate mode, one fixture copy and one run per
source. Both versions receive identical FASTQ bytes within each layout.

| Raw reads | Correct counts returned at `1eb2bf0` | Correct counts returned after revision | Incorrect counts returned after revision | Withheld among 14 after revision |
| --- | ---: | ---: | ---: | ---: |
| Paired short reads | 4 | 4 | 0 | 10 |
| Long reads | 7 | 6 | 0 | 8 |

The [per-locus results](../reference/assembly-fastq-concordance.tsv) retain the
truth alleles, assembly count, both FASTQ versions, diagnostic prediction,
depth and withholding reason for every challenge locus.

The paired short reads supplied a lower bound of 17.5 at the 40-repeat
expansion. The long reads resolved 40. At the noisy 16-repeat locus the revised
long-read workflow still predicted 16, but molecule model support fell to 0.53
and the count was withheld. The correct call on that locus in the baseline is
a loss of yield. The assembly selected 9 at the 5/9 mixture and assigned 5 to
each of two indistinguishable loci. Both read workflows withheld a single count
on all three. The historical assembly caller returned counts for 13 of the 14
truth-known loci because the 400-repeat allele exceeds its ceiling.

A separate CLI regression covers a three-base unit with a partial copy. With
rounding disabled, six complete molecules now reproduce the assembly allele
5.333333 in both FASTQ workflows. A second, primer-only locus in the same
sample has a one-base primer mismatch and correctly yields no count when the
edit budget is zero. Repeated flank positions alone cannot establish a unique
size. A uniquely bounded complete product can still supply its calibrated length.

Reproduce the challenge in an empty directory with the development environment
active. The report retains the paired assembly comparison in `assembly_audit`
and the independent expected-allele comparison in `challenge_metrics`.

```bash
python scripts/benchmark_fastq_inference.py --challenge --layouts paired shotgun long \
  --copies 1 --repetitions 1 --workdir /path/to/empty_validation_directory
```

These fixtures exercise failure modes on synthetic samples. Estimating research
accuracy requires matched samples with independently established locus counts.
Report call rate and disagreement by locus, depth and technology on held-out
samples. Keep the withheld loci in the completeness denominator.

## 1. Load the database panel and filter reads

The saved `reference_panel.tsv` supplies primers, locus names, repeat
calibration, and fingerprint order unless `-p` supplies an explicit panel.
The database's per-locus FASTAs supply the observed mapping targets.
Every configured panel locus remains in the output, including loci without a
reference product or usable reads. A missing reference product does not prevent
primer/flank recruitment from the panel; an accepted count still requires
supported sample sequence. If neither sample sizing evidence nor an eligible
prior exists, both the count and diagnostic prediction remain blank.
Current-schema databases remain usable; their older `competitive_mapping/`
assets are retained for compatibility but do not supply the primary FASTQ
mapping targets or numeric allele estimates.

An optional Deacon target screen can precede QC. In metagenome mode, an available
database recruitment index is used automatically. Reads then pass the configured
length and mean-quality filters; original qualities remain attached.
The outputs include `qc_summary.tsv` and `filtered_reads.fastq.gz`.

## 2. Recover mapped locus segments and rescue unresolved reads

The boundary-refinement approach is informed by
[mahi-mahi](https://github.com/nanoporetech/mahi-mahi), implemented with the existing
mapping, Sassy and SPOARS components. Mahi-mahi is not a runtime dependency;
MLVA product selection and repeat calibration remain assembly-compatible.

Mapping runs first. Both read workflows use CIGAR coordinates to constrain local
flank refinement and measure the original sequence in its mapped orientation.
Available reference flanks are searched in bounded windows, trying up to 75, 35,
and 21 bases with 24-base padding. Reference sequence locates the interval but
never supplies missing sample bases or determines its repeat count.

Long reads without a measured complete product enter the Sassy whole-read PCR
rescue step. Reads long enough to contain another product also enter rescue.
Disjoint locus intervals on one genomic read contribute once to each locus,
including intervals on opposite strands. Overlapping competing loci remain
ambiguous. Primer orientation, pairing, IUPAC handling, and product-length rules
remain unchanged. Tied loci or product sizes do not become accepted assignments.
Rescue outputs include `primer_rescue.fasta.gz` and `in_silico_pcr/` when needed.

## 3. Map to observed reference loci

Minimap2 maps retained reads competitively against observed database amplicons.
Identical sequences within a locus share a target while retaining all source
reference IDs. Alternative reference mappings are preserved. Synthetic repeat
expansions do not define the sample's allele hypotheses in this path.

For short reads, flank recruitment and mate rescue run during QC and feed the
same measurement stage. Seeds include configured panel primers/flanks, so a
locus can be recruited even when its reference product is absent. Seeds must be
unique across loci and excluded from configured repeats; a complete anchor
shorter than 21 bases requires at least 15 exact bases. Surviving orphan mates are mapped as unpaired reads;
they retain the original molecule identity. Conflicting mate measurements remain
alternatives from one molecule, and a complete product takes precedence over a
partial measurement. The appropriate technology preset is used for mapping.
The observed target FASTA, metadata, and provenance are recorded under
`candidate_mapping/`; minimap2 builds its target index in memory.

SAM is streamed through htslib to temporary BAM. The applicable intermediate or
debug flag retains `candidate_mapping/candidate_alignments.bam` for short reads.
Long reads retain this BAM for recruitment, replacing the separate recruitment
mapping. Decoded alignments remain available to reference classification.

## 4. Measure molecules and call repeats

Complete primer products use the same calibrated product-length functions as
assemblies. Raw lengths and measurement uncertainty are retained through
inference; assembly rounding is applied to the final allele. Isolate mode fits
a single-allele likelihood with a broad error component for occasional outliers.
Metagenome mode uses the existing weighted EM solver to estimate per-locus
allele fractions. A secondary allele requires sufficient fraction and effective
molecule support, convergence, and a BIC-penalized likelihood improvement over
the single-allele model. EM convergence
and fractions are reported separately from single-allele model support.

Identical observations share likelihood calculations while retaining molecule
multiplicity. Long-read anchor measurements are cached by locus, sequence and
quality, including failed measurements, rather than repeated for each reference
allele. These caches are bounded and local to one inference run.

Independently resolved repeat flanks can also measure
a repeat interval. For historical and minimal panels, a read missing a primer
uses the reference products' nonrepeat length to convert that observed interval
into assembly allele units. Configured flanks may be short boundary anchors;
their lengths are not assumed to cover the whole nonrepeat interior. The
conversion requires unambiguous reference anchors and agreement across reference
nonrepeat lengths. Otherwise the flank span does not supply a direct calibrated
allele, and the existing reconstruction/estimate paths remain available. Complete
sample products retain their own measured calibration. No reference bases are
exported as sample sequence, and this conversion cannot establish an unobserved
sample-specific indel outside the repeat.

Observed reference labels use this same product calibration, including correction
for primer indels. Minimal panels retain the assembly convention for nonrepeat
spacer sequence outside the configured flank anchors.

When a read endpoint truncates a configured flank longer than 21 bases, the
boundary can be recovered from its terminal 21 bases if reference nonrepeat
calibration is unique. Both boundary anchors must be ordered, unambiguous,
contain at least three base types, and be at least 90% identical; ambiguous or weak partial anchors
remain unresolved. Strong anchors can support novel repeat lengths outside the
panel's expected range. This does not resolve arrays longer than the available
fragment span.

The regression `test_calibrated_flank_reads_preserve_assembly_distance_matrices`
checks an offset panel on matching assembly and short-read samples, including
fractional alleles, and requires identical repeat-only and combined-marker
distance matrices. This is a regression check, not a real-cohort accuracy claim.

Paired reads can contribute a uniquely merged fragment or a
supported local assembly, as described in the Illumina workflow.
For concrete DNA anchors in windows of at most 512 bases, an in-process edit-distance
existence check rejects impossible matches before launching Sassy. Accepted
approximate matches still use Sassy's coordinates and traceback.

Measured evidence supplies direct alleles. If direct sizing remains unresolved,
repeat-spanning CIGAR projections with meaningful aligned support at both flanks
can provide diagnostic estimates. Conflicting measurements and partial reference
matches retain best estimates with candidate distributions. Reference copies
and mate records do not multiply molecule support. Estimates are kept separate
from measured counts used in reference classification.
Novel and fractional measured alleles remain callable outside the catalog range.
User-supplied or conservatively flank-calibrated paired-fragment lengths provide another
labelled estimate when no direct measurement is available; see the
[Illumina guide](illumina.md).

`common_locus_calls.tsv` distinguishes `presence_support` from informative
`molecule_support`. `primary_molecule_support` and `secondary_molecule_support`
count independent observations matching the corresponding rounded allele;
neither is inferred by multiplying a fitted fraction by total depth. These can
be smaller than total informative support, especially for noisy sizing or a
consensus-derived estimate. `molecule_candidate_evidence.tsv` retains reference IDs,
alignment diagnostics, evidence types, and inferred molecule counts.

`genotype_evidence.tsv` distinguishes exact, estimated, bounded, unresolved,
ambiguous-locus, and possible-mixture evidence. Its interval is an observation
envelope, not a calibrated confidence interval. `sequence_alleles.tsv` reports
identical complete products observed in at least three independent molecules;
it does not manufacture a polished sequence from uncertain bases. Isolate
bimodality retains the best primary diagnostic prediction with possible secondary
evidence. Neither that label nor legacy mixture support confirms strain mixtures.

Low-depth calls, mixtures, ambiguous measurements, detected-but-unresolved loci,
and missing loci retain distinct statuses. The finalizer can retain a locus-specific
prior prediction when sample repeat evidence is absent, including when every read
fails QC. These predictions carry `prior_only=True` and zero data-evidence confidence.
Acceptance follows all reconstruction and rescue steps. Low depth, prior-only
evidence, partial or unbounded lengths, conflicting alleles, computational limits,
and indirect length estimates cannot supply accepted counts. Direct measurement
or supported reconstruction must also pass the existing resolution thresholds;
these are not calibrated probabilities of correctness. Missing calls stay blank,
never zero. A locus with neither informative evidence nor an eligible prior has
no diagnostic prediction either.
See [prior and confidence definitions](../reference/outputs.md#complete-fastq-predictions-and-confidence).

## 5. Confirm representative sequences

A dominant observed product takes the fast path through assembly PCR. Otherwise,
supported mapped segments are clustered by measured allele, or by observed length
when unmeasured, and corrected with the installed SPOARS POA. Correction uses at
most 100 quality-ranked independent reads. It can recover primer sites before
requiring successful PCR on individual reads. Short reads also retain their
bounded fragment graph for products not spanned by an individual read or pair.

A supported consensus supplies an assembly-PCR measurement without adding votes
or replacing original measurements used for reference classification. In isolate
mode, nearby uncertain raw measurements can contribute to the same reconstruction
even when they straddle a rounding boundary. A consensus evaluated against molecule
likelihoods retains that likelihood and its confidence; a rejected consensus cannot
overwrite the numerical prediction. A conflict with a confident molecule call
produces `AMBIGUOUS` and `consensus_status=disagrees`. Mixtures remain separate.
Products recovered without a measurable molecule likelihood use
`probability_kind=reconstruction_support_fraction`; this is observed support,
not calibrated accuracy. Only products agreeing with final resolved calls enter
`query_loci.fasta`; `query_locus_reconstruction.tsv` records the decision.

Recruitment reuses the observed-reference BAM. Optional representative SNP
mapping and the historical evidence tables remain available.

Relevant outputs include `local_locus_products.fasta.gz`,
`local_assembly_concordance.tsv`, mapped-variant tables, and locus SNP evidence.

## 6. Classify against references using the shared evidence

Reference classification reuses the observed-reference alignments from step 3;
it does not map the FASTQ a second time. Sequence mismatches and measured repeat
length differences both inform reference likelihoods. A measured paired-fragment
count contributes once per molecule, even when both mates align. Where no measured
count exists, the existing alignment-derived repeat evidence remains available
to classification. A reported estimate does not become an independent measured
count in that classification model.

For long genomic reads, classification also retains independently assigned,
non-overlapping locus intervals. Repeated mappings do not add molecule support,
and overlapping locus ties remain unresolved.

Equivalent references remain grouped. Isolate support and metagenome mixture EM
retain an unclassified component, and weak or ambiguous evidence remains explicit.
Model support is conditional on the available reference catalog.

Outputs include `classification/molecule_reference_likelihoods.tsv.gz`, reference
matches, and taxonomic identification tables when applicable. Primer-only recovery
without an observed-reference alignment can support a locus count but does not
by itself establish a reference identity.

## 7. Export results

Start with `report.html`, `calls.tsv`, `mlva_fingerprint.tsv`, and
`locus_repeat_counts.tsv`. Fingerprints and repeat distances contain accepted
counts only; per-locus tables retain withheld predictions and reasons. Use the
same panel calibration and `--assembly-round-tolerance` when
comparing FASTQ and assembly fingerprints.

Withheld predictions do not enter profile or combined-marker repeat distances.
The report displays them separately for review. For FASTQ
combined-marker exports, the current reconstruction audit governs sample sequence
eligibility. Rejected or mismatched products cannot re-enter through stale
classification or local-assembly files. Empty runs clear the current query
sequences and evidence table. A disabled distance component contributes neither
distance nor callable overlap.

Synthetic regression coverage includes single-end, paired, overlapping,
shotgun, and long reads, novel and fractional alleles, zero-repeat products,
primer indels, and primer rescue when mapping misses reads. Performance and
accuracy on a particular sample still require comparison with its known truth.

Apply the new acceptance policy with a fresh FASTQ run. Successful short-read
batch directories resume by default: use a new output directory or `--force`
to recompute them. Re-exporting old results alone does not re-evaluate calls.

## Accuracy-first acceptance check (2026-11-05)

The [validation record](../reference/fastq-accuracy-benchmark.json) compares the
new acceptance policy with commit `9cf4c79` on identical organism-independent
synthetic inputs. Clean paired and long-read fixtures retain all **11/11** correct
calls at each of three copy levels. The difficult fixtures each contain 14
truth-known loci; abstentions remain in the callability denominator.

| Fixture copies | Paired correct / accepted | Paired accepted / 14 | Long correct / accepted | Long accepted / 14 |
| --- | ---: | ---: | ---: | ---: |
| 1 | 4/4 | 4/14 | 7/7 | 7/14 |
| 2 | 4/4 | 4/14 | 7/7 | 7/14 |
| 4 | 5/5 | 5/14 | 8/8 | 8/14 |

The previous primary predictions were correct at 9/14, 10/14 and 8/14 paired
loci, and 11/14 long-read loci at every copy level. Diagnostic predictions are
unchanged. No incorrect counts remain accepted in these development fixtures,
but correct predictions are also withheld: 5, 6 and 3 paired counts and 4, 4 and
3 long-read counts. The coverage cost is substantial on these difficult inputs.

These results measure selective abstention, not improved underlying length
estimation, calibrated accuracy or real-cohort distance concordance. Copy levels
change molecule multiplicity and seeded errors; they are not nested genomic
downsampling. Validation records retain input/source hashes, per-locus decisions,
and rejected correct predictions. One trial per configuration supports no runtime
claim. Matched server-cohort validation remains necessary.

The final commit also adds panel-only recruitment, permits sufficiently supported
consensus to resolve low-depth measurements, and filters rejected values from
MYOGA wide profiles. Replaying all 12 frozen fixture configurations after these
fixes preserves the table above. Separate native CLI regressions recover an
absent-reference locus from full flanks or a 20-base primer-only panel, with
assembly enabled or disabled, and retain a no-read locus with a blank count.
Shared short primers remain excluded even when embedded in another locus's
longer flank. The full native suite passes **707 tests**. Final source hashes and
replay results are recorded in `final_workspace_validation` in the validation
record; the earlier frozen measurements remain intact.

## FASTQ concordance sweep (2026-11-03)

This historical sweep used mandatory numerical completion. Its counts, accuracy
denominators and timings below are retained as recorded; they do not describe
the current sparse-call acceptance policy.

The complete native-enabled suite passed **552 tests**. Regressions cover orphan
mates, conflicting measurements, independent loci on both strands of a genomic
read, primer indels, partial flanks, consensus disagreements, empty-run artifacts,
and low-confidence count/depth retention through exports. Matching assembly and
FASTQ samples produce identical repeat-only and combined-marker distance matrices
in both historical and minimal-panel calibration fixtures.

A fresh-process comparison used identical retained inputs and the working source
saved immediately before this sweep (including the preceding flank-calibration
fix). One trial per layout used two copies and isolate mode:

| Fixture | Before exact | After exact |
| --- | ---: | ---: |
| Clean paired short reads | 11/11 | 11/11 |
| Clean shotgun short reads | 11/11 | 11/11 |
| Clean long-read products | 11/11 | 11/11 |
| Difficult paired short reads, all known-truth loci | 6/14 | 9/14 |

Partial-flank recovery corrected the homopolymer call from 15 to 16, increasing
informative support from 6 to 18 molecules without changing total presence (24).
The noisy locus changed from a lower-bound estimate of 12.5 to a measured estimate
of 16 with three informative molecules out of 40 detected. It remains
`AMBIGUOUS`; its low confidence does not erase the count. The long-motif lower-bound
estimate now uses assembly rounding (raw 7.8889, reported 8).

All 15 challenge loci retain numerical predictions, including the locus with no
truth allele. Five known-truth discrepancies remain: expansions of 40 and 400
repeats reported as lower-bound estimates of 17.5, two indistinguishable loci
with truth 5 and prior predictions 4, and a zero-coverage locus with truth 6 and
prior prediction 4. These remain in the accuracy denominator. The fragment span
does not resolve either expansion; no calibrated insert distribution was supplied.
The noisy fixture's Q40 qualities do not describe its simulated 2–4% error rate,
so these results do not calibrate real-data confidence.

The [validation record](../reference/fastq-concordance-sweep.json) retains source
and input hashes, environment versions, timings, support metrics, and every
disagreement. Single-trial timings are descriptive, not speedup evidence. No noisy
simulated ONT challenge was run. The inaccessible server cohort and Parsnp
matrices were not evaluated, so these checks do not establish 100% real-cohort
agreement.

## Synthetic runtime check

On 2026-10-19, three alternating runs of the pre-optimization and updated workflows
used two threads and fresh processes on the same machine. Median calling times,
including output generation but excluding Python imports, were:

| Input | Before | After | Time reduction |
| --- | ---: | ---: | ---: |
| 11,100 pairs of 100-base reads | 7.60 s | 5.05 s | 34% |
| 132 long-read amplicons | 2.69 s | 1.16 s | 57% |

Both inputs used an 11-locus synthetic panel. The paired input contained 1,100
locus-associated pairs and 10,000 random background pairs; the long-read input
contained 12 copies of each product. The baseline already used observed-reference
mapping. All 28 short-read and 37 long-read output tables matched across versions
in each trial after normalizing output-directory paths and decompressing gzip
tables. These small synthetic timings measure reduced Sassy process overhead;
they do not establish throughput or accuracy on real server datasets.

## Raw-length inference runtime check

On 2026-10-20, the previous caller and the raw-length/EM implementation were
compared on the same machine with two threads and five runs per workflow.
The benchmark times FASTQ calling and output generation, excluding database
construction and assembly truth generation.

| Synthetic input | Previous median | Updated median | Time reduction |
| --- | ---: | ---: | ---: |
| 4,400 full-product pairs | 0.723 s | 0.722 s | Essentially unchanged |
| 29,000 shotgun pairs | 3.751 s | 3.507 s | 6.5% |
| 4,400 long-read products | 14.643 s | 10.196 s | 30.4% |

All resulting fingerprints matched the assembly truth. Inputs use an 11-locus
panel covering novel, fractional, zero-repeat and primer-indel cases, with
replicated high-quality reads. These timings establish performance for this
synthetic isolate workload, not real noisy reads or mixtures.

Reproduce with dev dependencies and minimap2/Sassy on PATH:

```bash
python scripts/benchmark_fastq_inference.py --repetitions 5 --copies 100
```

The [benchmark record](../reference/fastq-likelihood-benchmark.json) contains
individual timings, the baseline commit, environment and input conditions.
Regression tests additionally cover noisy raw-length aggregation, allele
mixtures, duplicate-reference invariance, uncertain consensus and calibrated
paired-fragment estimates.

## Mapping-guided recovery runtime check

The shared boundary-refinement update was compared with the preceding commit
using three alternating serial trials, each in a fresh interpreter, with 100
copies of the 11-locus concordance fixture, two threads and isolate mode.
Database construction and assembly truth generation were excluded from timing.

| Workflow | Previous median | Updated median | Reduction |
| --- | ---: | ---: | ---: |
| Paired short reads | 0.934 s | 0.836 s | 10.5% |
| Shotgun short reads | 4.503 s | 4.409 s | 2.1% |
| Long reads | 10.275 s | 8.925 s | 13.1% |

All fingerprints matched assembly truth. Short-read differences are small and
vary between runs; these replicated high-quality fixtures do not establish
real-data accuracy or production speedups. End-to-end regression tests separately
cover primer-error consensus recovery in both read workflows, novel repeat
lengths, reverse orientation, and conflicting evidence.

The [benchmark record](../reference/mapping-guided-benchmark.json) includes the
baseline commit and individual timings. Use the existing benchmark command above
on each checkout in fresh interpreters to repeat the comparison.
