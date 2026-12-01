# Workflow architecture

`mlvamaps call` sizes every locus the same way for assemblies and FASTQs: a
primer-to-primer product goes through Sassy PCR and the MLVA_finder product-size
rule. Assemblies supply the product from contigs; FASTQs rebuild it from reads.
Both paths produce per-locus calls, fingerprints, profile matches and reports.

![Reference database construction, FASTQ calling, assembly product sizing and reference classification](../../figures/software_workflow/mlvamaps_workflow.png)

The figure predates the product-first FASTQ caller; its FASTQ branch still shows
landmark-first sizing.

[SVG](../../figures/software_workflow/mlvamaps_workflow.svg) · [PDF](../../figures/software_workflow/mlvamaps_workflow.pdf)

## Resource ownership

Reusable resources belong to the completed database, not to an individual
taxon or sample:

- `database/competitive_mapping/` owns the candidate FASTA, candidate metadata,
  provenance, and short-/long-read minimap2 indexes.
- `database/deacon/` owns the broad target-group recruitment reference and its
  Deacon index.
- Per-locus FASTAs contain observed reference amplicons for classification.
  Classification aligns Sassy-derived assembly products or FASTQ molecules to
  these sequences and combines sequence and repeat-length evidence.

A taxid build first retains each taxon's real amplicons and extraction QC in an
isolated work directory. It then merges all successful taxon outputs and builds
each reusable resource once. This is also the path for a one-row taxid build;
there is no separate per-taxon finalization followed by a duplicate combined
finalization.

Local-assembly `build-reference` input already represents one complete cohort,
so it proceeds directly from extraction to one finalization.

## FASTQ calling

FASTQ commands require `--database`. Illumina, ONT, ONT-HQ and HiFi reads map
directly to the observed amplicons in the per-locus FASTAs. Identical sequences
within a locus share one target and keep every source reference ID. The target
FASTA, metadata and provenance go to the sample's `candidate_mapping/`;
minimap2 builds the index in memory. minimap2 SAM is decoded by htslib into a
temporary BAM, kept as `candidate_mapping/candidate_alignments.bam` only with
`--keep-intermediates` (short reads) or for long reads.

Each molecule is measured with the shared product parser. Per locus, the caller
then rebuilds one product: a POA consensus of complete products, otherwise a
short-read local assembly, otherwise a POA consensus of mapped locus windows.
`call_query_products` sizes it with the assembly caller's code. The count is
accepted when at least `--min-depth` molecules support the product.
[FASTQ workflow](fastq.md) · [Illumina workflow](illumina.md)

Long-read QC uses an indexed temporary disk spool rather than holding the FASTQ
in memory. The decoded alignments are reused for reference classification, so
the FASTQ is mapped once. Each molecule's measured repeat count contributes to
reference likelihoods once, even when both mates align.

During QC every read also feeds a landmark index. `landmark_distances.tsv` and
`fastq_performance.tsv` record its physical tract measurements and scan counts;
they never change a call. [Landmark method](landmark-distances.md)

## Global thread budget

`--threads` is the process-wide CPU budget:

- reference extraction uses at most the resolved budget;
- native tools receive the threads allocated to their active stage;
- Illumina directory and manifest batches run independent samples concurrently;
- active sample count is bounded by sample count, CPU budget, and a memory-aware
  concurrency cap;
- each active sample receives `floor(total_threads / active_samples)` threads,
  so allocated native threads do not exceed the global budget.

The default batch cap is four active samples. Set it lower for large datasets or
memory-constrained nodes:

```bash
export MLVAMAPS_MAX_CONCURRENT_SAMPLES=2
mlvamaps call --database reference_build -i reads/ --short-reads -o results -t 32
```

Input discovery and final combined tables retain deterministic input order even
when samples finish out of order. Each sample has an isolated output directory,
and one failed sample is recorded without being interpreted as a biological
negative result.

## Progress and auditability

Unless `--quiet` is used, elapsed-time messages report phase boundaries and
counts such as taxa, assemblies, loci, candidates, and workers where available.
These messages are operational diagnostics, not biological QC. Biological
retention, dropout, ambiguity, and exclusion reasons remain in TSV and JSON
outputs and must be reviewed separately.

## Stable result boundary

Implementation details may differ between input technologies, but these public
outputs remain available:

- `calls.tsv`
- `mlva_fingerprint.tsv`
- `mlva_fingerprint_probabilistic.tsv`
- `profile_matches.tsv`
- `profile_match_loci.tsv`
- `report.html`

Do not infer biological absence from a blank repeat count. Consult the locus
status and evidence columns to distinguish not found, low depth, presence
without a rebuilt product and filtering.
