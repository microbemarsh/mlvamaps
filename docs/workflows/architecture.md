# Workflow architecture

`mlvamaps call` sizes FASTQ loci from supported landmark spans and other
molecule evidence. Assembly FASTA inputs use primer-bounded product sizing.
Both paths produce per-locus calls, fingerprints, profile matches and reports.

![Reference database construction, landmark-based FASTQ calling, assembly product sizing and reference classification](../../figures/software_workflow/mlvamaps_workflow.png)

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

## Landmark sizing in the FASTQ path

The caller builds a sample-wide index of boundary and interruption landmarks
using the panel and observed reference products. The accumulator consumes
quality-passing fragments during filtered FASTQ preparation. A block lookup
identifies candidate words for full verification, and a bounded cache groups
identical sequences while preserving the number of contributing fragments.
`fastq_performance.tsv` records scans and reuse. Mapping and reconstruction
have their own runtime and memory costs.

An accepted direct span requires replicated within-read measurements and a
consistent reference nonrepeat length for panel calibration. A graph conflict
or a replicated lower bound above a proposed count can veto that count.
The short-read index also includes unique words spanning a flank–repeat
junction. A count that depends on these read-end matches requires agreement
across the observed spanning sequences. In paired isolate mode, optional
physical fragment limits give a separate interval for unspanned tracts.
Supported molecule or reconstructed-product calls provide a fallback where
landmark sizing is unresolved. A chain alone supplies a conditional estimate
and a partial read can support a lower bound. The graph, physical lengths and
calibrated values appear together in `landmark_distances.tsv`.
[Landmark method and validation](landmark-distances.md)

## Shared observed-reference mapping

FASTQ commands require `--database`. Illumina, ONT, ONT-HQ, and HiFi map directly
to observed amplicons from its per-locus FASTAs. Identical sequences are collapsed
within a locus while retaining every source reference ID. Synthetic repeat
expansions are not used as the sample's allele hypotheses in this path.

The observed target FASTA, metadata, and provenance are written under the
sample's `candidate_mapping/` directory. The existing database candidate assets
remain part of the database format and its compatibility checks; their indexes
are not used for the observed mapping. Minimap2 builds its observed target index
in memory. No reference build migration is required for current-schema databases.

Long reads undergo observed mapping before Sassy primer rescue. Paired short
reads undergo flank recruitment and mate rescue during QC. Both paths measure
molecules with the shared product parser. A reference alignment without a
measurement establishes presence. A separate fallback can retain diagnostic
predictions from adequately flank-supported spanning CIGAR evidence or calibrated
paired lengths. Conflicting measurements and reference-conditioned partial
mappings also retain predictions and uncertainty, with accepted counts left blank.
Only resolved direct measurements or supported reconstructions meeting the call
criteria enter fingerprints and repeat distances. Loci without sample sizing
evidence can retain a prior-only diagnostic prediction when an eligible prior exists.
Primer-recovered long-read products can contribute even when mapping misses them.

Long-read QC uses an indexed temporary disk spool; original FASTQ sequence is
not held as one input list. The observed alignments, with local locus sequences,
are retained in memory for reference classification,
avoiding a second FASTQ mapping. Measured molecule repeat counts also contribute
to reference likelihoods, once per molecule even when both mates align. Sequence
mismatches and ambiguous reference memberships remain available to classification.

minimap2 emits SAM on a pipe. htslib decodes it and writes temporary compressed
BAM. Normal operation removes it; the applicable intermediate/debug flag retains
`candidate_mapping/candidate_alignments.bam`.

The long-read representative-consensus and SNP workflow still runs as a separate
confirmation stage. Its recruitment and representative mappings remain; this
change removes the repeated mapping for reference classification, not every
alignment operation in the long-read pipeline.

See [evidence validation](fastq-evidence-validation.md) for the new status and
sequence tables, bounded refinement, memory limits, and measured tradeoffs.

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
status and evidence columns to distinguish not found, insufficient depth,
presence without sizing, ambiguity, filtering, and mixture evidence.
