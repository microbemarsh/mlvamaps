# Output file reference

All generated FASTA and FASTQ artifacts are gzip-compressed by default and use
a matching `.gz` suffix. Input files are never modified.

## Single-sample and batch layouts

A single input writes files directly to the requested output directory:

```text
OUTDIR/
├── report.html
├── calls.tsv
├── mlva_fingerprint.tsv
└── ...
```

A directory or manifest run separates each sample from batch-wide aggregates:

```text
OUTDIR/
├── SAMPLE_A/
│   ├── report.html
│   ├── calls.tsv
│   └── ...
├── SAMPLE_B/
│   └── ...
└── batch_summary/
    ├── batch_status.tsv
    ├── calls.tsv
    ├── mlva_fingerprint.tsv
    └── ...
```

Files below a sample directory contain only that sample. Files below
`batch_summary/` combine available results across the run; failed samples are
recorded in `batch_summary/batch_status.tsv`. The `batch_summary` name is
reserved and cannot be used as a sample ID in a batch.

## Files returned for every call

| File | Meaning |
| --- | --- |
| `calls.tsv` | Compact per-locus result shared by FASTQ and assembly modes. |
| `mlva_fingerprint.tsv` | Wide sample-by-locus repeat-count fingerprint. |
| `mlva_fingerprint_probabilistic.tsv` | Long-form calls with confidence values. |
| `profile_matches.tsv` | Complete machine-readable match table corresponding to the HTML results. Rows are labeled `mlva_profile` for direct repeat-profile comparisons and `mapping_reference` for alignment-based references. Includes every ranked match, metadata, distances, comparison counts, and source-specific support fields. Header-only only when neither `--profiles` nor `--database` supplies reference matches. |
| `profile_match_loci.tsv` | Long-form profile comparison with one row per profile and locus, including query/profile alleles, absolute difference, match status, and profile-allele probability. |
| `report.html` | Self-contained interpretation report with sample findings, locus-quality flags, gel evidence, profile matches, closest reference genomes, and technical tables. |
| `locus_repeat_counts.tsv` | Compact per-locus accepted counts; FASTQ `predicted_repeat_count` and rejection reason remain separate. |
| `allele_probability_distribution.tsv` | One row per observed allele: its share of complete-product molecules (FASTQ) and whether it was selected. |
| `common_locus_calls.tsv` | FASTQ per-locus product call: product source, product size, support counts, allele distribution and `called`/`low_coverage`/`detected_unresolved`/`not_found` status with the reason. |
| `molecule_candidate_evidence.tsv` | Detailed alignment and measurement evidence for each molecule; intended for validation rather than the report. |
| `candidate_mapping/candidate_alignments.bam` | Optional (`--keep-intermediates`) alignments streamed from minimap2 through htslib; removed during normal operation. |
| `short_read_microassembly.fasta` | Short reads with `--keep-intermediates`: products recovered by local assembly. |
| `genotype_evidence.tsv` | FASTQ evidence label (`EXACT`, `RECONSTRUCTED`, `LOW_COVERAGE`, `UNRESOLVED`, `AMBIGUOUS_LOCUS`), independent support, anchors and strands. |
| `sequence_alleles.tsv` | FASTQ complete products identically observed in at least three independent molecules, with SHA-256 identifiers, repeat sequence, pattern, interruptions, and partial terminal bases. |
| `landmark_distances.tsv` | FASTQ diagnostic landmark spans, chains, lower bounds and panel-scale conversions. Never overrides a rebuilt product; can supply an `ESTIMATED` count for a locus with none. |
| `query_loci.fasta`, `taxonomic_query_sequences.fasta` | FASTQ product behind each `PASS` call. |
| `fastq_performance.tsv` | FASTQ mapping, extraction and product-reconstruction timings, mapped-molecule throughput and landmark scan counts. |

## Dataset-level MYOGA export outputs

`mlvamaps export-myoga` reads completed calls and writes the following without
rerunning sample analysis:

| File | Meaning |
| --- | --- |
| `myoga_metadata.tsv` | Original metadata restricted/padded to final tree samples, with canonical `sample_id`, validated `latitude`, and validated `longitude`. |
| `mlva_profiles.tsv` | Sample-by-locus accepted counts, with blanks for withheld FASTQ calls; join `mlva_calls_long.tsv` for diagnostic predictions and rejection reasons. |
| `mlva_calls_long.tsv` | Auditable final sample-by-locus calls retaining available `calls.tsv` evidence fields. |
| `mlva_pairwise_distances.tsv` | Both categorical and repeat-count distance components over shared accepted counts, including unsupported pre-tree pairs. |
| `mlva_distance_matrix.tsv` | Symmetric selected-distance matrix for all samples passing per-sample thresholds, with a zero diagonal and blank cells where no shared accepted count permits a distance. |
| `mlva_nj.tree` | Deterministic neighbor-joining MLVA relatedness tree; absent when no sample passes filtering. |
| `samples_used.tsv` | Final tree sample paths, callability, metadata, and coordinate status. |
| `samples_excluded.tsv` | Tree exclusions and non-fatal geography exclusions with reason codes and details. |
| `export_summary.tsv`, `export_summary.txt` | Machine- and human-readable discovery, filtering, overlap, and output totals. |

With `--combined-markers`, `combined_marker_distance_matrix.tsv` and
`combined_marker_metadata.tsv` retain all discovered valid samples. Pairwise
cells are blank only when neither a shared accepted repeat call nor a shared
recovered SNP sequence permits a distance; the
neighbor-joining tree remains limited to a finite complete submatrix.

`alignment_likelihood_distance_matrix.tsv` compares every discovered sample's
alignment-likelihood/EM composition using Hellinger distance. The matching
pairwise table, metadata, and neighbor-joining tree are also written. This is a
symmetric distance between fitted reference-component profiles, not a genomic
SNP distance; cells remain blank when a sample has no usable `classification.json`.

## Reference builder outputs

| File | Meaning |
| --- | --- |
| `database/LOCUS.fasta.gz` | Gzip-compressed unmasked reference amplicons accepted by `--database`. |
| `database/reference_metadata.tsv` | Metadata normalized to a `reference_id` key. |
| `database/reference_assemblies.tsv` | Reference-ID, source-assembly path, and canonical whole-genome SHA-256 retained for source provenance. |
| `database/competitive_mapping/candidate_contexts.fasta` | Unique observed or synthetic repeat-state sequence hypotheses used for competitive FASTQ mapping. |
| `database/competitive_mapping/candidate_metadata.tsv` | Stable candidate IDs, repeat coordinates/states, background IDs, taxon data, and observed/synthetic status. |
| `database/competitive_mapping/candidate_provenance.tsv` | Candidate-to-reference, taxon, and background relationships retained after sequence deduplication. |
| `database/competitive_mapping/short.mmi` | minimap2 index using `-k 21 -w 11` for Illumina reads. |
| `database/competitive_mapping/long.mmi` | minimap2 index using `-k 11 -w 5` for accurate long/amplicon reads. |
| `database/deacon/reference_genomes.fasta` | Combined real genomes used for broad target-group recruitment; synthetic alleles are excluded. |
| `database/deacon/target_recruitment.idx` | Deacon minimizer index over the real reference genomes. |
| `manifest.json` | Completed schema-2.0 database manifest with checksums, versions, parameters, and asset paths. |
| `reference_build_manifest.tsv` | Per-reference/locus product counts, selected product, primer errors, and exclusion status. |
| `reference_locus_amplifiability.tsv` | Per-locus retained amplicon and genome counts, amplifiable percentage, and `NO_AMPLICONS`, `INSUFFICIENT_REFERENCES`, or `BUILT` tree status. |
| `myoga_metadata.csv` | Metadata with a `genome_id` column matching Newick tip labels. |

## Compact call columns

`calls.tsv` contains:

```text
sample_id
locus_id
present
repeat_count
repeat_count_raw
product_size_bp
read_depth
primary_read_depth
mean_coverage
allele_confidence
second_best_repeat_count
second_best_probability
inference_method
dominant_variant_fraction
num_candidate_variants
num_confirmed_secondary_variants
secondary_alleles
allele_distribution
status
evidence
```

Fields that do not apply to an input mode remain blank. An assembly-only call
has product size but no read depth unless support data are supplied.

### FASTQ calls

A FASTQ count comes from one product per locus rebuilt from reads and sized by
the assembly caller ([FASTQ workflow](../workflows/fastq.md)). The FASTQ tables
use these fields:

| Field | Meaning |
| --- | --- |
| `repeat_count`, `repeat_count_raw`, `product_size_bp` | The count, raw value and (for a rebuilt product) calibrated product size. Filled for every locus with reads; blank only for `NOT_FOUND`. |
| `call_confidence` | `high` for `PASS`. For `graph_path_likelihood` and `graph_path_mixture`, from the allele's posterior probability (in `allele_confidence`): `high` at 0.99 or more, `moderate` at 0.9 or more. `moderate` for an out-of-range or shared-locus product, a direct landmark span or a single-allele length-model interval; `low` otherwise. |
| `predicted_repeat_count` | Same as `repeat_count`; kept for older readers. |
| `repeat_interval_low`, `repeat_interval_high` | 95% interval on the allele scale from the length model, or the plausible known alleles from the reference-allele likelihood; `high` is blank when unbounded. |
| `inference_method`, `estimation_method` | Product source (`complete_product_consensus`, `local_assembly`, `mapped_window_consensus`) or estimate source (`landmark_direct_span`, `graph_path_likelihood`, `graph_path_mixture`, `read_pair_length_model`, `landmark_chain`, `landmark_fragment_range`, `reference_allele_likelihood`, `landmark_lower_bound`). |
| `estimation_reason`, `call_rejection_reason` | Why there is no product, or why its count was not accepted. |
| `read_depth` (`presence_support`) | Distinct molecules detected at the locus. Mates and repeated alignments share one molecule. |
| `primary_read_depth` (`molecule_support`) | Molecules supporting the rebuilt product. |
| `allele_distribution` (`candidate_distribution`) | Product calls: share of complete-product molecules at each measured allele. `graph_path_mixture`: each allele's share of genome copies. `graph_path_likelihood`: posterior of each candidate allele. |
| `secondary_alleles`, `second_best_probability` | The next allele and its share (or, for `graph_path_likelihood`, the runner-up and its posterior). A minority allele is reported here, never as the count. |
| `mixture_status` | `MIXED` when the short-read mixture step found more than one allele; otherwise `SINGLE`. |
| `genotype_status`, `confidence_reason` | Evidence label and explanation from `genotype_evidence.tsv`. |
| `independent_support` | Molecules supporting the product. |

Fingerprints agree with the accepted-count column. Profile matching,
repeat-profile trees, MYOGA distances and SNP-plus-repeat distances exclude
blank counts. Reference classification uses the original alignments and each
molecule's measured count. Missing counts are blank, never zero.

`report.html` shows every panel locus with its accepted count or **Withheld**,
the predicted count, status, support and reason.

## FASTQ outputs

### Illumina-specific evidence

| File | Meaning |
| --- | --- |
| `short_read_qc_summary.tsv` | Input/retained reads and pairs and orphans. Insert-size fields are blank. |
| `short_read_recruitment_summary.tsv` | Unique, ambiguous, discordant, and orphan pair counts per locus. |
| `short_read_mapping_evidence.tsv` | Per-locus state, candidate scores, molecule support, boundary evidence, MAPQ, and context provenance. |
| `short_read_run_metadata.json` | minimap2 and mlvamaps versions, method, configured parameters and database source. |
| `filtered_reads_1.fastq.gz`, `filtered_reads_2.fastq.gz` | Quality-filtered mates, written with fast gzip compression for downstream native recruitment. |
| `filtered_orphan_reads.fastq.gz` | Retained single mates whose partner failed QC; empty when no orphans are present. |
| `sample_summary.tsv` | One normalized sample row for batch aggregation. |
| `myoga_samples.csv` | MYOGA metadata; `genome_id` equals `sample_id` and generated sample tree-tip IDs. |
| `myoga_loci.csv` | Long-form accepted counts, predicted counts, evidence and acceptance fields; also produced by long-read FASTQ calls. |
| `batch_summary/batch_status.tsv` | Success, failure, or resume status for every directory or manifest sample. |

Illumina `calls.tsv` keeps the compact columns and appends read technology,
evidence class, boundary support, informative molecules and failure/warning
fields. `repeat_count_min`/`max` and mixture fields are kept for compatibility
and stay blank or `SINGLE`.

When Illumina mode receives `--database`, the product calls also produce the
standard `classification/` reference-support outputs. Their ranked
`sequence_reference` rows are appended to `profile_matches.tsv` and rendered in
`report.html`.

### Long-read evidence

| File | Meaning |
| --- | --- |
| `qc_summary.tsv` | Input and read-filtering totals. |
| `taxon_screen/taxon_screened_reads.fastq.gz` | Optional reads retained by the target-taxon Deacon pangenome screen. |
| `taxon_screen/taxon_screen_summary.json` | Deacon input/output read and base totals, thresholds and throughput. |
| `filtered_reads.fastq.gz` | Reads retained after length and quality filtering. |
| `primer_rescue.fasta.gz` | Reads sent to whole-read primer rescue. |
| `in_silico_pcr/` | Sassy primer search evidence from primer rescue. |
| `myoga_loci.csv` | Long-form calls with acceptance fields. |

## Assembly outputs

| File | Meaning |
| --- | --- |
| `assembly_amplicons.tsv` | Accepted product coordinates, orientation, size, and primer mismatches. |
| `assembly_amplicons.fasta.gz` | Extracted assembly primer products. |
| `read_support.tsv` | Optional mapped reads and mean coverage per product. |
| `read_support.sam` | minimap2 alignments when `--reads` is used. |
| `in_silico_pcr/` | Sassy-backed primer-search and paired-product evidence (`primers.csv`, `matches.tsv`, and `products.fasta.gz`). |
| `legacy_output.csv` | Historical row-oriented locus details, including zero-based primer positions and mismatch display. |
| `legacy_mlva_analysis.csv` | Historical wide repeat-count layout. |
| `legacy_predicted_pcr_sizes.csv` | Historical wide product-size layout. |
| `legacy_primer_mismatches.txt` | Historical primer mismatch summary. |

For a directory input containing assemblies, mlvamaps also writes
`batch_summary/MLVA_analysis_<input-directory>.csv`.
It combines all per-assembly `legacy_mlva_analysis.csv` rows in deterministic
filename order and assigns the historical zero-padded `key` values.

## FASTQ call statuses

| `calls.tsv` status | Meaning |
| --- | --- |
| `PASS` | Product rebuilt with at least `--min-depth` molecules (`--short-min-informative-molecules` for Illumina) and sized by the assembly caller. |
| `LOW_DEPTH` | Product rebuilt from fewer molecules. The count is reported; `call_confidence` is `low`. |
| `OUT_OF_RANGE` | Product rebuilt but outside the panel's assembly PCR size bounds; sized directly from its primers. |
| `AMBIGUOUS` | The locus shares primers and flanks with another, so its reads fit both equally; the product rebuilt from them is reported for each. |
| `ESTIMATED` | No single product. The most likely count from the first source that gives one: a read spanning both flank landmarks, candidate paths through the locus graph scored against the reads (short reads), the read-pair length model (paired reads), a landmark chain or fragment range, then the reference-allele likelihood (or the measured tract lower bound). `estimation_method` names the source; `repeat_interval_low`/`repeat_interval_high` give the interval where one exists. |
| `NOT_FOUND` | No reads at the locus. |

| `genotype_evidence.tsv` status | Meaning |
| --- | --- |
| `EXACT` | `PASS`, with at least `max(3, --min-depth)` independent complete products agreeing on the count and no quality flags or ambiguous bases. Evidence criteria, not a calibrated error guarantee. |
| `RECONSTRUCTED` | `PASS` from a consensus or local assembly that does not meet `EXACT`. |
| `LOW_COVERAGE` | `LOW_DEPTH` call. |
| `ESTIMATED` | `ESTIMATED` call from the read-pair length model. |
| `UNRESOLVED` | No product; the reason is given. |
| `AMBIGUOUS_LOCUS` | Only molecules shared with another locus; they do not support either. |

Sequence allele IDs hash the observed complete product, including flanks.
Distinct products can have the same repeat count. TSV replacement is atomic per
file; the output directory is not a transactional snapshot of a whole run.

## Assembly call statuses

| Status | Meaning |
| --- | --- |
| `PASS` | Product found and repeat count calculated. |
| `NOT_FOUND` | No product was eligible for the historical assembly repeat-count rule. Candidate products can still appear in `assembly_amplicons.tsv` when repeat calibration is unavailable or the raw repeat count is 100 or greater. |

### Coverage-gated missing-locus evidence

When read coverage passes the configured gate, confidently undetected loci
contribute a reference-specific log-likelihood penalty. This heuristic does not
establish biological absence. Assembly inputs do not use this gate. The
classification table records the settings, affected loci and penalty; these
penalties never enter repeat-profile trees. See [the model](../concepts/mapping-classification.md).

## Mapping classification (default with a sequence database)

| File under `classification/` | Meaning |
| --- | --- |
| `mapping_reference_matches.tsv` | Ranked reference groups with joint log likelihood, model weight, EM fraction, equivalent IDs and missing-locus penalty. |
| `molecule_reference_likelihoods.tsv.gz` | Original per-molecule/reference log scores before the sample-level missing-locus penalty. |
| `observed_reference_vntrs.fasta` and `observed_reference_metadata.tsv` | Actual observed mapping targets and their reference/locus membership; no synthetic alleles. |
| `assembly_reference_evidence.tsv` and `query_amplicons.fasta` | Assembly-only reference-relative mismatch counts, CIGARs, repeat differences and observed query products. |
| `closest_reference_bands.tsv` | Amplicon sizes and repeat counts for the leading reference, used in the report gel. |
| `classification.json` | Error-rate estimates, coverage gate, penalties, grouped results and EM objective/convergence diagnostics. |
| `taxonomic_identification.tsv` and `taxonomic_identification_evidence.tsv` | Closest-reference identification and ranked reference-group evidence, with equivalent reference IDs, optional taxon annotations and model support. Species support is not pooled. |
| `mlva_profiles.tree` | Newick neighbor-joining tree of observed repeat profiles; no classification likelihoods or absence penalties enter it. |
| `mlva_profile_distances.tsv` and `mlva_profile_tree_metadata.tsv` | Distance matrix and metadata whose IDs match the tree tips. |
| `mlva_profile_tree_status.tsv` | Locus set, distance definition, and explicit reason when no profile tree is available. |

Mapping results appear as `match_type=mapping_reference` in `profile_matches.tsv`.
The distance is negative joint log likelihood, not the legacy normalized
SNP/repeat distance. In mixed mode rank follows the fitted component fraction,
so distance alone need not be monotonic in rank. `equivalent_references` lists
IDs the evidence cannot distinguish; `reference_id` is only a representative.
Use the `mapping_reference_matches` result key; legacy combined-marker
keys and phylogenetic typing outputs are removed.

See [mapping classification and profile trees](../concepts/mapping-classification.md)
for the likelihood model, defaults, interpretation, and multi-sample MYOGA export.
