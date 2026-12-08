# How mlvamaps workflows work

This guide traces how `mlvamaps call` sizes repeats for FASTQ and assembly
inputs. Both use the same sizing rule: a primer-to-primer product goes through
Sassy PCR, the MLVA_finder product-size formula and assembly rounding. An
assembly supplies the product from contigs; a FASTQ sample rebuilds it from
reads. The source trace below links each stage to its implementation.

## Choose an input path

| Workflow | CLI selector | Required resources | Source of the repeat count |
| --- | --- | --- | --- |
| Short-read FASTQ | `-i sr --fq1 R1.fastq.gz [--fq2 R2.fastq.gz]` | Completed `--database` | Product rebuilt from complete reads/merged pairs or a local assembly, sized by the assembly caller |
| Long-read/amplicon FASTQ | `-i reads.fastq.gz` | Completed `--database` | Consensus of complete read products (or mapped windows), sized by the assembly caller |
| Assembly FASTA | `-i assembly.fasta` | `-p panel.tsv` or a database containing its panel | Selected primer-bounded assembly product |

Use `-i sr` for single-end short reads as well as paired reads. A FASTQ supplied
directly to `-i` enters the long-read workflow; read length does not select the
short-read caller automatically. Compression does not change routing.

FASTQ commands load `reference_panel.tsv` from the database unless an explicit
panel is supplied. Assembly calling can run without a database; adding one
enables sequence-based reference classification. Repeat sizing also needs panel
calibration or repeat/flank metadata: primer sequences alone do not define an
MLVA allele scale.

```mermaid
flowchart TD
    CLI[mlvamaps call] --> Route{Input selector}
    Route -->|Paired or single short reads| QC[FASTQ quality filtering]
    Route -->|Long reads| QC
    Route -->|Assembly FASTA| AS[Contig products]
    QC --> Map[Map to observed references and measure molecules]
    DB[Reference panel and observed locus sequences] --> Map
    QC --> LM[Landmark index of flank words]
    Map --> Rebuild[Rebuild one product per locus]
    Rebuild -->|Product rebuilt| Size[Sassy PCR and MLVA_finder product sizing]
    AS --> Size
    Rebuild -->|No product| Est["Estimate: landmarks, graph paths, read-pair lengths, reference alleles"]
    LM --> Est
    Size --> Calls[Calls and fingerprint]
    Est -->|ESTIMATED| Calls
    Map --> Typing[Reference classification]
    AS -->|With database| Typing
    Calls --> Report[Profile comparison and HTML report]
    Typing --> Report
```

## What FASTQ workflows share

The mapping targets are the database's **observed per-locus amplicon sequences**.
Identical sequences within a locus share one target and keep all source
reference IDs. The caller writes the targets and their metadata to
`candidate_mapping/`; minimap2 builds the index in memory. The database's
`competitive_mapping/` assets are still checked by CLI validation but do not
supply FASTQ mapping or counts.

1. Map retained reads against the observed targets with minimap2, keeping
   alternative reference alignments. SAM is decoded through htslib into a
   temporary BAM.
2. Cut each mapped read to its locus window and measure it with the shared
   product parser. A read with both primers is a complete product. Two mates
   and repeated reference alignments count as one molecule.
3. Rebuild one product per locus, taking the first with at least `--min-depth`
   molecules (`--short-min-informative-molecules` for Illumina):
   a SPOARS POA consensus of complete products at the modal allele (±1 unit);
   a short-read local assembly; a POA consensus of mapped locus windows.
   POA uses at most `--fastq-max-refinement-reads` reads, best quality first.
4. Size that product with `call_query_products`, the assembly caller's code
   (`pcr_rows_to_products` and `legacy_assembly_call_rows`).
5. Write `common_locus_calls.tsv`, `molecule_candidate_evidence.tsv`,
   `genotype_evidence.tsv`, `sequence_alleles.tsv`, `landmark_distances.tsv` and
   the public call tables. `query_loci.fasta` holds the product behind each
   `PASS` call.

| Status | Meaning |
| --- | --- |
| `PASS` | Product rebuilt with at least `--min-depth` molecules (`--short-min-informative-molecules` for Illumina) and sized by the assembly caller. |
| `LOW_DEPTH` | Product rebuilt from fewer molecules. The count is reported; `call_confidence` is `low`. |
| `OUT_OF_RANGE` | Product rebuilt but outside the panel's assembly PCR size bounds; sized directly from its primers. |
| `AMBIGUOUS` | The locus shares primers and flanks with another, so its reads fit both equally; the product rebuilt from them is reported for each. |
| `ESTIMATED` | No single product. The most likely count from the first source that gives one: a read spanning both flank landmarks, candidate paths through the locus graph scored against the reads (short reads), the read-pair length model (paired reads), a landmark chain or fragment range, then the reference-allele likelihood (or the measured tract lower bound). `estimation_method` names the source; `repeat_interval_low`/`repeat_interval_high` give the interval where one exists. |
| `NOT_FOUND` | No reads at the locus. |

A locus has one count: the majority product, or for short-read metagenomes the
allele with the largest share of the fitted mixture. Other alleles appear in
`secondary_alleles` and `allele_distribution`. Missing counts are never converted to zero.

During QC, every read also feeds a landmark index (exact flank and interruption
words). `landmark_distances.tsv` records physical spans, chains and lower
bounds, and `fastq_performance.tsv` records scan counts. Landmarks never
override a rebuilt product, but can supply an `ESTIMATED` count for a locus with
none. [Landmark method](docs/workflows/landmark-distances.md)

## Short-read FASTQ

```bash
mlvamaps call --database references -i sr \
  --fq1 sample_R1.fastq.gz --fq2 sample_R2.fastq.gz \
  --sample-mode isolate --sample-id sample -o results/short -t 8
```

Omit `--fq2` for single-end data. Interleaved input is not supported.

```mermaid
flowchart TD
    Input[R1 and optional R2] --> QC[Validate pairs, trim if requested, filter]
    QC --> Recruit[Flank-seed recruitment]
    QC --> Map[Competitive mapping, including orphans]
    QC --> Scan[Landmark index and repeat-pair counts]
    Map -->|Add mapped fragments| Recruit
    Map --> Measure[Measure reads and merged pairs]
    Recruit --> Measure
    Measure -->|Enough complete products| Product[Product consensus]
    Recruit -->|Otherwise| Local[Bounded local assembly]
    Local -->|One covered path| Product
    Local -->|No single path| Window[Mapped-window consensus]
    Window -->|Enough agreeing windows| Product
    Product --> PCR[Assembly PCR and sizing]
    PCR -->|PASS or LOW_DEPTH| Output[Calls, fingerprint and report]
    Window -->|No product| Estimate["Estimate from the first source that gives a count:<br/>1. read spanning both flank landmarks<br/>2. candidate graph paths, or a strain mixture<br/>3. read-pair length model, paired reads<br/>4. landmark chain or fragment range<br/>5. reference-allele likelihood or tract lower bound"]
    Scan --> Estimate
    PCR -.->|Known tracts calibrate fragment lengths| Estimate
    Estimate -->|ESTIMATED| Output
    Map -->|Reuse alignments| Classify[Reference classification]
    Classify --> Output
```

1. **Validate and filter.** Paired files must have equal record counts and
   matching normalized IDs. Defaults keep reads of at least 40 bases and mean
   Q15; 3-prime trimming is off unless requested.
2. **Recruit during QC.** `FlankRecruiter` looks up 21-base seeds from observed
   reference flanks and panel primers/flanks, excluding seeds shared across loci
   or found inside repeats. A pair whose seeds identify one locus keeps both
   mates.
3. **Map and measure.** Mapping uses the Illumina preset; orphan mates are mapped
   as unpaired reads under their original molecule IDs. Individual reads and
   uniquely merged pairs are measured; repeat-only overlaps are rejected.
   Mapper recruitment needs 21 aligned flank bases, 90% identity outside repeat
   indels and a ten-point margin over other loci.
4. **Local assembly.** Without enough complete products, the recruited
   fragments build a bounded k-mer graph (41 bases up to read length minus ten,
   at most 151). Only one covered, acyclic path between terminal seeds is
   accepted; reference bases never fill gaps. `--short-no-assembly` skips this.
5. **Size, classify, export.** The product goes through assembly PCR. Outputs
   also include short-read QC, recruitment summaries, sample summaries and
   MYOGA-compatible metadata.

| Inspect | What it explains |
| --- | --- |
| `short_read_qc_summary.tsv` | Filtering and pair retention |
| `short_read_recruitment_summary.tsv` | Per-locus recruitment |
| `common_locus_calls.tsv` | Product source, support counts and the reason a count is blank |
| `molecule_candidate_evidence.tsv` | Mapping and measured repeat evidence per molecule |
| `landmark_distances.tsv` | Diagnostic physical tract measurements |
| `query_loci.fasta` | Products behind `PASS` calls |

`--keep-intermediates` keeps filtered FASTQ files, the candidate BAM and
`short_read_microassembly.fasta`. See the [Illumina guide](docs/workflows/illumina.md).

## Long-read and amplicon FASTQ

```bash
mlvamaps call --database references -i sample.fastq.gz \
  --sample-mode isolate --sample-id sample -o results/long -t 8
```

```mermaid
flowchart TD
    Input[Long-read FASTQ] --> Screen[Optional Deacon target screen]
    Screen --> QC[Length and mean-quality filtering]
    QC --> Map[Observed-reference mapping]
    QC --> Scan[Landmark index]
    Map --> Measure[Measure locus windows]
    QC -->|Reads without a complete product| Rescue[Whole-read primer rescue]
    Measure --> Product[Product or window consensus]
    Rescue --> Product
    Product --> PCR[Assembly PCR and sizing]
    PCR -->|PASS or LOW_DEPTH| Report[Calls, fingerprint and report]
    Product -->|No product| Estimate["Landmark span or chain, then reference-allele likelihood or tract lower bound"]
    Scan --> Estimate
    Estimate -->|ESTIMATED| Report
    Map -->|Reuse alignments| Classify[Reference classification]
    Classify --> Report
```

1. **Screen and filter.** An explicit Deacon screen can precede QC; metagenome
   mode uses the database's recruitment index when present. QC streams reads
   into an indexed temporary spool and writes `filtered_reads.fastq.gz` and
   `qc_summary.tsv`. Defaults keep 50–100,000-base reads with mean Q15.
2. **Map and measure.** Map once to the observed loci. CIGAR coordinates
   constrain flank searches. `--read-technology ont`, `ont-hq` or `hifi` selects
   the preset (`ont-hq`, minimap2 `lr:hq`, when not given); `--recruitment-preset`
   overrides it. An alignment needs the score of 20 matching bases to be kept.
3. **Rescue.** Reads without a measured complete product enter whole-read Sassy
   PCR (`primer_rescue.fasta.gz`, `in_silico_pcr/`).
4. **Rebuild and size** as in the shared steps above.
5. **Classify and export.** Classification reuses the alignments and measured
   molecule counts.

## Assembly FASTA

```bash
mlvamaps call -p panel.tsv -i assembly.fasta \
  --sample-id sample -o results/assembly -t 8
```

Add `--database references` for reference classification, or use it in place of
`-p` when its saved panel is suitable. Optional `--reads support.fastq.gz` or
`--bam assembly_reads.bam` adds depth support; these options are mutually exclusive.

```mermaid
flowchart TD
    Input[Assembly FASTA and panel] --> PCR[Sassy primer search and product pairing]
    PCR --> Products[All recovered candidate amplicons]
    Products --> Select[Historical MLVA_finder product selection]
    Select --> Count[Calibrated product length and repeat rounding]
    Products --> Depth[Optional FASTQ mapping or SAM/BAM overlap depth]
    Count --> Calls[Calls and fingerprint]
    Depth -->|Annotate support| Calls
    Select -->|With database| Align[Parasail alignment to observed locus references]
    Align --> Classify[Isolate reference classification]
    Calls --> Report[Profile matches, legacy tables and report]
    Classify --> Report
```

1. **Find products.** Use the same Sassy-backed PCR engine, searching configured
   primer expansions with the historical strand and pairing rules. The CLI
   default permits two edits per primer. Assembly PCR permits interior `N`
   gaps and uses global product bounds covering the historical allele range;
   it does not apply each locus's rich-panel product bounds at this stage.
2. **Select the assembly product.** Preserve MLVA_finder behavior: use the first
   successful primer-error round with its strand and equal-length-match
   precedence, then choose the smallest raw allele on the last eligible FASTA
   record. Eligible raw counts must be below 100. This is historical product
   selection, so contig order can matter when several products qualify.
3. **Convert size to repeats.** With historical panel calibration, calculate
   `abs(nominal_repeat_units + (product_size_bp - expected_product_size_bp) / repeat_unit_length_bp)`.
   The shared conversion helper also supports nonrepeat/flank-based sizing when
   historical calibration is absent. Default rounding uses strict 0.25-unit
   integer boundaries, otherwise the intervening half allele;
   `--assembly-round-tolerance 0` preserves raw counts. The same conversion and
   rounding convention applies to direct FASTQ product measurements.
4. **Annotate optional support.** FASTQ support maps to extracted products with
   minimap2. Existing assembly-aligned SAM/BAM support is measured by overlap
   with product coordinates. Neither changes the selected product or count.
5. **Classify and export.** With a database, globally align selected product
   sequences to observed references at the same locus using Parasail. Feed that
   evidence into isolate reference classification. Write standard calls,
   fingerprints, profile comparisons, legacy compatibility tables, and the report.

Assembly statuses are `PASS` and `NOT_FOUND`. Here `NOT_FOUND` means no product
qualified for repeat-count selection; a recovered product can still appear in
the amplicon table when its count cannot be calculated or is out of the
historical range.

| Inspect | What it explains |
| --- | --- |
| `assembly_amplicons.tsv` and `assembly_amplicons.fasta.gz` | All recovered products and coordinates |
| `calls.tsv` | Selected product, raw/called repeat count, and optional depth |
| `read_support.tsv` | Optional read support |
| `classification/assembly_reference_evidence.tsv` | Reference-relative sequence and repeat differences |
| `legacy_output.csv` and `legacy_mlva_analysis.csv` | Historical compatibility views |

See the [assembly guide](docs/workflows/assembly.md) for the detailed PCR rules
and additional compatibility outputs.

## Reference matches and final results

Reference classification combines sequence differences and repeat-length
evidence. FASTQ passes measured counts once per molecule; unmeasured alignments
can still inform classification. Isolate
mode ranks a single-source interpretation; metagenome mode fits reference
fractions with EM. Indistinguishable references remain grouped, an unclassified
component remains available, and missing-locus penalties are gated by coverage.
The model's support is conditional on the supplied reference catalog.

Start with `report.html`, `calls.tsv`, `locus_repeat_counts.tsv`, and
`mlva_fingerprint.tsv`. Use `classification/mapping_reference_matches.tsv` for
ranked reference groups, `classification/molecule_reference_likelihoods.tsv.gz`
for their underlying evidence, and `classification/classification.json` for
model diagnostics. `profile_matches.tsv` combines optional repeat-profile
comparisons with sequence-reference results. Profile trees visualize repeat
similarity and do not determine classification.

Single-input runs write directly to `-o`. Directory and manifest runs isolate
samples under `OUTDIR/<sample_id>/` and aggregate results in `batch_summary/`.
See [workflow architecture](docs/workflows/architecture.md) for thread allocation
and [output reference](docs/reference/outputs.md) for complete file descriptions.

## Source trace and checks

| Stage | Source entry points |
| --- | --- |
| CLI routing and database validation | [cli.py](mlvamaps/cli.py): `_resolve_call_args`, `_run_short_input`, `_run_single_input` |
| Short-read orchestration and QC | [short_reads.py](mlvamaps/short_reads.py): `run_short_read_call`, `qc_read_pairs`; [short_read_mapping.py](mlvamaps/short_read_mapping.py): `run_mapping_short_read_call` |
| Short-read recruitment and local assembly | [short_read_fragments.py](mlvamaps/short_read_fragments.py): `FlankRecruiter`, `assemble_fragments` |
| Long-read orchestration | [pipeline.py](mlvamaps/pipeline.py): `run_call` |
| Landmark distances and estimates | [landmark_distances.py](mlvamaps/landmark_distances.py): `LandmarkAccumulator`; [landmark_call.py](mlvamaps/landmark_call.py): `write_landmark_distances`; [allele_inference.py](mlvamaps/allele_inference.py): `apply_landmark_estimates` |
| Shared FASTQ driver and product calls | [unified_fastq.py](mlvamaps/unified_fastq.py): `run_unified_fastq_inference`; [allele_inference.py](mlvamaps/allele_inference.py): `product_calls`; [mapped_reconstruction.py](mlvamaps/mapped_reconstruction.py): `call_query_products` |
| Product measurement and rounding | [locus_measurement.py](mlvamaps/locus_measurement.py): `measure_locus_product`, `find_anchor`; [calling.py](mlvamaps/calling.py): `assembly_equivalent_product_allele`, `legacy_round_repeat_count` |
| PCR batching and native search | [in_silico_pcr.py](mlvamaps/in_silico_pcr.py): `_product_rows`, `_record_batch_product_rows`; [sassy_cli.py](mlvamaps/sassy_cli.py): `Searcher.prime_many` |
| Assembly selection and outputs | [assembly_call.py](mlvamaps/assembly_call.py): `run_assembly_call`, `legacy_assembly_call_rows` |
| Observed targets and classification | [mapping_classification.py](mlvamaps/mapping_classification.py): `observed_reference_contexts`, `run_mapping_classification`, `classify_molecules` |

The implementation also avoids unnecessary short-window Sassy launches with an
in-process edit-distance existence check; accepted approximate matches still
use Sassy coordinates and traceback. The batching and precheck changes affect
execution cost, not the evidence required for a count.

Existing synthetic checks cover FASTQ/assembly concordance, primer indels,
novel and fractional alleles, primer rescue without mapping, native batch
equivalence, and anchor filtering. To run those checks with native dependencies
on `PATH`:

```bash
python -m pytest -q tests/test_fastq_assembly_concordance.py \
  tests/test_short_read_fragments.py tests/test_sassy_cli.py tests/test_short_read_runtime.py
```

Native-dependent tests skip when their tools are unavailable. These tests and
the source trace do not establish accuracy or throughput on the user's server
datasets.
