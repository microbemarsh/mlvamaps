# FASTQ and amplicon sequencing workflow

FASTQ calling sizes each locus the way the assembly workflow does. For every
panel locus it rebuilds one primer-to-primer product from the reads, then runs
that product through the assembly caller: Sassy primer PCR, the MLVA_finder
product-size formula and the same `--assembly-round-tolerance` rounding. A
FASTQ count is therefore either the count an assembly of the same sample gives
for that product, or blank. The one exception is paired short reads with no
rebuildable product: a read-pair length model gives an `ESTIMATED` value
([Illumina workflow](illumina.md#read-pair-length-model)).

FASTQ calling requires a completed `--database`.

```bash
mlvamaps call --database reference_build -i sample.fastq.gz -o results --sample-mode isolate
```

For paired or single-end short reads, see the [Illumina workflow](illumina.md);
it uses the same caller.

## 1. Load the panel and filter reads

The database's `reference_panel.tsv` supplies primers, flanks, repeat
calibration and fingerprint order unless `-p` supplies an explicit panel. The
per-locus FASTAs supply the observed mapping targets. Every panel locus remains
in the output, including loci with no reference product or no reads.

An optional Deacon target screen can precede QC. In `metagenome` mode an
available database recruitment index is used automatically. Reads then pass the
length and mean-quality filters (`qc_summary.tsv`, `filtered_reads.fastq.gz`).

## 2. Map and measure molecules

Minimap2 maps retained reads against the observed database amplicons.
Identical sequences within a locus share one target and keep all source
reference IDs. The target FASTA, metadata and provenance are written under
`candidate_mapping/`.

Each mapped read is cut to its locus window and measured with the shared
product parser. A read containing both primers is a *complete product*. Long
reads without a complete product also go through Sassy whole-read primer
rescue, so a product can be measured even when mapping misses the read.
Disjoint locus intervals on one genomic read count once for each locus;
overlapping competing loci stay ambiguous and do not vote.

`molecule_candidate_evidence.tsv` lists every molecule observation.

## 3. Rebuild one product per locus

The product comes from the first source with at least `--min-depth` supporting
molecules (default 3):

1. **Complete products.** Molecules are grouped by measured allele. The modal
   allele and molecules within one repeat unit of it are merged with a SPOARS
   POA consensus (at most `--fastq-max-refinement-reads`, best quality first).
   A second allele further away is left out, as an assembler keeps the
   majority haplotype; it remains visible in `secondary_alleles` and
   `allele_distribution`.
2. **Short-read local assembly.** See the [Illumina workflow](illumina.md).
3. **Mapped locus windows.** A POA consensus of the mapped windows, grouped by
   length within one repeat unit. This corrects read errors in primer sites
   that stop individual reads from counting as complete products.

If none reaches `--min-depth` but complete products exist, their consensus is
still sized and reported as `LOW_DEPTH` with `predicted_repeat_count` only.

## 4. Size the product with the assembly caller

The rebuilt product goes through `call_query_products`, which is the assembly
caller's code: Sassy PCR with `--max-primer-mismatches`, MLVA_finder product
size, the 100-repeat ceiling and rounding. Calls carry these statuses:

| `calls.tsv` status | Meaning |
| --- | --- |
| `PASS` | Product rebuilt with at least `--min-depth` molecules; the count is in the fingerprint. |
| `LOW_DEPTH` | Product sized, too few molecules. Count blank; `predicted_repeat_count` holds the value. |
| `PRESENT_COUNT_UNKNOWN` | Reads at the locus but no product, or the product failed PCR. `evidence` says why. |
| `ESTIMATED` | Paired short reads, no product: read-pair length model. Count filled only when its whole 95% interval is one allele; otherwise blank, with `predicted_repeat_count` and `repeat_interval_low`/`repeat_interval_high`. |
| `NOT_FOUND` | No reads at the locus. |

`inference_method` names the product source (`complete_product_consensus`,
`local_assembly` or `mapped_window_consensus`). `common_locus_calls.tsv`
keeps the per-locus support counts and `estimation_reason`.
`genotype_evidence.tsv` labels each locus `EXACT`, `RECONSTRUCTED`,
`LOW_COVERAGE`, `ESTIMATED`, `UNRESOLVED` or `AMBIGUOUS_LOCUS`. `sequence_alleles.tsv`
lists identical complete products seen in at least three molecules.
`query_loci.fasta` holds the product behind each `PASS` call.

## 5. Landmark distances (diagnostic)

During QC every read also feeds the landmark index. `landmark_distances.tsv`
records flank-to-flank spans, conditional chains and lower bounds on the panel
scale. It is a diagnostic table and never sets or withholds a call.
[Method](landmark-distances.md)

## 6. Classify against references

Reference classification reuses the alignments from step 2; it does not map
the FASTQ again. Sequence mismatches and each molecule's measured repeat count
inform reference likelihoods once per molecule. Outputs are under
`classification/`.

## 7. Results

Start with `report.html`, `calls.tsv`, `mlva_fingerprint.tsv` and
`locus_repeat_counts.tsv`. Fingerprints and repeat distances contain `PASS`
counts only. Use the same panel and `--assembly-round-tolerance` when
comparing FASTQ and assembly fingerprints.

## Assembly and FASTQ concordance

Compare FASTQ and assembly results for the same samples:

```bash
python scripts/compare_short_read_results.py compare \
  --assembly /path/to/assembly_results --reads /path/to/read_results > concordance.json
```

Check `sample_matching` first. `matched_cohort` gives per-locus discordance,
FASTQ call rate among assembly-counted loci and exact agreement.

| Observed difference | What to check |
| --- | --- |
| Assembly has a count, FASTQ is blank | The `evidence` reason: too few molecules, no read containing a primer, or (short reads) a local-assembly failure. |
| Both have counts and they differ | Should not occur for the same product. Compare `product_size_bp` and the product sequences; the assembly may have a different contig or a contig break. |
| FASTQ has a count, assembly has none | A contig break through the locus or missing primer sites in the assembly. |

On the synthetic challenge fixture (`scripts/fastq_challenge_fixture.py`),
compared with an assembly of the true products, FASTQ agrees at 8/15 loci for
paired short reads and 11/15 for long reads, and never reports a different
count. [Per-locus table](../reference/assembly-fastq-concordance.tsv). The
remaining blanks are:

- short-read arrays about as long as a read, and 4%-error reads, which the
  in-house local assembler cannot resolve;
- coverage below `--min-depth`, or none;
- two panel loci with identical primers and flanks.

Reads with the primers trimmed off cannot give a count, just as a contig
without primer sites cannot. `tests/test_fastq_assembly_concordance.py` locks
in the "never a different count" property.
