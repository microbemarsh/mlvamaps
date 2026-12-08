# FASTQ and amplicon sequencing workflow

FASTQ calling sizes each locus the way the assembly workflow does. For every
panel locus it rebuilds one primer-to-primer product from the reads, then runs
that product through the assembly caller: Sassy primer PCR, the MLVA_finder
product-size formula and the same `--assembly-round-tolerance` rounding. A
`PASS` count is therefore the count an assembly of the same sample gives for
that product. Every other locus with reads still gets its most likely count,
labelled by `status`, `call_confidence` and `estimation_method` (see the status
table below and the [read-pair length model](illumina.md#read-pair-length-model)).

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

Long reads are mapped with the `lr:hq` preset (`--read-technology ont-hq`)
unless `--read-technology` names `ont` (`map-ont`) or `hifi` (`map-hifi`). An
alignment is kept only if it reaches the score of 20 matching bases. Shorter
matches are what most reads of a whole genome share with some locus by chance,
and they carry no locus evidence.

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
| `PASS` | Product rebuilt with at least `--min-depth` molecules (`--short-min-informative-molecules` for Illumina) and sized by the assembly caller. |
| `LOW_DEPTH` | Product rebuilt from fewer molecules. The count is reported; `call_confidence` is `low`. |
| `OUT_OF_RANGE` | Product rebuilt but outside the panel's assembly PCR size bounds; sized directly from its primers. |
| `AMBIGUOUS` | The locus shares primers and flanks with another, so its reads fit both equally; the product rebuilt from them is reported for each. |
| `ESTIMATED` | No single product. The most likely count from the first source that gives one: a read spanning both flank landmarks, candidate paths through the locus graph scored against the reads (short reads), the read-pair length model (paired reads), a landmark chain or fragment range, then the reference-allele likelihood (or the measured tract lower bound). `estimation_method` names the source; `repeat_interval_low`/`repeat_interval_high` give the interval where one exists. |
| `NOT_FOUND` | No reads at the locus. |

`inference_method` names the product source (`complete_product_consensus`,
`local_assembly` or `mapped_window_consensus`). `common_locus_calls.tsv`
keeps the per-locus support counts and `estimation_reason`.
`genotype_evidence.tsv` labels each locus `EXACT`, `RECONSTRUCTED`,
`LOW_COVERAGE`, `ESTIMATED`, `UNRESOLVED` or `AMBIGUOUS_LOCUS`. `sequence_alleles.tsv`
lists identical complete products seen in at least three molecules.
`query_loci.fasta` holds the product behind each `PASS` call.

## 5. Landmark distances

During QC every read also feeds the landmark index. `landmark_distances.tsv`
records flank-to-flank spans, conditional chains and lower bounds on the panel
scale. It never overrides a rebuilt product, but can supply an `ESTIMATED` count
for a locus with none. [Method](landmark-distances.md)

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
| Both have counts and they differ, FASTQ `PASS` | Should not occur for the same product. Compare `product_size_bp` and the product sequences; the assembly may have a different contig or a contig break. |
| Both have counts and they differ, FASTQ not `PASS` | An estimate. Check `estimation_method`, `call_confidence` and the interval; more depth or longer reads usually resolve it. |
| FASTQ has a count, assembly has none | A contig break through the locus or missing primer sites in the assembly. |

On the synthetic challenge fixture (`scripts/fastq_challenge_fixture.py`),
every locus with reads gets a count. Compared with the true alleles, paired
short reads are right at 11 of the 13 loci with reads and long reads at all 13.
[Per-locus table](../reference/assembly-fastq-concordance.tsv). The misses:

- `expansion` (40) and `long_array` (400) with paired reads. Both are longer
  than a fragment and share their motif with eleven other panel loci, so the
  pure-repeat pair count cannot be attributed to either one and is split
  between them. Both are `ESTIMATED` with `low` confidence; the interval for
  `expansion` contains the truth. The fixture also gives every locus the same
  number of fragments regardless of length, which understates a long array's
  pairs compared with a real genome.
- Loci with no reads (`zero_coverage`, `absent`) are `NOT_FOUND`.

### Even-coverage simulation

`scripts/realistic_fastq_benchmark.py` sequences whole simulated genomes at even
40x coverage (16 loci: tracts shorter than a read, between a read and a
fragment, and longer than a fragment; perfect and imperfect units). Truth is
the assembly caller on the true genome; a metagenome is two strains at 70/30
and is scored on the major strain's allele.

| Case | Major allele exact | Notes |
| --- | --- | --- |
| Long reads, isolate | 16/16 | All `PASS`. |
| Long reads, metagenome | 16/16 | All `PASS`; the minor strain is only listed in `secondary_alleles`. |
| Short reads, isolate | 65/80 over five samples (74 within one unit) | All 51 high-confidence calls correct. |
| Short reads, metagenome | 61/80 over five samples (76 within one unit) | All 52 high-confidence calls correct. The second strain's allele is reported at 19 of the 40 loci where it differs; one locus reports a wrong second allele. |

Short-read misses are perfect repeats longer than a read, where only fragment
length and depth can count the units. Imperfect arrays, including ones longer
than a fragment, are resolved from read content. In a mixture, two strains that
differ in such a perfect repeat cannot be separated (15 of the 21 missed second
alleles); the rest are minor strains too thinly covered at 12x.

`tests/test_fastq_assembly_concordance.py` locks in that a `PASS` count never
differs from the assembly and that every locus with reads has a count.
