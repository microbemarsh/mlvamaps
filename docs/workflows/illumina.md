# Illumina short-read workflow

Short reads use the same caller as long reads: each locus gets one rebuilt
primer-to-primer product, sized by the assembly caller. Because a short read
rarely spans a whole product, the product usually comes from a local assembly
of the locus's recruited fragments, which is what shovill does genome-wide.
See the [FASTQ workflow](fastq.md) for product sources, statuses and outputs.

## Command line

All FASTQ modes require a completed `--database`. The saved panel is used when
`-p` is omitted.

```bash
mlvamaps call -p panel.tsv -i sr \
  --fq1 SRR000001_1.fastq.gz \
  --fq2 SRR000001_2.fastq.gz \
  --profiles profiles.tsv \
  --database reference_build \
  --sample-metadata metadata.tsv \
  --sample-id SRR000001 --sample-mode isolate \
  -o results/SRR000001 -t 8
```

For single-end data, omit `--fq2`. Mates are not inferred from filenames and
interleaved FASTQ is not supported. Pair files must have equal record counts and
matching normalized IDs at every record.

For several paired samples in one directory:

```bash
mlvamaps call --database reference_build -i short_read_directory/ --short-reads \
  --sample-metadata metadata.tsv -o results -t 32
```

This pairs exact `PREFIX_1.fastq.gz` / `PREFIX_2.fastq.gz` names, uses `PREFIX`
as the sample ID, and fails before analysis if a mate is missing. Discovery is
non-recursive.

## QC

The defaults require 40 post-trim bases and mean Q15. Three-prime trimming is
off unless `--short-trim-quality` is set. With the default
`--short-min-pair-retention 0.5`, a good mate is kept as an orphan when its mate
fails. `short_read_qc_summary.tsv` reports input, rejected, retained and orphan
counts.

## Flank recruitment and mapping

During QC, a literal-prefix trie searches both mates for 21-base seeds from the
observed reference flanks and the panel's primers and flanks. Seeds shared
between loci, low-complexity seeds and seeds found inside configured repeats are
excluded. Either mate can identify a locus; both mates are kept, including
repeat-only, soft-clipped and unmapped mates. One fragment counts once.

Filtered mates and orphans are then mapped competitively to the observed
database amplicons with minimap2. Mapper-only recruitment needs at least 21
aligned bases outside the repeat and 90% identity outside repeat-length indels.
The same alignments are reused for reference classification.

## Rebuilding the product

1. **Complete products in reads.** A read, or a uniquely merged overlapping
   pair, that contains both primers is a complete product. With at least
   `--short-min-informative-molecules` (default 3) agreeing products, their
   consensus is the product.
2. **Local assembly.** Otherwise the locus's recruited fragments go into an
   in-process de Bruijn graph using both mates. Words start at 41 bases and grow
   by 20 up to the read length minus ten (at most 151). Edges need two distinct
   fragments. Only a single covered, acyclic path between terminal 21-base
   reference seeds is accepted; every base comes from reads, so sample SNPs and
   indels are kept. Pools above 2,000 fragments keep two representatives per
   identical sequence pattern, which preserves every edge with support of at
   least two. Limits of 50,000 edges and eight flank backgrounds bound the work.
3. **Mapped-window consensus**, as for long reads.

`--short-no-assembly` skips step 2. `--keep-intermediates` writes assembled
products to `short_read_microassembly.fasta` and keeps the filtered reads and
`candidate_mapping/candidate_alignments.bam`.

When the graph cannot give one path, `evidence` names the reason: `repeat cycle`, `competing paths`, `no path`,
`insufficient coverage`, `short anchors`, `ambiguous flanks`, `graph limit` or
`fragment diversity limit`. This is the main gap against shovill: arrays about
as long as a read, and noisy reads, often fail here. These loci then get an
`ESTIMATED` count: first from a read spanning both flank landmarks, then from
candidate paths through the same graph, then (paired reads) the read-pair
length model, then landmark chains or fragment ranges, and finally the
reference-allele likelihood.

## Candidate paths

Where the graph forks or cycles, `candidate_paths` enumerates every bounded
flank-to-flank walk instead of stopping: each branch at a fork, and each number
of turns around a repeat cycle. It tries the largest word size first, needs two
molecules per edge, and drops a branch with under 10% of its strongest
sibling's support (recurrent sequencing errors). Read pairs lying wholly inside
the tract, which no flank can recruit, are added to the locus's fragments so a
tract longer than a fragment still joins across its middle. More than 512 walks
or 2,000,000 graph steps abandons the locus to the next estimate.

`path_log_likelihoods` then scores each walk against the fragments themselves:

- **Read content:** each read is placed on the walk with at most three
  mismatches. A read that fits another walk but not this one is strong evidence
  against it. This uses whole reads, so it resolves variant units that the
  graph's word size cannot.
- **Fragment length:** each placed pair implies a fragment length, scored
  against the sample's fitted library. A read in a perfect repeat is summed over
  every position it fits.
- **A mate beyond the product:** the fragment must be long enough to carry it
  past the walk's end.
- **Depth:** each base of tract is charged the fragments it should have
  produced at the sample's fragment start rate, which stops a longer walk from
  winning only because reads fit it in more places.

Each allele takes its best walk's score, giving a posterior over alleles
(`allele_confidence`; `high` at 0.99 or more, `moderate` at 0.9 or more). The
best walk of the best allele is sized by the assembly caller, and the 95%
credible set is in `repeat_interval_low`/`repeat_interval_high`. Unpaired reads,
or a sample with no fitted library, use read content only and report a count
only when one allele has at least 0.9 of the posterior.

Limits:
- These scores assume one genome; `--sample-mode metagenome` uses the mixture
  step below instead.
- A perfect repeat longer than a read is decided by fragment length and depth
  alone. With units under about 20 bp this is often one unit off at 40x; the
  posterior is then spread and the confidence is `low`.
- Loci sharing a motif cannot keep interior pairs, so their arrays longer than
  a fragment rely on the pooled pair count.

## Mixtures of strains

With `--sample-mode metagenome` a locus may hold several alleles, and scoring
the reads as one genome fails: a second strain's reads count as evidence
against the major allele. So the candidate paths are scored per fragment
(`fragment_log_likelihoods`) and `fit_mixture` looks for the fewest paths that
together explain the fragments:

- **Paths from every graph size.** A strain at a low share is too thinly covered
  to join the flanks in the largest graphs, so walks from all word sizes are
  pooled, and a branch needs only 5% of its strongest sibling.
- **Shares under the sample's known depth.** Each path's share of genome copies
  is fitted by EM. The strains' fragment rates must add up to the sample's
  fragment start rate, so a longer path still pays for the fragments it should
  have produced.
- **A second path must earn its place.** It joins only if it raises the log
  likelihood by 10. Neighbouring copy numbers of a perfect repeat score almost
  alike and are not reported as two strains.
- **Pairs are searched directly.** The best single path of a two-strain sample
  is often a hybrid of both, so the best pair is searched among the paths that
  score well alone or beside the best one, then a third path may be added.

The allele with the largest share is the count (`estimation_method`
`graph_path_mixture`). The others go to `secondary_alleles` with their shares in
`allele_distribution`, and `mixture_status` is `MIXED`. `call_confidence`
compares the fit with the best one whose major allele differs. A locus whose
product was rebuilt keeps its `PASS` count; the mixture only adds its secondary
alleles, and only when its major allele is that same count.

Limits:
- Two strains differing in a perfect repeat longer than a read cannot be
  separated: fragment lengths from both blur into one distribution, and a
  single in-between count is reported at `low` confidence.
- A minor strain's allele is often pinned less firmly than its presence. When
  several counts would serve nearly as well, `estimation_reason` gives the range.
- Shares under about 15% at 40x total depth are usually too thin to form a path.

## Read-pair length model

For paired reads, a locus with no product and no usable candidate path gets a GangSTR-style
likelihood over its physical tract length L (`mlvamaps/repeat_length_model.py`).
Each fragment is placed by a read sharing 21 bases with a flank of the observed
reference, and scored conditional on that placement:

- **Mate anchored in the other flank:** fragment length = flanks + L + offsets.
- **Mate made entirely of motif:** the fragment ends inside the tract.
- **Mate unanchored and not motif:** the fragment ends past the tract.
- **Mate crossing one tract boundary** with fewer than 21 flank bases: the
  fragment ends in that narrow band.
- **A read entering the tract from a flank:** L is at least that long. A read
  covering both junctions gives L directly.
- **Pairs with both reads entirely motif,** counted during QC: their number
  grows with L at the sample's fragment start rate. This is the only signal once
  the tract is longer than a fragment. The rate is measured from flank-anchored
  reads pooled over all loci, and its uncertainty widens the interval.

The fragment-length distribution is fitted in the same sample from loci whose
product was rebuilt or whose tract a read spans directly, so their L is known.
Without at least 20 flank-spanning pairs at such loci the model does not run.

The result is a 95% likelihood-ratio interval on L, converted to the panel's
allele scale through the reference flank lengths and the MLVA_finder size
formula. `repeat_count` is always the most likely allele. `call_confidence` is
`moderate` when the whole interval rounds to that allele and `low` otherwise.
When the upper end is unbounded, the count is the lowest allele the data
allow. `estimation_reason` lists the pairs used and the fitted fragment length.

Limits:
- A sample indel between a primer and the repeat shifts this estimate, but not
  rebuilt-product calls.
- Copies of the motif elsewhere in the genome inflate the pure-repeat pair
  count. Loci sharing a motif within the panel pool their pairs; loci of known
  length take their expected share and the rest is split equally among the
  unresolved ones. When more than one is unresolved the split is a guess, so
  the interval runs from none of the pairs to all of them.
- In simulation (6 bp motif, 350 +/- 35 bp fragments, 150 bp reads, eight
  calibration loci), tracts up to a few hundred bp are within about one unit at
  30-100x. Tracts several times the fragment length are within about 5% at 100x
  and 15% at 30x. Intervals contained the truth in 94% of cases. At 10x, long
  tracts are imprecise or open-ended.

## Landmark distances and fragment limits

Each QC-passing fragment also feeds the landmark index, including read-end
junction words. `--short-fragment-bounds MIN MAX` adds physical fragment-limit
intervals for unspanned tracts in paired isolate libraries. All of this goes to
`landmark_distances.tsv`, and supplies the estimate for loci without a product.
[Method](landmark-distances.md)

## Matching assembly fingerprints

`--assembly-round-tolerance` (default `0.25`, MLVA_finder `-r 0.25`) applies to
both modes. Use the same panel and rounding when comparing fingerprints:

```bash
diff -u assembly/mlva_fingerprint.tsv fastq/mlva_fingerprint.tsv
python -m pytest -q tests/test_fastq_assembly_concordance.py tests/test_short_read_fragments.py
```

For a discordant locus, inspect `assembly_amplicons.tsv`, `common_locus_calls.tsv`
and `molecule_candidate_evidence.tsv`. In a mixed sample the read-supported
majority allele need not equal MLVA_finder's selected assembly product.

## Taxon identification

With `--database`, classification reuses the alignments against observed
reference amplicons. Sequence mismatches and measured repeat lengths contribute
to the alignment-likelihood model. Results are under `classification/`, appended
to `profile_matches.tsv` and shown in `report.html`.
See [mapping classification](../concepts/mapping-classification.md).

## Metadata and MYOGA

Metadata can use `sample_id`, `run_accession`, `sra_run` or `accession` as its
join key. Aliases for BioSample, dates, coordinates, location, country, host,
isolation source and study are normalized without removing original columns.

`myoga_samples.csv` uses `genome_id = sample_id`, which MYOGA recognizes with
`latitude`, `longitude`, `location` and `collection_date`. Newick tip names must
equal those IDs. `myoga_loci.csv` is an optional long-form companion.

## Manifest batches and HPC

```text
sample_id\treads1\treads2\tmetadata_id
SRR000001\t/path/SRR000001_1.fastq.gz\t/path/SRR000001_2.fastq.gz\tSAMN000001
SRR000002\t/path/SRR000002.fastq.gz\t.\tSAMN000002
```

```bash
mlvamaps call -p panel.tsv -i sr --manifest samples.tsv \
  --sample-metadata metadata.tsv \
  --profiles profiles.tsv --database reference_build \
  -o results -t 32
```

Samples write to `results/<sample_id>/`. A failed sample is recorded in
`results/batch_summary/batch_status.tsv` without stopping the rest. Successful
sample directories resume by default; use a fresh output directory or `--force`
to recompute them. Combined tables go to `batch_summary/`.

Samples run concurrently under one `--threads` budget, capped at four active
samples. Lower the cap for large samples:

```bash
export MLVAMAPS_MAX_CONCURRENT_SAMPLES=2
mlvamaps call -p panel.tsv -i short_read_directory/ --short-reads \
  --database reference_build -o results -t 32
```

For Slurm arrays, split the manifest by row (keeping the header), run one shard
per task into separate output roots, and merge the tables afterwards.

## Runtime note

Anchor measurement rejects impossible matches before starting Sassy and reuses
up to 512 measurement results per call. A 2026-09-30 benchmark of that change is
in [short-read-runtime.json](../reference/short-read-runtime.json); it predates
the current caller.

## Synthetic worked example

```bash
python examples/make_illumina_example.py examples/illumina_demo
mlvamaps call --database reference_build -i sr \
  --fq1 examples/illumina_demo/SRR_DEMO_1.fastq.gz \
  --fq2 examples/illumina_demo/SRR_DEMO_2.fastq.gz \
  --sample-id SRR_DEMO \
  --sample-metadata examples/illumina_demo/metadata.tsv \
  -o examples/illumina_demo/results
mlvamaps call -p examples/illumina_demo/panel.tsv \
  -i examples/illumina_demo/truth.fasta.gz -o examples/illumina_demo/truth
```

`reference_build` must be a completed build for the synthetic panel.

## Troubleshooting

- **Different FASTQ counts or IDs:** regenerate mates together; do not sort one
  file independently.
- **Many ambiguous pairs:** use a reference build with longer, divergent flanks
  and review similar loci in the panel.
- **`ESTIMATED` with `low` confidence:** the reads did not give one product.
  Check `estimation_method` and the interval before relying on the count.
- **Database predates the context schema:** rebuild it with `build-reference`.
- **MYOGA row does not attach to a tip:** make `genome_id` exactly equal the
  Newick label.
