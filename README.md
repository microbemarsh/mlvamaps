# mlvamaps

`mlvamaps` calls microbial MLVA/VNTR loci from Illumina reads, accurate long or
amplicon reads, and genome assemblies. It uses a user-supplied primer panel, so
no organism or typing scheme is hard-coded.

The main outputs are an MLVA fingerprint, per-locus calls and evidence, and a
self-contained HTML report. Reference databases add alignment-based reference support using nucleotide
variation and VNTR repeat-length evidence.

`mlvamaps call` uses landmark distances by default for FASTQ inputs. Replicated
flank-to-flank spans give a count on the panel's allele scale when the observed
references agree on the calibration. Reads ending inside the repeat can supply
a lower bound. A chain through an interruption supplies a conditional prediction.
Short reads that end inside a flank can also supply a direct count when unique
junction words locate both ends of the repeat and the spanning sequences agree.
Each FASTQ result includes `landmark_distances.tsv` for auditing the decision.
[Method and benchmarks](docs/workflows/landmark-distances.md)

```mermaid
flowchart TD
    CLI[mlvamaps call] --> Route{Input selector}
    Route -->|Paired or single short reads| QC[FASTQ quality filtering]
    Route -->|Long reads| QC
    Route -->|Assembly FASTA| AS[Primer PCR and calibrated product sizing]
    QC --> LM[Landmark spans, short-read junctions and partial-read bounds]
    QC --> Map[Map to observed references and gather molecule evidence]
    DB[Reference panel and observed locus sequences] --> LM
    DB --> Map
    LM --> Decide[Prefer calibrated direct spans and check for conflicts]
    Map -->|Supported fallback| Decide
    Decide -->|Accepted count| Calls[Calls and fingerprint]
    Decide -->|Conditional sizes, bounds or conflicts| Audit[Per-locus evidence]
    AS --> Calls
    Map --> Typing[Reference classification]
    AS -->|With database| Typing
    Calls --> Report[Profile comparison and HTML report]
    Audit --> Report
    Typing --> Report
```

Assembly and FASTQ inputs retain their own evidence-recovery paths:

- **Genome assemblies:** Sassy-backed, primer-directed in silico PCR recovers
  candidate amplicons; the assembly caller applies MLVA_finder-compatible
  product selection and size-to-repeat conversion.
- **Illumina reads:** minimap2 maps molecules directly to observed database
  loci. Competitive locus assignments recruit reads and recover mates from the
  same BAM; flank seeds additionally retain paired, single-end and surviving
  orphan reads. Panel primer/flank seeds also recruit loci missing from the
  database sequences. Complete products supply a fast path; flank-only or uncertain
  loci can use paired-read likelihoods or bounded local assembly. Use
  `--short-no-assembly` for mapping and molecule likelihoods with no graph or
  consensus reconstruction. Sample-derived complete products retain the shared
  PCR selection and repeat-count calculation.
- **Long-read or amplicon FASTQ:** competitive mapping locates each locus;
  bounded flank refinement extracts sample sequence in the mapped orientation.
  Supported products or SPOARS consensus pass through the assembly PCR caller.
  Whole-read primer searches rescue unresolved reads. Recruitment and reference
  typing reuse the same mapping.

Both read workflows refine mapped locus windows and reuse assembly PCR calibration.
A supported consensus conflicting with a confident molecule call is explicitly
unresolved. Consensus retains original molecule identities and never fills gaps
with reference bases.

FASTQ calls prioritize supported counts over completeness. `repeat_count` and
`repeat_count_raw` are blank when a count is withheld; `predicted_repeat_count`
and `predicted_repeat_count_raw` retain the diagnostic estimate. `call_accepted`
and `call_rejection_reason` record the decision. The landmark decision requires
replicated agreeing measurements. Fallback molecule and reconstruction calls
use their depth, model-support and margin criteria.
Low-depth, prior-only, partial/unbounded, conflicting and indirect estimates stay
out of fingerprints and repeat distances. Presence and observed depth remain
available. These thresholds are not calibrated accuracy guarantees; assembly
behavior is unchanged.

FASTQ inference retains raw molecule lengths and measurement uncertainty until
the final assembly-compatible rounding step. Isolate mode fits one allele;
metagenome mode fits per-locus allele fractions with EM. Bounded measurement
caches and weighted groups of identical observations avoid repeated work.
Supported reconstructed products can resolve uncertain loci through assembly PCR;
independently calibrated paired-fragment lengths remain explicitly labelled estimates. See
[workflow.md](workflow.md) for the evidence rules and
[FASTQ benchmarks](docs/workflows/fastq.md#raw-length-inference-runtime-check).

See [how each workflow works](workflow.md) for source-traced diagrams, processing
steps, and evidence outputs for short reads, long reads, and assemblies.

FASTQ genotyping and reference typing share one competitive mapping to the
actual observed database amplicons. Measured products, resolved repeat flanks,
or supported local assemblies supply direct counts. If direct sizing is
unresolved, flank-supported spanning alignment indels or calibrated paired
lengths can supply diagnostic estimates. Partial reference matches and conflicting
measurements retain predictions and uncertainty separately from accepted counts.
The report lists every locus with its accepted count or withholding reason,
diagnostic prediction, status, support, and uncertainty. Loci without usable
sample sizing evidence can retain a labelled prior prediction, never a call.
Novel measured alleles remain callable.
The same alignments and molecule-level repeat measurements inform reference
classification, preserving equivalent references and unresolved evidence.

FASTQ runs also write `genotype_evidence.tsv` with explicit `EXACT`, `DIRECT_SPAN`, `CONDITIONAL_CHAIN`, `CONDITIONAL_FRAGMENT_RANGE`, `ESTIMATED`,
`LOWER_BOUND`, `UNRESOLVED`, `AMBIGUOUS_LOCUS`, and `POSSIBLE_MIXTURE` statuses,
plus independently supported observed products in `sequence_alleles.tsv`.
Legacy `PASS` is not equivalent to `EXACT`. Scores and reported observation
envelopes are uncalibrated. See the [implementation and validation report](docs/workflows/fastq-evidence-validation.md)
for staged tests, same-input version comparisons, retained failures, resource
limits, and remaining real-data validation requirements.

FASTQ runs retain supported sample products in `query_loci.fasta`, with provenance
and unresolved reasons in `query_locus_reconstruction.tsv`. Combined-marker export
uses these observed sequences, never the closest database sequence as a substitute.
Historical `taxonomic_query_sequences.fasta` files are ignored by that exporter;
new runs also write the observed products under that compatibility filename.

Reference typing uses one Emu-inspired alignment-likelihood framework:
Sassy-recovered assembly amplicons are aligned to observed reference loci with
Parasail; FASTQ molecules are competitively aligned to observed reference
amplicons with minimap2. Nucleotide mismatches and repeat-length disagreement
both contribute. Assemblies use isolate support; mixed read samples use EM.
This is an independent implementation; the Emu package is not required.

Sassy-backed assembly PCR, MLVA_finder-compatible repeat counts and tables,
recovered amplicons, and read SNP evidence remain available. Assembly runs with
a database also retain reference-relative mismatch counts, repeat differences,
and alignment CIGARs in `classification/assembly_reference_evidence.tsv`.

Optional repeat-profile trees visualize sample similarity and do not determine
reference classification. Taxon annotations describe the reference catalog;
they do not turn a marker-similarity tree into a complete taxonomic phylogeny.
The per-sample tree currently uses repeat counts only, even though reference
classification also uses nucleotide variation. See [alignment-based classification](docs/concepts/mapping-classification.md)
and [migration to the emu workflow](docs/workflows/emu-migration.md).

## Install

### Conda/Miniforge (recommended)

[Miniforge](https://github.com/conda-forge/miniforge) provides `conda` on Linux
and macOS. Until the Bioconda package is published, install from this checkout:

```bash
git clone https://github.com/microbemarsh/mlvamaps.git
cd mlvamaps
conda env create -f environment.yml
conda activate mlvamaps
python -m pip install --no-deps .
```

Verify the installation:

```bash
mlvamaps --version
mlvamaps --help
```

After the Bioconda recipe is accepted, installation will be:

```bash
conda create -n mlvamaps -c conda-forge -c bioconda mlvamaps
conda activate mlvamaps
```

> **Bioconda status:** the `mlvamaps` recipe is staged in
> [`packaging/bioconda/meta.yaml`](packaging/bioconda/meta.yaml). Its native
> dependencies include the `sassy>=0.2.2` command-line tool used for primer
> matching. If Sassy is installed outside the active environment, set
> `SASSY_BIN` to its executable path.

## Run your first sample

You need:

1. a FASTA/FASTQ input; and
2. for FASTQ, a completed reference database built for the target taxon and
   primer panel (`--database`); or, for assembly-only calling, a CSV/TSV panel
   with at least `locus_id`, `forward_primer`, and `reverse_primer` columns.

FASTQ commands load the saved database panel automatically. Build the database
once using the [reference-building guide](docs/workflows/reference-building.md).

A richer panel can also describe repeat motifs, flanks, expected repeat ranges,
and accepted amplicon sizes. See the [input format reference](docs/reference/input-formats.md).

### Genome assembly

```bash
mlvamaps call \
  -p examples/mlva_loci.example.tsv \
  -i sample.fasta \
  -o results/sample \
  -t 8
```

### Paired-end Illumina reads

```bash
mlvamaps call \
  --database references \
  -i sr \
  --fq1 sample_R1.fastq.gz \
  --fq2 sample_R2.fastq.gz \
  --sample-id sample \
  --sample-mode isolate --short-no-assembly \
  -o results/sample \
  -t 8
```

This mapping-only command combines direct read measurements with conditional
paired-read likelihoods. In the historical mandatory-count benchmark, the
unchanged difficult synthetic fixture's expansion improved from 17.5 to 40
repeats, with count agreement improving from 9/14 to 10/14. That unbounded rescue
is now retained as a diagnostic prediction with a blank accepted count;
it supplies no reconstructed sequence or measured classification votes. Fragment
calibration, competing loci, and unresolved alternatives are recorded in the
diagnostic tables. See the [Illumina workflow](docs/workflows/illumina.md) for the
assumptions and remaining cases. Omit `--short-no-assembly` to permit the existing
local graph and consensus reconstruction paths.

For a directory containing exact `SAMPLE_1.fastq.gz` / `SAMPLE_2.fastq.gz`
pairs:

```bash
mlvamaps call --database references -i reads/ --short-reads -o results -t 8
```

### Accurate long or amplicon reads

```bash
mlvamaps call --database references -i sample.fastq.gz -o results/sample -t 8
```

## Find the results

Start with:

| Output | Purpose |
| --- | --- |
| `report.html` | Human-readable calls, QC, evidence, and matches. |
| `mlva_fingerprint.tsv` | Sample-by-locus repeat-copy-number profile. |
| `calls.tsv` | Tidy per-locus calls and statuses. |
| `locus_repeat_counts.tsv` | Compact individual-locus repeat counts. |

FASTQ fingerprints and repeat distances use accepted counts; withheld values stay
blank. Diagnostic predictions remain in the per-locus tables. See the
[output reference](docs/reference/outputs.md) for evidence and diagnostic files.
Re-run existing samples into a fresh output directory to apply this policy;
successful short-read batch samples resume by default, so use `--force` when
reusing their output directory. To compare the same samples across workflows,
run the [matched-cohort audit](docs/workflows/fastq.md#assembly-and-fastq-concordance).
It reports how often FASTQ returns a count, how often paired counts agree, and
how many samples have complete matching fingerprints.

Single-input calls write directly to the requested output directory. Directory
and manifest calls write each sample under `OUTDIR/<sample_id>/` and place only
batch-wide aggregate tables and status information under
`OUTDIR/batch_summary/`.

## Build a reference database

Build directly from NCBI assemblies for one taxon:

```bash
mlvamaps build-reference \
  --taxid 86661 \
  -p panel.tsv \
  -o references \
  -t 16
```

The panel may be a minimal `primer.csv` (locus, forward primer, reverse primer)
or a rich CSV/TSV panel. To compare one panel across taxa, provide `taxids.csv`:

```csv
taxid,name
86661,bacillus_cereus_group
1280,staphylococcus_aureus
```

```bash
mlvamaps build-reference \
  --taxids-csv taxids.csv \
  -p panel.tsv \
  -o references \
  -t 16
```

Multi-taxon builds write:

- `taxon_reference_summary.tsv`: one row per taxon;
- `taxon_locus_amplifiability.tsv`: one row per taxon and locus, suitable for
  compatibility heatmaps;
- one isolated extraction/QC work area per taxon; and
- a combined top-level database containing all taxa for automatic taxon
  identification.

Candidate indexes and the Deacon index are built once from the
merged cohort, including when `taxids.csv` contains only one taxon.

A locus is amplifiable when at least one examined genome produces an amplicon
retained by the normal primer-matching and filtering rules. Any retained reference amplicon remains available for comparison, including
loci represented by a single genome. Taxa with no usable loci are recorded
and do not stop later taxa.

Use a built database during calling:

```bash
mlvamaps call \
  -i sample.fasta \
  --database references \
  -o results/sample
```

Current databases retain `competitive_mapping/` assets and a broad real-genome
Deacon recruitment index for database compatibility. FASTQ calling uses the
observed per-locus FASTAs directly, rather than their synthetic allele expansion.
The observed mapping FASTA and metadata are recorded under each sample’s
`candidate_mapping/` directory. All FASTQ commands require `--database`, including
single-end, paired-end, manifest, and directory inputs. A standalone panel or
`--recruitment-database` alone does not satisfy this requirement. Assembly-only
calling can still use a panel without a database.

For a multi-taxid build, that command automatically loads the saved panel and
taxon metadata, then identifies the closest reference IDs with taxon annotations. No separate panel,
target taxid, calibration artifact, or taxon-identification flag is required.
Databases that predate schema 2.0 must be rebuilt with the current
`mlvamaps build-reference` so all competitive-mapping and recruitment assets
have reproducible provenance.

See the [reference-building guide](docs/workflows/reference-building.md) for
local assemblies, metadata, resuming downloads, and output interpretation.
See the [workflow architecture](docs/workflows/architecture.md) for resource
reuse, streamed candidate mapping, and batch thread allocation.

## Common next steps

- Run `mlvamaps COMMAND --help` for command-specific options.
- [CLI options and thresholds](docs/reference/cli.md)
- [Input and panel formats](docs/reference/input-formats.md)
- [Output file reference](docs/reference/outputs.md)
- [Calling and profiles](docs/concepts/calling-and-profiles.md)
- [Dataset aggregation and MYOGA export](docs/workflows/myoga-export.md)

`mlvamaps` uses 32 threads by default. Pass `-t N` to set a limit or `-t 0` to
use all detected CPUs. Use `--quiet` to suppress progress messages.

## Development

```bash
conda env create -f environment.yml
conda activate mlvamaps
python -m pip install --no-deps -e .
pytest -q
```

The software is licensed under GPL-3.0-only. Please report problems through
[GitHub Issues](https://github.com/microbemarsh/mlvamaps/issues).
