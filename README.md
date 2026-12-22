# oxo-flow-nanoseq — Nanopore long-read: demultiplexing, QC and alignment

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-nanoseq-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-nanoseq-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-nanoseq-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-nanoseq/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-nanoseq/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> Official port of [`nf-core/nanoseq`](https://github.com/nf-core/nanoseq) @ `3.1.0` — same tool versions and equivalent analysis steps, invoked through oxo-flow. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Run raw nanopore long reads through a complete analysis pipeline: barcode
demultiplexing with qcat, per-sample QC with NanoPlot and FastQC, alignment
to a reference genome with minimap2, BAM conversion/sorting/indexing and
alignment statistics with samtools, BigWig coverage tracks via
bedtools genomecov + UCSC bedGraphToBigWig, and a final MultiQC report that
aggregates the FastQC reports, samtools alignment statistics and
workflow/software-version summaries (NanoPlot reports stay per-sample). The
default path is the DNA protocol
(demultiplexing on, minimap2 aligner, all QC and reporting on); the
`protocol` config key switches to the `cDNA`/`directRNA` transcriptome
paths with the same upstream semantics.

Beyond the default path, every gated branch of the upstream workflow is
ported as `when`-gated rules, all **off by default** (matching upstream):
contamination filtering with NanoLyse (`run_nanolyse`), the graphmap2
aligner (`aligner = "graphmap2"`), short variant calling with
medaka / DeepVariant / PEPPER-Margin-DeepVariant and structural variant
calling with Sniffles / cuteSV (`call_variants`), BigBed tracks
(`protocol` cDNA/directRNA), transcript quantification with
bambu or StringTie2+featureCounts plus DESeq2/DEXSeq differential
analysis (`protocol` cDNA/directRNA), RNA modification analysis with
Nanopolish + xPore/m6anet (`protocol = directRNA`), RNA fusion detection
with JAFFAL (`protocol` cDNA/directRNA), and pre-aligned-BAM input
(`skip_alignment` + `sample_bams`). See [Fidelity](#fidelity) for the
per-rule map and [Gated branches](#gated-branches-all-off-by-default-matching-upstream-defaults)
for the activation keys.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.32.0** (validated on v0.32.0 and v0.38.0).
Features used by this workflow, its documented recipes and the acceptance
suite (`bash test/run.sh`) set the 0.32.0 overall floor through these
engine changes:

| documented feature | first supported oxo-flow | engine change |
|---|---|---|
| `--samples @cohort.tsv` per-run cohort sheet | 0.13.1 | `@path` sample-sheet replacement |
| content-addressed `<name>-<hash8>` envs and pre-staging | 0.16.0 | content-hash env naming |
| pre-split recipe with unused `input_path` (validate gate) | 0.21.0 | skip missing-input checks for when-gated-off rules (#497) |
| RNA fusion `jaffal_ref` with user `jaffal_ref_dir` (targeted runs) | 0.21.2 | keep `optional = "any"` rules in the plan when producers are when-gated false (#801); targeted dead-node propagation appeared in 0.17.0, so targeted runs on <= 0.21.1 could prune it |
| `expand_inputs` gather rules stay planned when QC/stats inputs are skipped (MultiQC with `skip_qc`/`skip_alignment`) and acceptance-suite template debug | 0.32.0 | `expand_inputs` gathers never prune consumers (#1380); v0.31.0 drops MultiQC from the plan with `skip_qc=true`, and v0.21.2 lacks template-expanded `debug --rule` |

The 0.32.0 row sets the overall floor: the version probe rejects older
engines, and the underlying acceptance checks fail on v0.31.0 (dry-run plan
omits MultiQC with `skip_qc=true`) and on v0.21.2 (template-expanded
`debug --rule` unavailable). The release below (v0.38.0, validated locally
and in CI) satisfies the floor; the full acceptance suite was also run on
v0.32.0. Prebuilt release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternative via conda: `conda install -c bioconda oxo-flow-cli` (note: the
bioconda package may lag behind releases). Other platform binaries are
available on the [releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-nanoseq.git
cd oxo-flow-nanoseq
```

### 3. Requirements

- **Reference genome and annotation** — a genome FASTA
  (`--arg reference=/path/genome.fa`; default
  `test/fixtures/refs/genome.fa`). Its basename is controlled by
  `reference_name` (default `genome.fa`) and drives index names. A GTF
  annotation (`--arg gtf=/path/genes.gtf --arg gtf_base=genes`) is optional
  for the default DNA path but **required** for `cDNA`/`directRNA`
  quantification/differential analysis (`bambu`, `stringtie2` →
  `featureCounts` → `DESeq2`/`DEXSeq`) and for xPore dataprep; it also feeds
  `gtf2bed` and the RNA junction-bed (`--junc-bed`) / graphmap2 `--gtf`
  paths. `gtf_base` names the `gtf2bed` output `genome/<gtf_base>.bed`.
- **Samplesheet** — a CSV (`--arg input=/path/samplesheet.csv`; default
  `test/fixtures/samplesheet.csv`) with required six-column header
  `group,replicate,barcode,input_file,fasta,gtf`. The `fasta`/`gtf` cells
  are validated (format/extension) and copied to
  `pipeline_info/samplesheet.valid.csv` as metadata only: this port uses
  the global `config.reference` and `config.gtf` for every sample, so they
  do **not** select per-sample references or annotations. See
  [Run on your own data](#run-on-your-own-data) for the exact format.
- **Raw reads** — one nanopore FASTQ for qcat demultiplexing
  (`--arg input_path=/path/raw.fastq.gz`), or per-sample pre-split gzipped
  FASTQ files named in the samplesheet `input_file` column (or in
  `pre_split_fastq_dir`) with `skip_demultiplexing=true`. Pre-aligned BAMs
  are supplied via `sample_bams` with `skip_alignment=true`.
- **Cohort** — the per-sample identity is the demultiplexed barcode
  (`barcode01`, `barcode02`, ...). The shipped declaration is
  `[[sample_groups]]` with `barcode01`/`barcode02`; declare your own
  barcodes inline, with `--samples @cohort.tsv`, or via
  `[workflow] sample_groups_file` (see Usage).
- **Compute** — the largest rule (minimap2 index) requests 12 CPUs and
  84 GB RAM; most medium rules (qcat, fastqc, alignment, sorting, coverage)
  request 6 CPUs and 42 GB. Size `-j` and your machine accordingly.
- **Runtime** — **conda or mamba is required**; no container runtime is
  needed. Every rule runs in a pinned conda environment under `envs/*.yaml`
  (conda-forge/bioconda builds plus exact PyPI pins, commit-pinned git
  sources and repo-local pinned-source installers). `oxo-flow run`
  auto-creates each content-addressed environment (`<name>-<hash8>`) on
  first use. Check readiness with `oxo-flow env list main.oxoflow` /
  `oxo-flow env check main.oxoflow`. For offline or pre-staged machines
  create the exact runtime environment with the same
  `<yaml-name>-<sha256(envs/<spec>)[:8]>` name (requires oxo-flow >= 0.16.0
  so the engine looks up the hashed name):

  ```bash
  spec=envs/qcat.yaml
  name=$(basename "$spec" .yaml)
  hash=$(sha256sum "$spec" | cut -c1-8)   # macOS: shasum -a 256 "$spec" | cut -c1-8
  conda env create -n "${name}-${hash}" -f "$spec"
  ```
- **Special gated environments** — `envs/medaka.yaml`,
  `envs/deepvariant.yaml` and `envs/pepper.yaml` use pinned source/PyPI
  builds and need network at environment-build time (GitHub, PyPI,
  conda-forge/bioconda, Google Cloud Storage, and for PEPPER two
  sha256-pinned upstream model layers from Docker Hub, ~2 GB). The
  DeepVariant binaries need glibc >= 2.28; the PEPPER env is CPU-only and
  ships only ONT R9.4.1 Guppy5 sup models. Optional verified-download
  caches: `OXO_DV_ARTIFACT_CACHE` and `OXO_PEPPER_ARTIFACT_CACHE`.
  Package-level pins and build notes are in [PORTING.md](PORTING.md).
- **Disk and network** — the JAFFAL reference bundle is ~1.9 GB download
  (~4.5 GB unpacked); supply a pre-extracted directory/archive via
  `jaffal_ref_dir` for offline runs. The default DNA path needs no network
  at run time; an RNA run needs network only when `jaffal_ref_dir` is empty.

## Usage

```bash
# 1. Install oxo-flow (see Installation).
# 2. Preview the shipped fixture configuration (defaults: protocol DNA,
#    barcode_kit = Auto, qcat_simple = false, minimap2, QC on):
oxo-flow validate main.oxoflow
oxo-flow lint main.oxoflow
oxo-flow dry-run main.oxoflow
# 3. Run the shipped barcode-only fixture. Its reads carry RBK001 barcodes
#    but no nanopore adapters, so the test-only qcat --simple mode is needed:
oxo-flow run main.oxoflow -j 8 --arg barcode_kit=RBK001 --arg qcat_simple=true
# 4. Run a subset:
oxo-flow run main.oxoflow -t multiqc --samples first:2 \
    --arg barcode_kit=RBK001 --arg qcat_simple=true
```

The fixture overrides live in one place,
[`test/fixtures/fixture.args`](test/fixtures/fixture.args)
(`--arg barcode_kit=RBK001 --arg qcat_simple=true`) and are used by
`test/run.sh`. The workflow defaults themselves follow upstream:
`barcode_kit = Auto` and `qcat_simple = false` (adapter-aware EPI2ME model).
Leave the defaults alone for real adapter-containing reads. Any `[config]`
key can be overridden on the command line with `--arg key=value`, e.g.
`oxo-flow run main.oxoflow --arg protocol=cDNA --arg skip_bigwig=true`.

> The fixture is synthetic and tiny (two barcodes, 60 reads); it exercises the
> default-path mechanics, not a real experiment. Fixture defaults produce
> fixture-level results only — override the reference, samplesheet and input
> path below for real data.

### Run on your own data

**1. Samplesheet.** Create a CSV with the exact six-column header
`group,replicate,barcode,input_file,fasta,gtf` (`group`, `replicate` and
`barcode` must be populated; `barcode` is a numeric barcode such as `01`,
mapped by the validator to `barcode01`). Use `group` for the experimental
condition and `replicate` for the replicate number; leave `input_file` empty
for demultiplexing mode. The `fasta`/`gtf` cells are validated when populated
(no spaces; `.fa`/`.fasta`/`.gz` and `.gtf`/`.gtf.gz` extensions) and copied
into `pipeline_info/samplesheet.valid.csv`, but this port uses the global
`--arg reference` and `--arg gtf` for all samples — these cells do **not**
select per-sample references or annotations:

```csv
group,replicate,barcode,input_file,fasta,gtf
control,1,01,,/data/ref/genome.fa,
control,2,02,,/data/ref/genome.fa,
treated,1,03,,/data/ref/genome.fa,
treated,2,04,,/data/ref/genome.fa,
```

**2. Declare the per-sample barcodes.** The port keys every per-sample rule
by the barcode name (`barcode01`, `barcode02`, ...), which must match the
samplesheet barcode numbers and qcat's output names. The shipped
`[[sample_groups]]` declares only `barcode01`/`barcode02`; for your own
cohort either edit `samples` in `main.oxoflow`, or pass a cohort TSV per run
(TSV header `name` and comma-separated `samples`):

```tsv
name	samples
cohort	barcode01,barcode02,barcode03,barcode04
```

```bash
oxo-flow dry-run main.oxoflow --samples @cohort.tsv \
    --arg input=/data/samplesheet.csv \
    --arg input_path=/data/raw.fastq.gz \
    --arg reference=/data/ref/genome.fa \
    --arg out_dir=/data/results
# replace dry-run with run (add -j 8)
oxo-flow run main.oxoflow -j 8 --samples @cohort.tsv \
    --arg input=/data/samplesheet.csv \
    --arg input_path=/data/raw.fastq.gz \
    --arg reference=/data/ref/genome.fa \
    --arg out_dir=/data/results
```

For a permanent file-based cohort, replace the inline `[[sample_groups]]`
block in `main.oxoflow` with `sample_groups_file = "cohort.tsv"` under
`[workflow]` (same `name<TAB>samples` TSV format). Filter the declared cohort
with `--samples barcode01,barcode02` or `--samples first:1`.

**3. Pre-split reads (skip demultiplexing).** Set
`skip_demultiplexing=true` and fill the samplesheet `input_file` column with
each sample's gzipped FASTQ (absolute or relative path; `.fastq.gz` or
`.fq.gz`, as validated by the samplesheet checker), or leave `input_file`
empty and point `--arg pre_split_fastq_dir=/data/presplit` at a directory of
`{barcode}.fastq[.gz]` files (the fallback accepts `.fastq`/`.fq` as well).
`fastq_stage` validates/stages each sample into
`results/qcat/fastq/{sample}.fastq.gz`. `input_path` is unused in this mode;
the command below keeps a placeholder path, which requires oxo-flow >= 0.21.0
so validation skips missing inputs for the when-gated-off `qcat` rule:

```bash
oxo-flow run main.oxoflow -j 8 --samples @cohort.tsv \
    --arg skip_demultiplexing=true \
    --arg input=/data/samplesheet.csv \
    --arg input_path=/data/unused.fastq.gz \
    --arg reference=/data/ref/genome.fa \
    --arg out_dir=/data/results
```

**4. Pre-aligned BAMs.** Set `skip_alignment=true` and pass
`--arg sample_bams=/data/a.bam,/data/b.bam` (one BAM per sample in the
engine's **sorted and deduplicated** `samples_list` order, e.g.
`barcode01`, `barcode02`, ...), with `--arg bam_suffix=.bam` when downstream
quantification/modification rules consume the linked
`results/minimap2/{sample}.bam` files. `bam_rename` checks the entry count
and links each barcode to its BAM.

**5. RNA protocols (`cDNA` / `directRNA`).** Add the GTF keys
(`--arg gtf=/data/ref/genes.gtf --arg gtf_base=genes`), choose
`--arg protocol=cDNA` or `directRNA`, and set `--arg
quantification_method=bambu` or `stringtie2`. The GTF is required for
quantification/differential analysis (`bambu`/`stringtie2`/`featureCounts`
→ `DESeq2`/`DEXSeq`) and xPore dataprep, not only for junction beds; see
[Requirements](#3-requirements). Fusion detection (JAFFAL) is on by default
for `protocol != DNA`; on engines <= 0.21.1 targeted runs could prune the
user-supplied `jaffal_ref` branch (#801 fixed in 0.21.2; the overall
documented floor is >= 0.32.0). Supply a pre-extracted reference with
`--arg jaffal_ref_dir=/data/jaffal_ref` for offline runs, or pass
`--arg skip_fusion_analysis=true` to skip it. For `directRNA` modification
analysis, set `--arg nanopolish_fast5=/data/fast5` (one directory for all
samples). **All five directRNA modification rules** (nanopolish
index/eventalign, xPore dataprep/diffmod, m6anet dataprep/inference) require
`nanopolish_fast5 != ""`; leaving it empty (the default) silently skips the
entire branch, including xPore and m6anet (they consume the nanopolish
eventalign output). When `nanopolish_fast5` is set, `skip_xpore` and
`skip_m6anet` skip individual tools, or `skip_modification_analysis=true`
skips all five.

### Outputs and QC

Representative deliverables under `out_dir` (default `results/`):

| path | contents |
|---|---|
| `pipeline_info/samplesheet.valid.csv` | validated samplesheet consumed by downstream rules |
| `qcat/fastq/{barcode}.fastq.gz` | demultiplexed (or staged pre-split) per-sample reads |
| `nanoplot/{barcode}/NanoPlot-report.html`, `NanoPlot.log` | per-sample long-read QC |
| `fastqc/{barcode}_fastqc.html`, `.zip` | per-sample read QC |
| `genome/{reference_name}.fai`, `.sizes` | reference index and chromosome sizes (optional `{gtf_base}.bed`) |
| `minimap2/{reference_name}.mmi`, `{barcode}.sam`, `.bam`, `.sorted.bam(.bai)` | minimap2 index and per-sample alignments |
| `minimap2/samtools_stats/{barcode}.{stats,idxstats,flagstat}` | alignment statistics |
| `minimap2/bigwig/{barcode}.bedGraph`, `.bigWig` | genome coverage tracks |
| `multiqc/minimap2/multiqc_report.html` (+ `multiqc_data/`, `multiqc_plots/`) | combined report |
| `nanolyse/` | NanoLyse filtered reads/logs (output-only side branch) |
| `minimap2/bigbed/` | cDNA/directRNA BED12 + bigBed tracks |
| `variant_calling/{medaka_variant,deepvariant,margin_pepper_deepvariant,sniffles,cutesv}/` | gated short/structural variant calls (VCF/gVCF + tabix indexes) |
| `bambu/`, `stringtie2/`, `stringtie2/featureCounts/` | gated quantification counts, transcripts and annotations |
| `bambu/deseq2/`, `bambu/dexseq/` | gated differential analysis results |
| `rna_modifications/{nanopolish,xpore,m6anet}/` | gated directRNA modification outputs |
| `jaffal/{barcode}.fasta`, `.csv` and `jaffal/for_jaffal/` | gated RNA fusion calls and reference bundle |

**QC checklist before interpreting results:**

- **Read/demux QC:** check `qcat` assigned-read counts against the raw input,
  per-sample NanoPlot read-length/quality plots and FastQC pass/fail rates;
  confirm the sample barcode domain matches qcat's output files.
- **Alignment QC:** inspect `samtools_stats`, `idxstats` and `flagstat`
  (mapping rate, unmapped/soft-clipped fraction, coverage uniformity) and
  the `bigWig` tracks over expected loci.
- **MultiQC:** `multiqc/minimap2/multiqc_report.html` aggregates the FastQC
  reports, samtools `stats`/`flagstat`/`idxstats` outputs and the
  workflow/software-version summaries. It does **not** aggregate NanoPlot
  outputs (those stay per-sample under `nanoplot/<barcode>/`); featureCounts
  summaries are also excluded (see Deviation 9). `pipeline_info/software_versions.yml`
  records the static tool versions.
- **Gated branches:** check variant call counts/quality, quantification
  gene/transcript counts and sample-condition mapping (`control` vs
  `treated` in the samplesheet), RNA modification outputs, and fusion calls
  against the JAFFAL reference used.

## Configuration

All 46 `[config]` keys are listed below with defaults and units/allowed values. The shipped defaults target the fixture and match upstream where upstream defines a value; override any key with `--arg key=value`.

#### Input, samplesheet and output

| key | default | allowed / units / notes |
|---|---|---|
| `input` | "test/fixtures/samplesheet.csv" | path; samplesheet CSV (`group,replicate,barcode,input_file,fasta,gtf`; see Usage) |
| `input_path` | "test/fixtures/raw/sample.fastq.gz" | path; raw nanopore FASTQ demultiplexed by qcat (unused when `skip_demultiplexing=true`; missing-input validation is skipped for the when-gated-off `qcat` rule on oxo-flow >= 0.21.0) |
| `protocol` | "DNA" | `DNA`, `cDNA` or `directRNA` (upstream mandatory; default `DNA`) |
| `reference` | "test/fixtures/refs/genome.fa" | path; genome FASTA (indexed by `samtools_faidx`/`get_chrom_sizes`) |
| `reference_name` | "genome.fa" | string; staged basename used for index names (`genome.fa.mmi`, `.sizes`, `.fai`) |
| `gtf` | (empty) | path; GTF annotation. Optional for DNA; **required** for `cDNA`/`directRNA` quantification/differential analysis (`bambu`, `stringtie2` → `featureCounts` → `DESeq2`/`DEXSeq`) and xPore dataprep; also feeds `gtf2bed` and RNA `--junc-bed`/graphmap2 `--gtf` paths |
| `gtf_base` | (empty) | string; basename for the `gtf2bed` output `genome/<gtf_base>.bed`, used as minimap2 `--junc-bed` on RNA when set; only needed when `gtf` is set |
| `out_dir` | "results" | directory; output root (default `results/`; relative or absolute) |

#### Demultiplexing

| key | default | allowed / units / notes |
|---|---|---|
| `barcode_kit` | "Auto" | string; qcat `--kit`; upstream default `Auto` (adapter-aware EPI2ME model) |
| `qcat_min_score` | 60 | int; qcat `--min-score` |
| `qcat_detect_middle` | false | bool; pass qcat `--detect-middle` |
| `qcat_simple` | false | bool; test-only qcat `--simple` barcode-only mode; keep `false` for real adapter-containing reads |
| `skip_demultiplexing` | false | bool; use pre-split per-sample reads from the samplesheet `input_file` column or `pre_split_fastq_dir` |
| `pre_split_fastq_dir` | (empty) | directory; fallback for `{sample}.fastq[.gz]` when `skip_demultiplexing=true` and `input_file` is empty |

#### Read cleaning, alignment and pre-aligned input

| key | default | allowed / units / notes |
|---|---|---|
| `run_nanolyse` | false | bool; enable NanoLyse filter (output-only side branch: writes `results/nanolyse/`, downstream keeps qcat reads) |
| `nanolyse_fasta` | "test/fixtures/refs/lambda.fasta.gz" | path; NanoLyse reference FASTA; default is the shipped lambda fixture |
| `aligner` | "minimap2" | `minimap2` (default) or `graphmap2` |
| `stranded` | false | bool; stranded RNA alignment flags (cDNA/directRNA) |
| `skip_alignment` | false | bool; skip alignment and link pre-aligned BAMs from `sample_bams` |
| `sample_bams` | (empty) | comma-separated paths; one BAM per sample in the engine's sorted and deduplicated `samples_list` order when `skip_alignment=true` |
| `bam_suffix` | ".sorted.bam" | string; suffix for per-sample BAMs consumed downstream (`.sorted.bam` aligned; set `.bam` for pre-aligned links) |

#### QC, tracks and reporting

| key | default | allowed / units / notes |
|---|---|---|
| `skip_qc` | false | bool; skip NanoPlot and FastQC only — does **not** skip MultiQC (set `skip_multiqc=true` for the report) |
| `skip_nanoplot` | false | bool; skip NanoPlot |
| `skip_fastqc` | false | bool; skip FastQC |
| `skip_multiqc` | false | bool; skip MultiQC |
| `skip_bigwig` | false | bool; skip genome coverage bedGraph + bigWig tracks |
| `skip_bigbed` | false | bool; skip cDNA/directRNA BED12 + bigBed tracks (gated off on DNA anyway) |
| `multiqc_title` | (empty) | string; optional MultiQC `--title` |
| `multiqc_config` | (empty) | path; optional MultiQC config passed with `--config` |

#### Variant calling

| key | default | allowed / units / notes |
|---|---|---|
| `call_variants` | false | bool; enable short- and structural-variant calling (DNA protocol only) |
| `variant_caller` | "medaka" | `medaka` (default), `deepvariant` or `pepper_margin_deepvariant` |
| `structural_variant_caller` | "sniffles" | `sniffles` (default) or `cutesv` |
| `split_mnps` | false | bool; medaka `--split-mnps` behaviour |
| `phase_vcf` | false | bool; medaka `--phase-vcf` behaviour |
| `skip_vc` | false | bool; skip short variant calling when `call_variants=true` |
| `skip_sv` | false | bool; skip structural variant calling when `call_variants=true` |
| `deepvariant_gpu` | false | bool; pass `-g` to PEPPER-Margin-DeepVariant; keep `false` (pinned env is CPU-only) |

#### RNA quantification, differential and modification

| key | default | allowed / units / notes |
|---|---|---|
| `quantification_method` | "bambu" | `bambu` (default) or `stringtie2` (cDNA/directRNA) |
| `skip_quantification` | false | bool; skip transcript quantification (cDNA/directRNA) |
| `skip_differential_analysis` | false | bool; skip DESeq2/DEXSeq (cDNA/directRNA) |
| `skip_modification_analysis` | false | bool; skip all directRNA modification rules (nanopolish eventalign, xPore, m6anet); the branch also requires `nanopolish_fast5` to be set |
| `skip_xpore` | false | bool; skip xPore modification branch (when directRNA, `!skip_modification_analysis` and `nanopolish_fast5` is set) |
| `skip_m6anet` | false | bool; skip m6anet modification branch (when directRNA, `!skip_modification_analysis` and `nanopolish_fast5` is set) |
| `nanopolish_fast5` | (empty) | directory; one fast5 directory for all samples. Empty (default) disables the **entire** directRNA modification branch — all five rules, including xPore/m6anet, because they consume nanopolish eventalign |

#### RNA fusion

| key | default | allowed / units / notes |
|---|---|---|
| `skip_fusion_analysis` | false | bool; skip JAFFAL RNA fusion detection (cDNA/directRNA) |
| `jaffal_ref_dir` | (empty) | path; optional pre-extracted JAFFAL reference directory or archive; empty downloads the bundle from figshare |

## Fidelity

Port scope: the **complete nf-core/nanoseq 3.1.0 rule graph** — 55 oxo-flow
rules (19 default-path + 36 gated). The first table covers the
**default-parameters main execution path** (`protocol = DNA`, demultiplexing
on (`barcode_kit = Auto`, qcat), minimap2 aligner, default skip flags); the
second covers every **gated branch** (off by default, upstream gates
reproduced as `when` conditionals over the same config keys). Per-rule rows record command and parameter equivalence, including intentional
deviations.

| Upstream process/rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| SAMPLESHEET_CHECK | `samplesheet_check` | python 3.8.3 | identical command (`check_samplesheet.py`, `not_changed` path arg) |
| QCAT | `qcat` | qcat 1.1.0 | identical command (`-f`, `-b`, `--kit`, `--min-score`, zcat preamble, gzip); runs once on `input_path`. Defaults match upstream (`barcode_kit = "Auto"`, `qcat_simple = false` → no `--simple`, adapter-aware EPI2ME model). The shipped barcode-only fixture passes the test-only `--simple` via `test/fixtures/fixture.args` (`--arg barcode_kit=RBK001 --arg qcat_simple=true`; upstream has no `--simple`) because the adapter-aware model scores its reads below `--min-score`. Declares the `results/qcat/fastq` directory (any kit barcode names) and validates non-empty gzip output; `fastq_stage` below validates each configured sample's canonical file and declares the per-sample outputs. The per-sample barcode domain comes from `[[sample_groups]]` (default `barcode01`/`barcode02`; edit `samples`, pass `--samples @cohort.tsv`, or use `[workflow] sample_groups_file` for other kits) |
| FASTQ_STAGE (pre-split input / qcat validation) | `fastq_stage` | python 3.8.3 (`scripts/stage_presplit_fastq.py`) | per-sample canonical `results/qcat/fastq/{sample}.fastq.gz` contract. When `skip_demultiplexing=false` it validates qcat's per-barcode output (non-empty valid gzip); when `skip_demultiplexing=true` it stages the samplesheet `input_file` (absolute or relative) or `pre_split_fastq_dir` fallback into the canonical path atomically. Being the declared producer keeps the full downstream plan reachable with pre-split reads |
| NANOPLOT | `nanoplot` | NanoPlot 1.41.0 | identical command (`-t N --fastq`); upstream publishes all samples' fixed-named `NanoPlot-report.html` into one dir (silently clobbering) — the port isolates each sample in `nanoplot/<barcode>/` |
| FASTQC | `fastqc` | fastqc 0.11.9 | identical command incl. the symlink-rename preamble; per-sample `<barcode>_fastqc.{html,zip}` |
| GET_CHROM_SIZES | `get_chrom_sizes` | samtools 1.16.1 (envs/samtools.yaml) | identical (`samtools faidx` + `cut -f 1,2`); upstream conda pin says samtools=1.10; this port consolidates all samtools rules on 1.16.1 |
| SAMTOOLS_FAIDX | `samtools_faidx` | samtools 1.16.1 | identical (`samtools faidx`); runs on a local copy of the reference like the upstream workdir staging |
| GTF2BED | `gtf2bed` | perl 5.26.2 | identical (`gtf2bed <gtf> > <name>.bed`); **off on the default path** — upstream only runs it when the samplesheet carries a gtf column (`when = config.gtf != ""`) |
| MINIMAP2_INDEX | `minimap2_index` | minimap2 2.17 | identical flags for default params (`-ax map-ont -t 12 -d <fasta>.mmi`); protocol/stranded/junction conditionals preserved |
| MINIMAP2_ALIGN | `minimap2_align` | minimap2 2.17 | identical flags + `> <sample>.sam`; `--MD` conditional preserved (off by default) |
| SAMTOOLS_VIEW_BAM | `samtools_view` | samtools 1.16.1 (envs/samtools.yaml) | identical (`view -b -h -O BAM -@ N -o`) |
| SAMTOOLS_SORT | `samtools_sort` | samtools 1.16.1 | identical minus `-m 512M` capped per-thread sort buffer (added to prevent OOM on large BAMs; see Deviations) |
| SAMTOOLS_INDEX | `samtools_index` | samtools 1.16.1 | identical (`index -@ N-1`) |
| SAMTOOLS_STATS | `samtools_stats` | samtools 1.16.1 | identical (`stats --threads N --reference <fasta>`) |
| SAMTOOLS_IDXSTATS | `samtools_idxstats` | samtools 1.16.1 | identical (`idxstats --threads N-1`) |
| SAMTOOLS_FLAGSTAT | `samtools_flagstat` | samtools 1.16.1 | identical (`flagstat --threads N`) |
| BEDTOOLS_GENOMECOV | `bedtools_genomecov` | bedtools 2.29.2 | identical (`genomecov -split -ibam -bg \| bedtools sort`; upstream hardcodes `-split`) |
| UCSC_BEDGRAPHTOBIGWIG | `ucsc_bedgraphtobigwig` | ucsc-bedgraphtobigwig 377 | identical (`bedGraphToBigWig <bedgraph> <sizes>`) |
| CUSTOM_DUMPSOFTWAREVERSIONS | `dumpsoftwareversions` | python 3.10 (envs/multiqc.yaml) | upstream merges per-process `versions.yml` collected at run time; the port pins the same versions statically in `assets/versions.yml` (values = pinned environment versions) and runs the upstream merge script verbatim |
| MULTIQC | `multiqc` | multiqc 1.13 | identical (`multiqc -f .` on a dir with config + report inputs: FastQC html/zip, samtools `stats`/`flagstat`/`idxstats`, workflow summary and software versions; NanoPlot is not an input); `--title`/`--config` conditionals preserved; output at `results/multiqc/minimap2/` matching the upstream publishDir path |

Deviation (identity model, see also `main.oxoflow` header): upstream
demultiplexes the raw fastq into **barcode-named** files and then joins them
onto samplesheet rows by barcode, so downstream artifacts are named
`<group>_R<replicate>.bam` etc. oxo-flow has no channel join, so the port
keys all per-sample rules by the barcode itself — outputs are named
`barcode01.sam`, `barcode01.bam`, `barcode01.bigWig`, ... while keeping every
command and intermediate filename upstream-identical. The samplesheet
fixture maps barcodes `01`/`02` exactly like the upstream test data.

### Gated branches (all off by default, matching upstream defaults)

Gate expressions below are abbreviated in places: alignment/coverage rows
also require `!skip_alignment`, variant-caller chains share
`call_variants && protocol == DNA` with `!skip_vc` (short) or `!skip_sv`
(structural), and quantification/DE rows share `protocol != DNA &&
!skip_quantification` (DE additionally `!skip_differential_analysis`). The
exact `when` expression for every rule is in `main.oxoflow`.

| Upstream process/rule | oxo-flow rule | Tool (version) | Gate / notes |
|---|---|---|---|
| NANOLYSE | `nanolyse` | NanoLyse 1.2.0 | `run_nanolyse`; `gunzip -c \| NanoLyse -r <ref> --logfile <per-sample log> \| gzip`; reference = checked-in `test/fixtures/refs/lambda.fasta.gz` (upstream downloads it via GET_NANOLYSE_FASTA); **output-only side branch** — writes `results/nanolyse/` and emits a runtime warning; downstream QC/alignment keep consuming qcat reads (see Deviation 1) |
| GRAPHMAP2_INDEX | `graphmap2_index` | graphmap 0.6.3 | `aligner == "graphmap2"`; `-x rnaseq`/`--gtf` conditionals preserved (non-DNA protocols) |
| GRAPHMAP2_ALIGN | `graphmap2_align` | graphmap 0.6.3 | same gate; `--extcigar`; publishes into `results/minimap2/` (see Deviations) |
| SAMTOOLS_SORT_INDEX | `samtools_sort_index` | samtools 1.16.1 | `call_variants` — upstream runs this combined sort+index instead of the separate rules in the VC branch; `-m 512M` (see Deviations) |
| MEDAKA_VARIANT | `medaka_variant` | medaka 1.4.4 (conda env `envs/medaka.yaml`: PyPI cp38 wheel + TF 2.2.2; era-matched bioconda deps) | `call_variants && protocol == DNA && !skip_vc && variant_caller == "medaka"`; `-d -f -i -o -t` + `$split_mnps`/`$phase_vcf` flags (`split_mnps`, `phase_vcf` config keys) |
| TABIX_BGZIP (as MEDAKA_BGZIP_VCF) | `medaka_bgzip_vcf` | tabix 1.11 | same gate; staged output + gzip-magic validation + stale cleanup |
| TABIX_TABIX (as MEDAKA_TABIX_VCF) | `medaka_tabix_vcf` | tabix 1.11 | same gate; `tabix -f` + strict shell |
| DEEPVARIANT | `deepvariant` | DeepVariant 1.4.0 (conda env `envs/deepvariant.yaml`: official prebuilt binaries + WGS model, TF 2.7.0) | `variant_caller == "deepvariant"`; upstream module is docker-only; `run_deepvariant --model_type WGS --num_shards=N`; clears stale outputs/intermediates and validates both outputs |
| DEEPVARIANT_TABIX_VCF | `deepvariant_tabix_vcf` | tabix 1.11 | same gate; `tabix -f` + strict shell |
| DEEPVARIANT_TABIX_GVCF | `deepvariant_tabix_gvcf` | tabix 1.11 | same gate; `tabix -f` + strict shell |
| PEPPER_MARGIN_DEEPVARIANT | `pepper_margin_deepvariant` | PEPPER r0.8 + Margin 69f6fff + DeepVariant 1.3.0 (conda env `envs/pepper.yaml`; CPU-only, built from pinned source/binaries/models) | `variant_caller == "pepper_margin_deepvariant"`; `-g` honored via `deepvariant_gpu` but the env is CPU-only (see Deviations); strict shell + output validation (wrapper still owns stale-intermediate cleanup) |
| BCFTOOLS_SORT (as SNIFFLES_SORT_VCF) | `sniffles_sort_vcf` | bcftools 1.16 | same gate; explicit `--output-type z` (BGZF), private `--temp-dir`, staged atomic output + gzip-magic validation for `--rerun`; upstream 3.1.0's vendored module omitted `--output-type z` |
| TABIX_TABIX (as SNIFFLES_TABIX_VCF) | `sniffles_tabix_vcf` | tabix 1.11 | same gate; `tabix -f` (stale-index overwrite on `--rerun`) + strict shell |
| SNIFFLES | `sniffles` | sniffles 1.0.12 | `call_variants && protocol == DNA && !skip_sv && structural_variant_caller == "sniffles"`; `-m -v -t`; per-sample `mktemp -d` scratch cwd so Sniffles temp files never race in the shared workdir; staged output |
| CUTESV | `cutesv` | cutesv 1.0.12 | `structural_variant_caller == "cutesv"`; `cuteSV bam fasta vcf <private work_dir> --threads --sample --genotype`; per-sample `mktemp -d` signature/work dir (no shared-cwd `INS.sigs`/`DEL.sigs` race); staged output |
| BCFTOOLS_SORT (as CUTESV_SORT_VCF) | `cutesv_sort_vcf` | bcftools 1.16 | same gate; explicit `--output-type z`, private `--temp-dir`, staged atomic output + gzip-magic validation |
| TABIX_TABIX (as CUTESV_TABIX_VCF) | `cutesv_tabix_vcf` | tabix 1.11 | same gate; `tabix -f` + strict shell |
| BEDTOOLS_BAMBED | `bedtools_bamtobed` | bedtools 2.29.2 | `!skip_bigbed && protocol cDNA/directRNA` (upstream module `when` — never on the DNA path) |
| UCSC_BED12TOBIGBED | `ucsc_bed12tobigbed` | ucsc-bedtobigbed 377 | same gate |
| BAMBU | `bambu` | bioconductor-bambu 3.0.8 | `protocol != DNA && !skip_quantification && quantification_method == "bambu"`; gathers all sample BAMs via expand_inputs; upstream `bin/run_bambu.r` verbatim |
| STRINGTIE2 | `stringtie2` | stringtie 2.1.4 | `quantification_method == "stringtie2"`; `-L -G <gtf> -o <s>.stringtie.gtf` |
| STRINGTIE_MERGE | `stringtie_merge` | stringtie 2.2.1 | same gate; gathers per-sample assemblies, `-G` reference GTF conditional preserved |
| SUBREAD_FEATURECOUNTS | `subread_featurecounts` | subread 2.0.1 | same gate; gene counts (`-f -g gene_id -t exon`) + transcript counts (`-F GTF -g transcript_id -t transcript --extraAttributes gene_id`), `-L -O --primary --fraction` |
| DESEQ2 | `deseq2` (bambu counts) / `deseq2_featurecounts` (featureCounts counts) | R 4.2 + DESeq2 1.38.0 (envs/deseq2.yaml) | `!skip_differential_analysis`; mutually exclusive on `quantification_method`; uses the validated samplesheet condition map (`scripts/sample_conditions.sh` → `run_deseq2.r` design `~ condition`) instead of barcode-as-condition; results under `results/bambu/deseq2/` (upstream publishDir quirk kept) |
| DEXSEQ | `dexseq` (bambu counts) / `dexseq_featurecounts` (featureCounts counts) | R 4.2 + DEXSeq 1.44.0 + DRIMSeq 1.26.0 + stageR 1.20.0 (envs/dexseq.yaml) | same gates; same samplesheet condition map; `n_samp_gene`/`n_samp_feature` use the minimum replicates per condition rather than `n_samples/2`; `run_dexseq.r` consumes the generated condition map |
| NANOPOLISH_INDEX_EVENTALIGN | `nanopolish_index_eventalign` | nanopolish 0.13.2 | `protocol == directRNA && !skip_modification_analysis && nanopolish_fast5 != ""`; `nanopolish index -d <fast5>` + `eventalign --scale-events --signal-index` (see Deviations for the fast5 gate guard) |
| XPORE_DATAPREP | `xpore_dataprep` | xpore 2.1 | `protocol == directRNA && !skip_modification_analysis && !skip_xpore && nanopolish_fast5 != ""`; `--genome --gtf_or_gff --transcript_fasta` (requires `config.gtf`) |
| XPORE_DIFFMOD | `xpore_diffmod` | xpore 2.1 | same gate; `create_yml.py --conditions <map>` maps barcode basenames to samplesheet conditions/replicates (requires ≥2 conditions) instead of using barcodes as conditions; depends_on dataprep dirs + samplesheet_check |
| M6ANET_DATAPREP | `m6anet_dataprep` | m6anet 2.0.2 (envs/m6anet.yaml; upstream 1.0 has no bioconda build) | `protocol == directRNA && !skip_modification_analysis && !skip_m6anet && nanopolish_fast5 != ""` |
| M6ANET_INFERENCE | `m6anet_inference` | m6anet 2.0.2 (envs/m6anet.yaml; same deviation) | same gate; `--batch_size 512 --num_iterations 5 --device cpu`; depends_on dataprep dir |
| BAM_RENAME | `bam_rename` | sed 4.7.0 (envs/sed.yaml) | `skip_alignment && sample_bams != ""`; fans out per sample from `samples_list`, pairs each barcode with its `sample_bams` entry (sorted `samples_list` order, count/missing/empty checks), links absolute targets unconditionally so reruns with a changed list replace stale/broken links; declared outputs are `{config.out_dir}/minimap2/{sample}.bam` |
| GET_JAFFAL_REF + UNTAR + JAFFAL (RNA fusion, `protocol` cDNA/directRNA) | `get_jaffal_ref` + `jaffal_ref` (per-sample instances) | curl 7.71.1 / jaffa 2.3 (envs/jaffa.yaml) | `get_jaffal_ref` downloads the figshare bundle only when `jaffal_ref_dir == ""` (bounded retry/timeout + staged non-empty check + stale cleanup; see Deviations 11); `jaffal_ref` accepts `jaffal_ref_dir` as a pre-extracted directory or archive (locked atomic extraction mirroring upstream UNTAR's single-top-level strip into `results/jaffal/for_jaffal/`), else consumes the downloaded bundle; runs `bpipe run -p refBase=… JAFFAL.groovy <fastq>` in a per-sample `mktemp -d` cwd and maps `jaffa_results.fasta/.csv` to `results/jaffal/<sample>.{fasta,csv}`; `optional = "any"` keeps the user-supplied branch runnable when `get_jaffal_ref` is skipped |

### Not ported (remainder)

| Upstream step | Reason |
|---|---|
| GET_TEST_DATA / GET_NANOLYSE_FASTA (upstream download processes) | GET_TEST_DATA is nf-core `-profile test` infrastructure (clones `nf-core/test-datasets`); GET_NANOLYSE_FASTA fetches the lambda genome whenever `run_nanolyse=true` without `--nanolyse_fasta` (any profile). Both are replaced by checked-in fixtures — the nanolyse reference ships as `test/fixtures/refs/lambda.fasta.gz` |
| `-profile test*` configs, cluster/container profiles, Tower reporting, completion email | nf-core infrastructure, out of port scope |

### Deviations from upstream

1. **Nanolyse channel (output-only)**: upstream NANOLYSE replaces the
   demultiplexed-reads channel, so every downstream process consumes
   NanoLyse-filtered reads. oxo-flow has no channel reassignment — `nanolyse`
   is therefore an **output-only side branch**: it writes filtered reads and
   a per-sample log under `results/nanolyse/` (explicit `--logfile`; no
   shared-cwd `NanoLyse.log`) and emits a runtime warning, while the
   downstream QC/alignment chain keeps consuming the demultiplexed qcat
   reads. Enabling `run_nanolyse=true` does not decontaminate alignment or
   assembly inputs.
2. **graphmap2 namespace**: upstream publishes graphmap2 outputs under
   `results/graphmap2/`; the port writes the graphmap2 index and SAMs into
   `results/minimap2/` so the shared downstream chain (view/sort/index/stats)
   needs no duplicate rules. Commands are unchanged.
3. **`bam_suffix` mechanic**: the alignment branch sorts to
   `<barcode>.sorted.bam`; the `skip_alignment` branch links user BAMs as
   `<barcode>.bam` (per-sample `bam_rename`; `sample_bams` is paired in
   sorted `samples_list` order and stale links are replaced on rerun).
   `bam_suffix` (default `.sorted.bam`) lets the quantification and
   modification rules target either naming scheme; set `bam_suffix=.bam`
   when a downstream rule consumes the pre-aligned links.
4. **DESEQ2/DEXSEQ same-output pairs**: upstream feeds whichever counts
   channel exists (bambu or featureCounts). The port implements two rules per
   tool with the **same output path**, mutually exclusive on
   `quantification_method`. The upstream publishDir quirk (deseq2/dexseq
   results under `results/bambu/`) is kept verbatim.
5. **nanopolish fast5**: upstream takes a per-sample fast5 path; the port
   takes `nanopolish_fast5` as one directory and adds a `!= ""` gate guard to
   **all five** directRNA modification rules (`nanopolish_index_eventalign`,
   `xpore_dataprep`, `xpore_diffmod`, `m6anet_dataprep`, `m6anet_inference`),
   because xPore and m6anet consume the nanopolish eventalign output. Empty
   `nanopolish_fast5` therefore disables the whole branch, not only
   nanopolish; upstream runs the branch whenever `protocol == directRNA`.
6. **deepvariant_gpu**: the pepper rule honors the `-g` flag from
   `deepvariant_gpu`, but `envs/pepper.yaml` is CPU-only (PyTorch 1.10.0 CPU +
   torchvision 0.11.2 CPU + onnxruntime CPU, mirroring the upstream CPU
   image) — upstream swaps to a `-gpu` image when the flag is set. Keep
   `deepvariant_gpu = false`; a GPU deployment needs a separate GPU conda env.
7. **`-m 512M`**: `samtools_sort` and `samtools_sort_index` cap the
   per-thread sort buffer (upstream omits `-m`); the cap prevents OOM at the
   port's fixed thread counts.
8. **versions.yml**: `assets/versions.yml` pins the default-path tool
   versions statically (the port's dumpsoftwareversions); gated-branch tools
   (medaka, tabix, sniffles, …) are not listed. The default-path report is
   unchanged.
9. **MultiQC gap**: MultiQC cannot aggregate featureCounts `.summary` files;
   the always-on `multiqc` rule's inputs cannot be branch-gated, so
   featureCounts outputs are excluded from the report.
10. **is_transcripts column**: upstream decides splice/rnaseq presets and
    junctions per sample from the samplesheet `is_transcripts` column; the
    port's identity model keys rules by barcode only, so the non-DNA default
    applies (same as the minimap2 rules).
11. **jaffal reference handling**: upstream splits the figshare bundle across
    GET_JAFFAL_REF → UNTAR → JAFFAL with the tar.gz flowing through channels.
    The port merges this into two rules: `get_jaffal_ref` downloads the
    1.9 GB bundle only when `jaffal_ref_dir == ""` (bounded `curl -fL` with
    retries, connect/max timeouts, a staged temp file, a non-empty check and
    stale-output cleanup; figshare redirects to a short-lived signed S3 URL —
    HEAD probes of that URL return 403 while a normal GET with curl's default
    UA succeeds), and `jaffal_ref` accepts `jaffal_ref_dir` as a pre-extracted
    directory or an archive. Archive extraction mirrors upstream UNTAR's
    single-top-level-directory strip, runs under an exclusive `flock` (with a
    portable `mkdir` fallback), extracts to a private staging dir and
    publishes atomically into `results/jaffal/for_jaffal/`, so parallel sample
    instances never delete a tree another is reading or multiply the ~4.5 GB
    unpacked tree. `jaffal_ref` declares `optional = "any"` so the
    user-supplied branch is not pruned when `get_jaffal_ref` is when-skipped
    (the auto branch still orders after the download via its declared input).
    Each sample runs `bpipe run -p refBase=… JAFFAL.groovy <fastq>` in a
    per-sample `mktemp -d` cwd (the shared-cwd `mv *.fasta *.csv` race is
    gone) and maps the fixed `jaffa_results.fasta/.csv` files to the declared
    `results/jaffal/<sample>.{fasta,csv}` outputs, with stale sample outputs
    cleared at start. Note: the upstream module declares container
    `jaffa:2.3`; the JAFFAL stages banner reports jaffa 2.0 — cosmetic only.
12. **qcat fixture overrides**: upstream nf-core/nanoseq 3.1.0 has no
    `--simple` option; the port adds `qcat_simple` (default `false` →
    upstream adapter-aware EPI2ME behaviour). The shipped barcode-only
    fixture needs qcat's test-only `--simple` and the RBK001 kit; those
    overrides live in `test/fixtures/fixture.args`
    (`--arg barcode_kit=RBK001 --arg qcat_simple=true`), not in the
    `[config]` defaults. The static MultiQC workflow summary reflects the
    defaults (`Barcode Kit: Auto`), not per-run CLI overrides.
13. **PEPPER model profiles**: the pinned upstream image layers distribute
    only the ONT R9.4.1 Guppy5 sup PEPPER/DeepVariant models. The conda env
    therefore supports `--ont_r9_guppy5_sup` (the workflow default) and fails
    clearly for `--ont_r10_q20`/`--hifi`; those profiles need separate model
    staging if ever enabled.
14. **Per-sample scratch isolation and strict shells**: `sniffles` and
    `cuteSV` run in private `mktemp -d` directories (Sniffles temp files and
    cuteSV signature files no longer land in the shared workflow cwd);
    `jaffal_ref` runs bpipe in a per-sample `mktemp -d`; `nanolyse` names its
    log explicitly via `--logfile`. Rule shells use `set -euo pipefail`,
    clear rule-scoped stale outputs before writing, stage outputs atomically,
    and validate non-empty outputs / clear failures. These guards are
    covered by executable branch tests (`test/test_branch_rules.py`).

15. **Configurable barcode domain**: the per-sample domain remains
    `[[sample_groups]]` (default `barcode01`/`barcode02`); for another kit
    edit its `samples` list or point `[workflow] sample_groups_file` at a
    `name,samples` sheet. `qcat` declares the output directory (so any kit
    barcode names pass output validation) and `fastq_stage` validates each
    configured sample file, failing closed on a domain/output mismatch.

16. **Differential/modification condition metadata**: upstream
    `run_deseq2.r`/`run_dexseq.r`/`create_yml.py` infer conditions from sample
    names, but this port's per-sample identity is the barcode. The port
    derives `barcode -> condition/replicate` from the validated samplesheet
    (`scripts/sample_conditions.sh`, shared R reader
    `scripts/sample_conditions.R`) and passes the map to DESeq2, DEXSeq and
    xPore; analyses require at least two conditions and DEXSeq's minimum
    replicate filters use the smallest condition size. This prevents every
    barcode from becoming its own condition (the former barcode-only regex).
    FeatureCounts writes the BAM argument paths verbatim into count-column
    headers (`results/minimap2/barcode01.sorted.bam`), while bambu writes
    basename stems (`barcode01.sorted`); `scripts/count_matrix.R` normalizes
    both to barcode IDs (basename + `.bam`/`.cram`/`.sam` and optional
    `.sorted` suffix) before the condition-map join, so both quantification
    branches of the DESeq2 and DEXSeq rules agree on sample identity.
17. **Pre-split input**: the per-sample `fastq_stage` rule declares the
    canonical `results/qcat/fastq/{sample}.fastq.gz` files, validates qcat's
    per-barcode gzip output, or stages samplesheet
    `input_file`/`pre_split_fastq_dir` reads when `skip_demultiplexing=true`
    (failing closed when the configured sample domain is absent from qcat's
    barcode output).
18. **minimap2 index ordering and MultiQC skip flags**: `minimap2_index` now
    declares `depends_on = ["gtf2bed"]` (same ordering as `minimap2_align`) so
    the optional `--junc-bed` exists before an RNA index starts. MultiQC's
    input staging skips absent FastQC/samtools paths instead of creating
    dangling symlinks when `skip_qc` disables FastQC or `skip_alignment`
    disables the samtools stats rules. `skip_qc` does not gate MultiQC itself;
    use `skip_multiqc` for that.
19. **Offline RNA annotation fixture**: `test/fixtures/rna/mini_genome.fa` +
    `mini_annotation.gtf` (with the two-condition samplesheet fixture) drive
    executed cDNA/directRNA branch tests with stubbed tools; they do not
    replace a real-tool full run (see Test).

## Test

```bash
bash test/run.sh
```

The acceptance suite runs offline, uses temporary sandboxes/directories, and
does not delete pre-existing `results/` from your checkout. It covers:

- `test/check_port.py` — upstream-faithful defaults vs fixture overrides,
  README consistency, strict pipeline shells, metadata rule inventory, env
  pin/closure checks and helper guards.
- `test/test_pepper_wrapper.py` and `test/test_pepper_setup.py` — fake-tool
  wrapper checks (success, rerun failure injection with stale outputs,
  shell-metacharacter rejection, clear R10 failure) and installer
  pin/cache/extraction helper tests.
- `test/test_branch_rules.py` — renders every rule's real expanded shell and
  executes all **55/55 rules** in isolated sandboxes with deterministic
  boundary stubs. Every gated branch is enabled and run, including
  graphmap2, BigBed/BigWig, medaka, DeepVariant (VCF + gVCF),
  PEPPER-Margin-DeepVariant, Sniffles + cuteSV (with parallel sample
  instances), `bam_rename`, NanoLyse, bambu/stringtie2 + DESeq2/DEXSeq,
  nanopolish/xPore/m6anet, and JAFFAL. Stubs model boundary contracts
  (e.g. `bcftools sort --output-type z` BGZF output, `tabix -f` overwrite,
  private `cuteSV` work_dir, fixed JAFFAL result names), not the scientific
  algorithms; outputs, numeric values, rerun idempotency, failure injection
  and error messages are asserted.
- `test/engine_floor_probe.py` — engine-floor and feature probe: checks the
  installed oxo-flow version against the documented floor, verifies the
  `<name>-<hash8>` env naming (using a fake conda), `--samples @cohort.tsv`
  replacement, a **targeted** `-t jaffal_ref` plan keeping the user-supplied
  `jaffal_ref` branch while `get_jaffal_ref` is when-skipped, and the
  pre-split recipe in dry-run plus `oxo-flow validate` (gate on: missing
  unused `input_path` passes; gate off: validate fails E010).
- `test/test_audit_g2.py` — executed regression tests for condition
  metadata (`sample_conditions.sh`), pre-split staging
  (`skip_demultiplexing=true` + `fastq_stage`), configurable barcodes,
  featureCounts/DESeq2/DEXSeq headers, minimap2 `gtf2bed` ordering, MultiQC
  skip flags/inputs, documented config-gate contracts, and the
  annotated-transcript RNA fixture
  (`test/fixtures/rna/mini_genome.fa` + `mini_annotation.gtf`).
- `oxo-flow validate`, `lint`, `dry-run` with the default config and with
  `test/fixtures/fixture.args`, plus debug expanded-command checks.

`test/test_real_tools.py` is an optional real-tool probe (real
bcftools/tabix including medaka bgzip/tabix, NanoLyse, bpipe + tar
extraction with a fake Groovy, PEPPER `--help` smoke) for environments where
the pinned envs exist. It does not execute the full medaka or Sniffles/cuteSV
callers, is not invoked by `test/run.sh` or CI, and is not part of the
stubbed pass count.

## Verification scope

Status labels distinguish live evidence, optional real-tool probes and offline
boundary-stub execution. `test/run.sh` and CI execute the offline checks,
stubbed branch/rule tests, engine-floor probe, validate/lint and dry-runs;
they do not run `test/test_real_tools.py` or heavy upstream algorithms.

| Area | Status | Notes |
|---|---|---|
| default `protocol = DNA` path (qcat → NanoPlot/FastQC → minimap2 → bigWig → MultiQC) | live-verified | full default path on the shipped 60-read barcoded fixture with `barcode_kit=RBK001` and `qcat_simple=true`; CI/offline suite replays the plan and all rule shells with boundary stubs |
| medaka short-variant chain (medaka_variant → bgzip → tabix) | offline stubbed; **not live-covered by CI** | `test/test_branch_rules.py` executes the rule shells with deterministic boundary stubs, plan gates and failure/rerun checks; `test/test_real_tools.py` covers real bgzip/tabix (optional) but not the medaka caller. A historical bench run on the tiny fixture (`--samples barcode01` only) completed with medaka 1.4.4, but that 60-read fixture has no meaningful variant signal; full medaka `call_variant` is not re-run by `test/run.sh`/CI |
| Sniffles/cuteSV structural-variant chain (caller → bcftools sort → tabix) | offline stubbed; real bcftools/tabix optional | `test/test_branch_rules.py` executes both caller shells and sort/tabix shells with boundary stubs (parallel samples, private scratch, BGZF sort, `tabix -f` rerun) and plan gates. Real bcftools/tabix are exercised only by the optional `test/test_real_tools.py`; the full Sniffles/cuteSV callers are not live-covered |
| NanoLyse branch | offline stubbed; real tool optional | boundary-stub rule execution and plan gate in `test/test_branch_rules.py`; `test/test_real_tools.py` runs real NanoLyse 1.2.0 with the checked-in lambda fixture when its env exists |
| `cDNA`/`directRNA` quantification + differential (bambu/stringtie2, DESeq2/DEXSeq) | boundary-stub executed; **not live-covered** | `test/test_branch_rules.py` executes the bambu/stringtie2/DESeq2/DEXSeq shells with deterministic stubs using `test/fixtures/refs/mini.gtf` (and `genome.fa`); `test/test_audit_g2.py` executes the annotated-transcript RNA fixture (`test/fixtures/rna/mini_genome.fa` + `mini_annotation.gtf`). Historical smoke runs used the 60-read fixture, whose reads align to the `real_read_*` contigs rather than the annotated chr1 region, so bambu read filtering legitimately fails on zero-overlap data; a real-tool full RNA run on reads overlapping those transcripts remains the live boundary |
| RNA fusion (JAFFAL) | **not live-covered** | gated off on the DNA path; the fixture/CI DNA path sets `skip_fusion_analysis=true`, and the figshare reference bundle is not staged. Annotated RNA tests use boundary stubs and `test/fixtures/rna/mini_annotation.gtf`; the optional `test/test_real_tools.py` check covers real bpipe + tar extraction with a fake Groovy, not full JAFFAL |
| adapter-aware qcat `Auto` + EPI2ME model | not live-covered by the fixture | the barcode-only fixture has no nanopore adapters and uses the documented `test/fixtures/fixture.args` overrides (`barcode_kit=RBK001`, `qcat_simple=true`); real adapter-containing reads use the upstream-faithful defaults |
| all gated branches and failure paths | executed offline | every rule shell runs in `test/test_branch_rules.py` with deterministic boundary stubs and plan-gate checks; scientific algorithms are not executed by stubs |

## Source

Ported from **[nf-core/nanoseq](https://github.com/nf-core/nanoseq)**, version
`3.1.0` (commit `6e563e54362cddb8e48d15c156251708c22d0e8d`, MIT license).
Created 2026-08-15; this workflow may lag behind upstream releases. Upstream
attribution, the MIT license notice and the list of files copied verbatim
from upstream are in [NOTICE.md](NOTICE.md); the upstream MIT license is
retained verbatim in [LICENSE.upstream](LICENSE.upstream).

nf-core/nanoseq 3.1.0 uses qcat for demultiplexing and NanoPlot + FastQC for
QC (no Dorado/pycoQC).

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream attribution in
[NOTICE.md](NOTICE.md); the upstream MIT license is retained verbatim in
[LICENSE.upstream](LICENSE.upstream).
