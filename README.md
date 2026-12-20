# oxo-flow-nanoseq — Nanopore long-read: demultiplexing, QC and alignment

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-nanoseq-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-nanoseq-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-nanoseq-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-nanoseq/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-nanoseq/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Official port of [`nf-core/nanoseq`](https://github.com/nf-core/nanoseq) @ `3.1.0` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Run raw nanopore long reads through a complete analysis pipeline: barcode
demultiplexing with qcat, per-sample QC with NanoPlot and FastQC, alignment
to a reference genome with minimap2, BAM conversion/sorting/indexing and
alignment statistics with samtools, BigWig coverage tracks via
bedtools genomecov + UCSC bedGraphToBigWig, and a final MultiQC report that
aggregates everything. The default path is the DNA protocol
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
Nanopolish + xPore/m6anet (`protocol = directRNA`), and pre-aligned-BAM
input (`skip_alignment` + `sample_bams`). See the [Fidelity](#fidelity)
section for the full rule map.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.12.0**. Prebuilt release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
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

- **Reference data** — you must provide, overriding the checked-in test
  fixtures on the command line:
  - a genome FASTA (`reference` config key, e.g. `reference=/path/genome.fa`)
    — required for alignment, indexing and coverage tracks;
  - a samplesheet CSV (`input` config key) listing your samples;
  - the raw nanopore FASTQ to demultiplex (`input_path` config key; with
    `skip_demultiplexing=true` provide per-sample pre-split reads in the
    samplesheet `input_file` column, or set `pre_split_fastq_dir` as the
    `{barcode}.fastq[.gz]` fallback directory — `fastq_stage` stages them at
    the canonical `results/qcat/fastq/{barcode}.fastq.gz` paths);
  - a GTF annotation (`gtf` + `gtf_base` config keys) — optional, only
    needed for the `cDNA`/`directRNA` junction-bed path.
- **Compute** — the largest rule (minimap2 index) requests 12 CPUs and
  84 GB RAM; most medium rules (qcat, fastqc, alignment, sorting, coverage)
  request 6 CPUs and 42 GB. Size your `-j`/thread budget and machine
  accordingly.
- **Tools** — all rules run from pinned conda environment specs under
  `envs/` (conda-forge/bioconda builds plus exact PyPI version pins,
  commit-pinned git sources, and repo-local pinned-source installers); no
  container
  runtime is required. Three branch-gated variant callers need tooling that
  is not fully installable from bioconda/conda-forge and use their own specs:
  - `envs/medaka.yaml` — medaka 1.4.4 from the PyPI cp38 wheel (which ships
    the `medaka_variant` script and model data) + TensorFlow 2.2.2 from PyPI
    with its pinned 2.2-era Python stack (`tensorflow-estimator==2.2.0`,
    `tensorboard==2.2.2`, `protobuf==3.20.3`, `grpcio==1.48.2`,
    `keras-preprocessing==1.1.2`, `gast==0.3.3`, `opt-einsum==3.3.0`, ...),
    with era-matched compiled dependencies from bioconda/conda-forge
    (`numpy=1.18.5`, `h5py=2.10.0`, `pysam=0.16.0.1`, `mappy=2.17`,
    `parasail-python=1.3.3`, `pyspoa=0.0.9`, `samtools`/`bcftools`/`htslib`
    1.12, `whatshap=1.1`, `cffi=1.17.0`, `intervaltree=3.1.0`,
    `requests=2.32.3`). `ont-fast5-api`'s `packaging` and `markdown`'s
    `importlib-metadata`/`zipp` closure on Python < 3.10 are pinned
    (`packaging==25.0`, `importlib-metadata==8.5.0`, `zipp==3.20.2`);
    conda `parasail-python` ships a `parasail-1.3.3.dist-info` so pip does
    not rebuild parasail, and `progressbar33==2.4` is a pure-Python sdist
    built by pip build isolation at env-creation time. (bioconda's
    medaka=1.4.4 package is unsolvable on the fleet: it needs
    `tensorflow 2.2.*`, which conda-forge dropped and Anaconda's defaults
    channel is ToS-gated.)
  - `envs/deepvariant.yaml` — DeepVariant 1.4.0 official prebuilt binaries
    and the WGS model fetched at env-build time from Google's public GCS
    bucket (pinned GCS generation + md5; ~415 MB; helper bundle
    `envs/_tools/deepvariant_1_4_0`), with conda-forge TensorFlow 2.7.0 CPU,
    `numpy=1.19.2`, `pandas=1.2.4`, `altair=4.1.0`, `jsonschema=3.2.0`,
    `protobuf=3.19.6`, `scipy=1.8.0`, `pysam=0.16.0.1`, bioconda
    samtools/bcftools 1.15.1, `unzip=6.0`, `parallel`, and the upstream
    Python runtime pins (`intervaltree==3.0.2`, `contextlib2==21.6.0`,
    `psutil==5.9.8`, `altair==4.1.0`, `Pillow==9.5.0`, `ipython==8.12.2`,
    `tf-slim` pinned to commit `a143c8241b12e00a441678f9d527c6a488166863`
    (tag `v1.1.0`), the complete `requests==2.32.3` closure
    (`certifi==2024.8.30`, `charset-normalizer==3.3.2`, `idna==3.10`,
    `urllib3==2.2.3`), and the pinned conda `crcmod=1.7` build rather than
    its PyPI sdist). The launcher extracts each zipapp itself and runs the
    entrypoint with `sys.executable` via a `runpy` bootstrap that explicitly
    removes the extracted script directory and cwd from `sys.path` (Python
    3.8 ignores `PYTHONSAFEPATH`; the Bazel stub's `/usr/bin/python3` is never
    used). The 1.4.0 `_message.so` needs only four libm symbols versioned
    `GLIBC_2.29`; `cli.py` rewrites that verneed to the ABI-identical
    `GLIBC_2.2.5`, so the binaries load on the glibc 2.28 bench host. The
    installer accepts an optional `OXO_DV_ARTIFACT_CACHE` directory
    (`<dir>/<version>/<artifact path>`, verified by size + md5) as a
    build-time cache for slow/flaky egress; it is not required. The upstream
    module hard-codes WGS, and only that model is staged.
    **Build-time egress** for this spec: GitHub (tf-slim commit), Google
    `storage.googleapis.com` (DeepVariant 1.4.0 zipapps/model), plus
    conda-forge/bioconda and PyPI. The `deepvariant` rule passes a rule-scoped
    `--intermediate_results_dir` and removes it on exit (wrapper also cleans
    any temporary directory it creates).
  - `envs/pepper.yaml` — PEPPER-Margin-DeepVariant r0.8 CPU: PEPPER commit
    `a796f0d` and Margin commit `69f6fff` (release_prep + pinned htslib/sonLib
    submodules) built from pinned source tarballs whose size + SHA-256 are
    verified before extraction; PEPPER's CMake htslib 1.9 and pybind11 2.6.2
    archives are likewise size + SHA-256 verified (htslib 1.9 is extracted and
    patched in the installer and pybind11 uses its verified local archive).
    The pinned conda `automake=1.16.5` package supplies
    `config.guess`/`config.sub`/`install-sh`/`missing`/`compile`/`depcomp`,
    staged into both htslib trees before autoconf 2.71-generated `configure`
    runs, and both htslib `configure.ac` files get the upstream 1.17
    `basic_host` fix so autoconf 2.71's canonical-host check succeeds (the
    installer also sets `CPATH`/`LIBRARY_PATH` to the env prefix because pip's
    build-isolation subprocess does not source conda compiler activation);
    both htslib configure invocations add `--without-libdeflate` so the static
    `libhts.a` links only zlib, matching the upstream container builds.
    DeepVariant 1.3.0 official binaries come from GCS (pinned generation +
    md5); the PEPPER V8 and ONT DeepVariant models (which upstream distributes
    only inside the image) are extracted from two sha256-pinned upstream image
    layers (~2 GB, build-time login-side network required unless cached);
    conda-forge TensorFlow 2.7.0 CPU (2.5.0 has
    no conda-forge build and conflicts with PEPPER's h5py 2.10 / numpy 1.19
    stack in one pip resolve; the DV 1.3.0 `make_examples.zip` zipapp renders
    `--help` under the DV 1.4 env's TF 2.7/glibc-2.28 in the smoke test),
    `numpy=1.19.5`, `h5py=2.10.0`, PyTorch 1.10.0 CPU +
    torchvision 0.11.2 CPU (matching the image's torch 1.10.0), onnxruntime
    1.10.0, onnx 1.10.0, `PyYAML==5.4.1` (PEPPER calls `yaml.load` without a
    Loader), `setuptools==69.5.1` runtime (torch 1.10 imports
    `pkg_resources.packaging`, removed in setuptools 70; the PEPPER build
    backend stays pinned to `setuptools==70.3.0` in its `pyproject.toml`),
    `hyperopt==0.2.7`, `pysam=0.19.1`, samtools/bcftools 1.15.1 +
    htslib 1.17 (image built 1.11). `tf-slim` is pinned to commit
    `a143c8241b12e00a441678f9d527c6a488166863`, and the `requests` and
    `ipython` PyPI closures are fully pinned (including `certifi`,
    `charset-normalizer`, `idna`, `urllib3`, `jedi`/`parso`,
    `prompt-toolkit`/`wcwidth`, `stack-data`/`executing`/`asttokens`/
    `pure-eval`, `traitlets`, `pexpect`/`ptyprocess`, `pygments`, `backcall`,
    `decorator`, `pickleshare`, `matplotlib-inline`). `torchnet` is omitted:
    PEPPER imports it only in training/test scripts, never in `call_variant`.
    The DeepVariant 1.3.0 `_message.so` gets the same GLIBC_2.29 -> 2.2.5
    verneed rewrite as 1.4.0. This env is CPU-only (`deepvariant_gpu=true`
    unsupported) and stages **only the ONT R9.4.1 Guppy5 sup models**; the
    `--ont_r10_q20` and `--hifi` wrapper profiles fail clearly instead of
    looking for model files absent from the pinned layers. The
    `run_pepper_margin_deepvariant` wrapper runs each stage via argv lists
    with fail-closed exit/output checks (no `tee`/`;` masking), validates
    sample names/arguments, and clears rule-owned intermediates and stale
    outputs at start for honest `--rerun` behavior. Build-time login-side
    egress required: GitHub (codeload/release archives + tf-slim), Google
    `storage.googleapis.com`, Docker Hub
    (`auth.docker.io`/`registry-1.docker.io` for model layers), plus
    conda-forge/bioconda and PyPI. Set `OXO_PEPPER_ARTIFACT_CACHE=<dir>` to
    reuse verified source archives and model layers (keyed by SHA-256) and
    DeepVariant zipapps (keyed by `dv-<md5hex>`); download/configure/compile
    timeouts default to 300/600/1800 s and are overridable via
    `OXO_PEPPER_DOWNLOAD_TIMEOUT`, `OXO_PEPPER_CONFIGURE_TIMEOUT`, and
    `OXO_PEPPER_BUILD_TIMEOUT`. `wget==3.2` is a pure-Python sdist built by
    pip build isolation at env-creation time.
  Both `envs/deepvariant.yaml` and `envs/pepper.yaml` embed a
  `# helper-bundle-sha256` over their `_tools` installer tree (checked
  offline by `test/check_port.py`), so any helper fix changes the spec bytes
  and therefore the bench env name/marker (bench env-prebuild hashes only the
  spec file). The specs are conda-solver verified on linux-64. Sdist-only
  PyPI pins in these specs (`wget==3.2`, `progressbar33==2.4`, `wrapt==1.12.1`,
  `intervaltree==3.0.2`, `termcolor==1.1.0`) are pure-Python or build an
  optional C extension; pip's default build isolation fetches its build
  toolchain from PyPI at env-creation time (crcmod now uses a pinned conda
  build instead of its sdist).
  **Known PEPPER build constraint:** `envs/pepper.yaml` needs Docker Hub for
  its two sha256-pinned model layers; on the csu-bioinfo bench host
  `auth.docker.io`/`registry-1.docker.io` are unreachable (DNS resolves them
  to 31.13.87.33 and connections time out), and the layers total ~2 GB.
  `envs/pepper.yaml` was nevertheless materialized and smoke-tested on the
  host on 2026-12-18 using a verified `OXO_PEPPER_ARTIFACT_CACHE` seeded
  with the pinned source archives, DeepVariant 1.3.0 zipapps, and two model
  layers (`pepper-06fa6ecb`; see Test). A fresh build still needs login-side
  egress to GitHub (codeload archives + `tf-slim`), conda-forge/bioconda,
  PyPI, GCS (or cached zipapps), and Docker Hub (or cached layers); seed
  `OXO_PEPPER_ARTIFACT_CACHE` from a prior verified build where egress is
  restricted. The compute node is offline; environment builds happen on the
  login node.

## Usage

```bash
# 1. install oxo-flow (see Installation)
# 2. prepare data (default config expects):
#      test/fixtures/samplesheet.csv   (--input samplesheet)
#      test/fixtures/raw/sample.fastq.gz (--input_path raw demultiplexing input)
#      test/fixtures/refs/genome.fa    (reference fasta)
# 3. preview the plan
oxo-flow dry-run main.oxoflow
# 4. run the shipped barcode-only fixture (needs the fixture overrides below)
oxo-flow run main.oxoflow -j 8 --arg barcode_kit=RBK001 --arg qcat_simple=true
# 5. run a subset
oxo-flow run main.oxoflow -t multiqc --samples first:2 --arg barcode_kit=RBK001 --arg qcat_simple=true
```

The shipped fixture carries RBK001 barcodes but no nanopore adapters, so
qcat's test-only `--simple` path is needed to classify its reads. Those
overrides live in one place, [`test/fixtures/fixture.args`](test/fixtures/fixture.args)
(`--arg barcode_kit=RBK001 --arg qcat_simple=true`), and are used by
`test/run.sh`. The workflow defaults themselves follow upstream:
`barcode_kit = "Auto"` and `qcat_simple = false` (adapter-aware EPI2ME
model). For real adapter-containing reads, leave the defaults alone.

Configuration overrides mirror the upstream CLI flags, e.g.
`oxo-flow run main.oxoflow protocol=cDNA skip_bigwig=true` (any `[config]`
key can be set on the command line). Outputs are written under
`results/` (configurable via `out_dir`): `results/qcat/`,
`results/nanoplot/`, `results/fastqc/`, `results/minimap2/`,
`results/multiqc/minimap2/` and `results/pipeline_info/`.

## Source

Ported from **[nf-core/nanoseq](https://github.com/nf-core/nanoseq)**, version
`3.1.0` (commit `6e563e54362cddb8e48d15c156251708c22d0e8d`, MIT license).
Created 2026-08-15; this workflow may lag behind upstream releases. Upstream
attribution, the MIT license notice and the list of files copied verbatim
from upstream are in [NOTICE.md](NOTICE.md); the upstream MIT license is
retained verbatim in [LICENSE.upstream](LICENSE.upstream).

> Note: the committee scope summary for this port mentions "Dorado
> demultiplex" and "pycoQC"; **nf-core/nanoseq 3.1.0 actually uses qcat for
> demultiplexing and NanoPlot + FastQC for QC** (pycoQC was removed in
> nanoseq 2.x, Dorado was not yet added in 3.1.0). This port follows the
> real 3.1.0 source.

## Fidelity

Port scope: the **complete nf-core/nanoseq 3.1.0 rule graph** — 55 oxo-flow
rules (19 default-path + 36 gated). The first table covers the
**default-parameters main execution path** (`protocol = DNA`, demultiplexing
on (`barcode_kit = Auto`, qcat), minimap2 aligner, default skip flags); the
second covers every **gated branch** (off by default, upstream gates
reproduced as `when` conditionals over the same config keys). Commands
mirror the upstream modules byte-for-byte under each branch's parameters.

| Upstream process/rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| SAMPLESHEET_CHECK | `samplesheet_check` | python 3.8.3 | identical command (`check_samplesheet.py`, `not_changed` path arg) |
| QCAT | `qcat` | qcat 1.1.0 | identical command (`-f`, `-b`, `--kit`, `--min-score`, zcat preamble, gzip); runs once on `input_path`. Defaults match upstream (`barcode_kit = "Auto"`, `qcat_simple = false` → no `--simple`, adapter-aware EPI2ME model). The shipped barcode-only fixture passes the test-only `--simple` via `test/fixtures/fixture.args` (`--arg barcode_kit=RBK001 --arg qcat_simple=true`; upstream has no `--simple`) because the adapter-aware model scores its reads below `--min-score`. Declares the `results/qcat/fastq` directory (any kit barcode names) and validates non-empty gzip output; `fastq_stage` below validates each configured sample's canonical file and declares the per-sample outputs. The per-sample barcode domain comes from `[[sample_groups]]` (default `barcode01`/`barcode02`; edit `samples` or set `[workflow] sample_groups_file` for other kits) |
| FASTQ_STAGE (pre-split input / qcat validation) | `fastq_stage` | python 3.8.3 (`scripts/stage_presplit_fastq.py`) | per-sample canonical `results/qcat/fastq/{sample}.fastq.gz` contract. When `skip_demultiplexing=false` it validates qcat's per-barcode output (non-empty valid gzip); when `skip_demultiplexing=true` it stages the samplesheet `input_file` (absolute or relative) or `pre_split_fastq_dir` fallback into the canonical path atomically. Being the declared producer keeps the full downstream plan reachable with pre-split reads |
| NANOPLOT | `nanoplot` | NanoPlot 1.41.0 | identical command (`-t N --fastq`); upstream publishes all samples' fixed-named `NanoPlot-report.html` into one dir (silently clobbering) — the port isolates each sample in `nanoplot/<barcode>/` |
| FASTQC | `fastqc` | fastqc 0.11.9 | identical command incl. the symlink-rename preamble; per-sample `<barcode>_fastqc.{html,zip}` |
| GET_CHROM_SIZES | `get_chrom_sizes` | samtools 1.13 | identical (`samtools faidx` + `cut -f 1,2`); upstream conda pin says samtools=1.10, container is 1.13 — port pins the container tag |
| SAMTOOLS_FAIDX | `samtools_faidx` | samtools 1.16.1 | identical (`samtools faidx`); runs on a local copy of the reference like the upstream workdir staging |
| GTF2BED | `gtf2bed` | perl 5.26.2 | identical (`gtf2bed <gtf> > <name>.bed`); **off on the default path** — upstream only runs it when the samplesheet carries a gtf column (`when = config.gtf != ""`) |
| MINIMAP2_INDEX | `minimap2_index` | minimap2 2.17 | identical flags for default params (`-ax map-ont -t 12 -d <fasta>.mmi`); protocol/stranded/junction conditionals preserved |
| MINIMAP2_ALIGN | `minimap2_align` | minimap2 2.17 | identical flags + `> <sample>.sam`; `--MD` conditional preserved (off by default) |
| SAMTOOLS_VIEW_BAM | `samtools_view` | samtools 1.15.1 | identical (`view -b -h -O BAM -@ N -o`) |
| SAMTOOLS_SORT | `samtools_sort` | samtools 1.16.1 | identical minus `-m 512M` capped per-thread sort buffer (added to prevent OOM on large BAMs; see Deviations) |
| SAMTOOLS_INDEX | `samtools_index` | samtools 1.16.1 | identical (`index -@ N-1`) |
| SAMTOOLS_STATS | `samtools_stats` | samtools 1.16.1 | identical (`stats --threads N --reference <fasta>`) |
| SAMTOOLS_IDXSTATS | `samtools_idxstats` | samtools 1.16.1 | identical (`idxstats --threads N-1`) |
| SAMTOOLS_FLAGSTAT | `samtools_flagstat` | samtools 1.16.1 | identical (`flagstat --threads N`) |
| BEDTOOLS_GENOMECOV | `bedtools_genomecov` | bedtools 2.29.2 | identical (`genomecov -split -ibam -bg \| bedtools sort`; upstream hardcodes `-split`) |
| UCSC_BEDGRAPHTOBIGWIG | `ucsc_bedgraphtobigwig` | ucsc-bedgraphtobigwig 377 | identical (`bedGraphToBigWig <bedgraph> <sizes>`) |
| CUSTOM_DUMPSOFTWAREVERSIONS | `dumpsoftwareversions` | python (multiqc 1.13 image) | upstream merges per-process `versions.yml` collected at run time; the port pins the same versions statically in `assets/versions.yml` (values = container tags) and runs the upstream merge script verbatim |
| MULTIQC | `multiqc` | multiqc 1.11 | identical (`multiqc -f .` on a dir with config + report inputs); `--title`/`--config` conditionals preserved; output at `results/multiqc/minimap2/` matching the upstream publishDir path |

Deviation (identity model, see also `main.oxoflow` header): upstream
demultiplexes the raw fastq into **barcode-named** files and then joins them
onto samplesheet rows by barcode, so downstream artifacts are named
`<group>_R<replicate>.bam` etc. oxo-flow has no channel join, so the port
keys all per-sample rules by the barcode itself — outputs are named
`barcode01.sam`, `barcode01.bam`, `barcode01.bigWig`, ... while keeping every
command and intermediate filename upstream-identical. The samplesheet
fixture maps barcodes `01`/`02` exactly like the upstream test data.

### Gated branches (all off by default, matching upstream defaults)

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
| DESEQ2 | `deseq2` (bambu counts) / `deseq2_featurecounts` (featureCounts counts) | mulled-v2-8849acf3… (bioconductor-deseq2) | `!skip_differential_analysis`; mutually exclusive on `quantification_method`; uses the validated samplesheet condition map (`scripts/sample_conditions.sh` → `run_deseq2.r` design `~ condition`) instead of barcode-as-condition; results under `results/bambu/deseq2/` (upstream publishDir quirk kept) |
| DEXSEQ | `dexseq` (bambu counts) / `dexseq_featurecounts` (featureCounts counts) | docker.io/yuukiiwa/nanoseq:dexseq | same gates; same samplesheet condition map; `n_samp_gene`/`n_samp_feature` use the minimum replicates per condition rather than `n_samples/2`; `run_dexseq.r` consumes the generated condition map |
| NANOPOLISH_INDEX_EVENTALIGN | `nanopolish_index_eventalign` | nanopolish 0.13.2 | `protocol == directRNA && !skip_modification_analysis && nanopolish_fast5 != ""`; `nanopolish index -d <fast5>` + `eventalign --scale-events --signal-index` (see Deviations for the fast5 gate guard) |
| XPORE_DATAPREP | `xpore_dataprep` | xpore 2.1 | `!skip_xpore` (same branch gate); `--genome --gtf_or_gff --transcript_fasta` |
| XPORE_DIFFMOD | `xpore_diffmod` | xpore 2.1 | same gate; `create_yml.py --conditions <map>` maps barcode basenames to samplesheet conditions/replicates (requires ≥2 conditions) instead of using barcodes as conditions; depends_on dataprep dirs + samplesheet_check |
| M6ANET_DATAPREP | `m6anet_dataprep` | m6anet 2.0.2 (image tag 1.0 has no bioconda build) | `!skip_m6anet` (same branch gate) |
| M6ANET_INFERENCE | `m6anet_inference` | m6anet 2.0.2 (same deviation) | same gate; `--batch_size 512 --num_iterations 5 --device cpu`; depends_on dataprep dir |
| BAM_RENAME | `bam_rename` | sed 4.7.0 (shell-only container) | `skip_alignment && sample_bams != ""`; fans out per sample from `samples_list`, pairs each barcode with its `sample_bams` entry (sorted `samples_list` order, count/missing/empty checks), links absolute targets unconditionally so reruns with a changed list replace stale/broken links; declared outputs are `{config.out_dir}/minimap2/{sample}.bam` |
| GET_JAFFAL_REF + UNTAR + JAFFAL (RNA fusion, `protocol` cDNA/directRNA) | `get_jaffal_ref` + `jaffal_ref` (per-sample instances) | curl 7.71.1 / jaffa 2.3--hdfd78af_0 | `get_jaffal_ref` downloads the figshare bundle only when `jaffal_ref_dir == ""` (bounded retry/timeout + staged non-empty check + stale cleanup; see Deviations 11); `jaffal_ref` accepts `jaffal_ref_dir` as a pre-extracted directory or archive (locked atomic extraction mirroring upstream UNTAR's single-top-level strip into `results/jaffal/for_jaffal/`), else consumes the downloaded bundle; runs `bpipe run -p refBase=… JAFFAL.groovy <fastq>` in a per-sample `mktemp -d` cwd and maps `jaffa_results.fasta/.csv` to `results/jaffal/<sample>.{fasta,csv}`; `optional = "any"` keeps the user-supplied branch runnable when `get_jaffal_ref` is skipped |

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
   takes `nanopolish_fast5` as one directory and adds a `!= ""` gate guard so
   the directRNA modification branch only runs when it is configured (upstream
   runs nanopolish whenever `protocol == directRNA`).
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
    input staging skips absent QC/alignment paths instead of creating dangling
    symlinks when `skip_qc`/`skip_alignment` disables their producers.
19. **Offline RNA annotation fixture**: `test/fixtures/rna/mini_genome.fa` +
    `mini_annotation.gtf` (with the two-condition samplesheet fixture) drive
    executed cDNA/directRNA branch tests with stubbed tools; they do not
    replace a real-tool full run (see Test).

## Test

```bash
bash test/run.sh
```

Runs cheap offline assertions (`test/check_port.py`: upstream defaults vs
fixture overrides, README consistency, strict pipeline shells, metadata
inventory, structural env pin/closure checks, helper hardening guards), then
`test/test_pepper_wrapper.py` (fake-tool wrapper tests covering success,
rerun failure injection with stale outputs, shell-metacharacter rejection and
clear R10 failure), then `test/test_pepper_setup.py`, then
`test/test_branch_rules.py` (described below), then
`test/test_audit_g2.py` (G2 audit regressions), then `validate` + `lint` +
`dry-run` plan checks with both the default config and
`test/fixtures/fixture.args`, plus expanded-command checks — the same gate CI
runs on every push.

### Executable branch tests (`test/test_branch_rules.py`)

`test/test_branch_rules.py` renders every rule's **real expanded shell** from
`main.oxoflow` with engine `debug` (per-scenario config overrides), then
executes all **55/55 rules** in isolated sandboxes with deterministic
boundary stubs (`test/stub_tools.py` on PATH). Every gated branch is enabled
and run: default DNA path, graphmap2, genomic BigBed/BigWig, `samtools_sort_index`,
medaka, DeepVariant (VCF + gVCF), PEPPER-Margin-DeepVariant (`-g` off/on),
Sniffles + cuteSV (with parallel sample instances), `bam_rename`, NanoLyse,
bambu + stringtie2/DESeq2/DEXSeq pairs, nanopolish/xPore/m6anet, and JAFFAL
(user directory, user archive, auto-download, and missing-sentinel failures).
The stubs model boundary contracts rather than scientific algorithms
(e.g. `bcftools sort` requires `--output-type z` and emits sorted BGZF;
`tabix` rejects uncompressed VCF and refuses to overwrite an existing index
without `-f`; `cuteSV` requires a private work_dir; `bpipe` writes fixed
`jaffa_results.*` names). Tests assert real outputs, numeric values, rerun
idempotency, failure injection with pre-existing stale outputs, and
clear error messages; a final execution-coverage assertion checks the
metadata rule inventory was fully executed. Engine `dry-run --json` gates
are separately asserted for every branch/gate combination. Boundary stubs
are labeled as such; real-tool checks (`test/test_real_tools.py`, run on the
bench host with existing envs) cover the tools whose environment is
available there (bcftools/tabix, NanoLyse, bpipe, plus PEPPER env smoke),
and are not part of the stubbed pass count.

Audit-B validation run (2026-12-18):
- Local (macOS arm64, oxo-flow 0.36.1): `bash test/run.sh` PASS — offline
  checks, PEPPER wrapper/setup tests, 55/55 rule shells executed with
  boundary stubs + all plan gates, validate/lint/dry-run.
- Bench host csu-bioinfo (`hpc-login01`, oxo-flow `0.36.1+b6702d36`):
  `bash test/run.sh` PASS with the same 55/55 stub-executed coverage and plan
  gates. `OXO=$HOME/oxo-bench/engine/oxo-flow python3 test/test_real_tools.py`
  PASS (real pinned envs, no env builds): bcftools 1.16 + tabix 1.11/1.25 on
  Sniffles/cuteSV sort (BGZF, numeric POS sorted `10,30`, `tabix -f`
  overwrite), medaka bgzip/tabix, NanoLyse 1.2.0 output-only branch (real
  cleaned fastq + per-sample logs, no shared `NanoLyse.log`), real bpipe +
  real tar extraction for the JAFFAL shell (`pepper-06fa6ecb`
  `run_pepper_margin_deepvariant --help` smoke also PASS).
- Not re-executed with real heavy tools (labeled boundary-stub only): full
  medaka/DeepVariant/PEPPER `call_variant` (no current host env for the
  nanoseq medaka/DeepVariant specs was available in this run; PEPPER env is
  present and smoke-tested, full model run not repeated), and the upstream
  scientific algorithms for all stub-covered tools. No env specs/helper
  bundles were modified, so PR #22/#23 env hashes and markers are unchanged.

Environment smoke tests were run on the csu-bioinfo bench host (glibc 2.28,
2026-12-18):

- `envs/medaka.yaml` materialized: `medaka 1.4.4`, TensorFlow 2.2.2,
  `numpy 1.18.5`, `h5py 2.10.0`, `pysam 0.16.0.1`; `medaka --version`,
  `whatshap --version`, `medaka tools list_models`, and `medaka_variant -h`
  (with the env `bin` on PATH) succeed, and the Python imports load cleanly.
- `envs/deepvariant.yaml` materialized from the pinned GCS objects (via the
  build-time `OXO_DV_ARTIFACT_CACHE` on the slow-egress host): imports
  (TF 2.7.0, `numpy 1.19.2`, `pandas 1.2.4`, `altair 4.1.0`, `scipy 1.8.0`,
  `pysam 0.16.0.1`) load, and `run_deepvariant --help` plus all five zipapp
  entrypoints (`make_examples`, `call_variants`, `postprocess_variants`,
  `vcf_stats_report`, `runtime_by_region_vis`) render full usage with no
  import or GLIBC error after the launcher's GLIBC_2.29 -> 2.2.5 verneed
  rewrite (absl exits 1 after `--help` usage).
- The PEPPER DeepVariant 1.3.0 `make_examples.zip` also renders `--help`
  under the DV 1.4 env's TF 2.7 / glibc 2.28 after the same launcher rewrite.
- `envs/pepper.yaml` was materialized on csu-bioinfo as `pepper-06fa6ecb`
  (2026-12-18) from the pinned spec and verified
  `OXO_PEPPER_ARTIFACT_CACHE` (source archives, DeepVariant 1.3.0 zipapps,
  and model layers); the conda solve, full pip/CMake build, and pin audit
  (`check_env_pins.py` exit 0) passed in 4m53s. `run_pepper_margin_deepvariant
  --help`, `pepper_variant --help`, `pepper --help`, and `margin --help` exit
  0; `run_deepvariant --help` and `make_examples --help` render usage (absl
  exits 1 after help, as for DV 1.4). Python imports of TensorFlow 2.7.0,
  torch 1.10.0, numpy 1.19.5, h5py 2.10.0, pysam 0.19.1, and the PEPPER /
  PEPPER_VARIANT extensions load; `PEPPER_VARIANT.FASTA_handler` reads the
  fixture FASTA (the two pybind11 modules register overlapping C++ type
  names, so they are imported in separate processes, as the workflow invokes
  them).

The medaka and DeepVariant 1.4 smoke tests above were run on the prior pin
set. This revision adds the PEPPER build fixes (automake aux staging,
htslib `basic_host`/zlib-only configure, pybind11 binary dir, DeepVariant
cache support, runtime `setuptools==69.5.1`) and materialized
`envs/pepper.yaml` on the host; `test/run.sh` (offline checks, wrapper and
helper tests, validate/lint/dry-run) passed on the host for the final
commit. Other environments were not rebuilt in this revision.

Bench profile coverage: the live bench runs the default `protocol = DNA`
path with its host profile args (`--arg barcode_kit=RBK001
--arg qcat_simple=true --arg skip_fusion_analysis=true`). The fusion
branch (JAFFAL, cDNA/directRNA only) is **not live-covered**: it is gated
off on the DNA path, the bench profile sets `skip_fusion_analysis=true`,
and the figshare reference bundle is not staged. The upstream-faithful qcat
Auto + EPI2ME path is also not exercised by the barcode-only fixture (its
reads carry no nanopore adapter).

### G2 scientific-audit regression tests (`test/test_audit_g2.py`)

Executed offline regression tests cover the audit findings with deterministic
fixtures and boundary stubs (no real minimap2/bambu/DESeq2/DEXSeq/xPore
scientific algorithms are run):

- `skip_demultiplexing=true` with a two-condition, two-replicate samplesheet:
  `fastq_stage` stages pre-split reads into canonical `results/qcat/fastq`
  paths and the full downstream plan (30+ runnable rules) is reachable;
  missing/corrupt inputs, empty validated samplesheets, and `@`-prefixed
  non-FASTQ text fail closed and leave no stale output. A mutation
  restoring the old fixed qcat outputs removes `fastq_stage` from the graph
  and makes the plan unreachable (the planner reports the missing barcode
  producers).
- Configurable barcodes: qcat with `barcode10`/`barcode11` passes directory
  output validation and stages downstream; a stub producing only
  `barcode01`/`barcode02` fails closed.
- Condition metadata: `check_samplesheet.py` -> `sample_conditions.sh` maps
  `barcode01/02 -> control` and `barcode03/04 -> treated` (replicates 1/2);
  the old regex/barcode grouping mutation is shown to fail; DESeq2/DEXSeq
  shells pass the condition map to Rscript and reject the old two-argument
  call; `create_yml.py` xPore config and the xpore rule shell group control
  vs treated (mutation removing the mapping reverts to barcode keys).
- FeatureCounts DE headers: the featureCounts stub writes count headers from
  the actual BAM argv paths (four samples, two conditions); both
  `deseq2_featurecounts` and `dexseq_featurecounts` shells run, and when
  `Rscript` is present the real `run_deseq2.r`/`run_dexseq.r` execute against
  those files with test-only stub packages, mapping barcodes to
  control/treated (bambu-style headers are also exercised). A mutation
  restoring the old split-on-dot parsing makes both scripts fail; an explicit
  probe reproduces the former `results, results.1` header collapse.
- `minimap2_index` dependency: debug inspection and an actual targeted
  `oxo-flow run` with stubs/fake conda prove `gtf2bed` produces the BED
  before the cDNA index; a mutation removing `depends_on` loses the edge.
- MultiQC skip flags (`skip_qc`/`skip_alignment` combinations): the report
  links only existing inputs, with no dangling symlinks; mutation removing
  the exists guard recreates dangling links.
- Annotated-transcript fixture (`test/fixtures/rna/mini_genome.fa` +
  `mini_annotation.gtf`): executed cDNA bambu/DESeq2/DEXSeq and directRNA
  nanopolish/xPore branch shells with the two-condition samplesheet.

## Live verification

Latest full-pipeline live runs: bioinfo-wsx (Docker, oxo-flow 0.20.1 +
PR #11 re-run-loop fix; 2026-09-25) and earlier tx-ubuntu (oxo-flow 0.15.0
+ PR #187/#192 engine). Second consecutive run after the fix is all-skip:
0 re-runs, 89 skipped, no "missing intermediate inputs" lines. The live
bench (csu-bioinfo, slurm mode) runs the default DNA path on the shipped
fixture with the fixture overrides and `skip_fusion_analysis=true` as
documented under Test; fusion and the adapter-aware qcat path are not
live-covered.

| Run | Status | Notes |
|---|---|---|
| default (DNA, qcat → nanoplot/fastqc → minimap2 → multiqc) | ✅ live-verified | full default path on the 60-read barcoded fixture |
| call_variants (medaka chain) | ✅ live-verified | medaka 1.4.4 runs to completion (`--samples barcode01`; see degeneracy note) |
| structural_variant_caller (sniffles/cutesv) | ✅ live-verified | SV chain on barcode01 |
| nanolyse branch | ✅ live-verified | checked-in lambda fixture replaces the upstream download |
| cDNA/directRNA quantification (bambu/stringtie2) | ⚠️ tool-execution verified | bambu/stringtie2 execute with the checked-in `mini.gtf`; the 60-read fixture's reads align to the `real_read_*` contigs, not the annotated chr1 region, so bambu's read filtering legitimately fails on zero-overlap data. A dedicated annotated-transcript fixture (`test/fixtures/rna/mini_genome.fa` + `mini_annotation.gtf`) now drives executed offline branch shells with deterministic stubs; a real-tool full RNA run on reads overlapping those transcripts remains the live boundary |

Mini-fixture note: the 60-read fixture carries 30 reads each for barcode01
and barcode02; variant/SV live checks still use `--samples barcode01`. Real
data takes the verbatim upstream path.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream attribution in
[NOTICE.md](NOTICE.md); the upstream MIT license is retained verbatim in
[LICENSE.upstream](LICENSE.upstream).
