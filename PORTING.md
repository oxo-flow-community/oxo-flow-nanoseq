# Porting notes — environments and compatibility

This document records the pinned environment details behind the
`nf-core/nanoseq` 3.1.0 port. For usage see [README.md](README.md).

## Engine floor

This workflow supports **oxo-flow >= 0.32.0** and is validated on v0.32.0
and v0.38.0 (CI installs the checksum-pinned v0.38.0 release). The floor is
set by the engine features the workflow, README recipes and acceptance tests
use:

- **0.13.1** — `--samples @cohort.tsv` replaces the declared samples from a
  samplesheet (`@path` syntax; v0.12.0 only documented names, `first:N` and
  `ready`).
- **0.16.0** — content-addressed `<name>-<hash8>` environment naming and the
  pre-staging command below. On 0.12-0.14 the engine used the YAML `name:`
  without the hash suffix, so pre-created hashed environments would not be
  picked up.
- **0.21.0** — validation skips missing-input checks for rules disabled by
  `when` (#497). The pre-split README recipe leaves `input_path` unused while
  `skip_demultiplexing=true`.
- **0.21.2** — plan-time pruning keeps `optional = "any"` rules when their
  producers are when-gated false (#801). `jaffal_ref` declares
  `optional = "any"` and consumes `{config.out_dir}/jaffal/for_jaffal.tar.gz`
  from the when-gated `get_jaffal_ref`. Targeted runs on engines <= 0.21.1
  could prune the user-supplied `jaffal_ref` branch when `jaffal_ref_dir` is
  set (targeted dead-node propagation appeared in 0.17.0; untargeted
  full-DAG runs did not prune).
- **0.32.0** — `expand_inputs` gathers never prune consumers (#1380), so
  MultiQC stays planned when `skip_qc`/`skip_alignment` removes its
  FastQC/samtools inputs (v0.31.0 drops MultiQC from the plan with
  `skip_qc=true`). This sets the overall floor. The acceptance suite's
  template-expanded `debug --rule` is not part of that floor: template
  debug landed in v0.24.0.

`test/engine_floor_probe.py` verifies the installed version against the
documented floor and probes these behaviors (env hashing, `--samples @file`,
a targeted user-supplied fusion branch and the pre-split dry-run plus
validate gate).

## Environment model

Every rule runs in a pinned conda environment declared under `envs/*.yaml`
(conda-forge and bioconda builds plus exact PyPI version pins,
commit-pinned git sources, and repo-local pinned-source installers). No
container runtime is required. Content-addressed environment naming was
introduced in oxo-flow 0.16.0; this workflow's overall supported floor is
0.32.0 (see [Engine floor](#engine-floor)). The engine creates each
content-addressed environment (`<yaml-name>-<sha256(spec bytes)[:8]>`) on
first use; check readiness with `oxo-flow env check main.oxoflow`. For
offline or pre-staged machines create the exact runtime environment with the
same name:

```bash
spec=envs/qcat.yaml
name=$(basename "$spec" .yaml)
hash=$(sha256sum "$spec" | cut -c1-8)   # macOS: shasum -a 256 "$spec" | cut -c1-8
conda env create -n "${name}-${hash}" -f "$spec"
```

Do not alias a hashed environment to a plain name: whichever build last
occupies a plain name stomps the other. Environment specs embed a
`# helper-bundle-sha256` over their `_tools` installer tree where
applicable (checked offline by `test/check_port.py`), so helper edits
change the spec bytes and therefore the environment name.

## Consolidated default-path versions

Where a port consolidates several upstream container tags onto one pinned
environment, the actual environment version is reported in
`assets/versions.yml`:

- all samtools rules (`get_chrom_sizes`, `samtools_faidx`, `samtools_view`,
  `samtools_sort`, `samtools_index`, `samtools_stats`, `samtools_idxstats`,
  `samtools_flagstat`) run `samtools 1.16.1` from `envs/samtools.yaml`;
- `samtools_view` output flags are identical across the upstream 1.15.1 tag
  and the pinned 1.16.1 build;
- `multiqc` and `dumpsoftwareversions` run from `envs/multiqc.yaml`
  (MultiQC 1.13 on Python 3.10 with `setuptools<82`); the static
  `assets/versions.yml` records the pinned environment versions;
- `DESEQ2` and `DEXSEQ` run on R 4.2 / Bioconductor 3.16
  (`envs/deseq2.yaml`: DESeq2 1.38.0; `envs/dexseq.yaml`: DEXSeq 1.44.0 +
  DRIMSeq 1.26.0 + stageR 1.20.0). The older upstream mulled/custom container
  pins (R 4.0.x) no longer install because their
  `bioconductor-genomeinfodbdata` post-link download fails under current
  conda; the count model and output contracts are unchanged;
- `m6anet` pins the nearest bioconda build, m6anet 2.0.2
  (`envs/m6anet.yaml`), because upstream 1.0 has no bioconda build; its
  inference directories are terminal workflow outputs;
- `qcat` and `m6anet` pin `setuptools<82` because they resolve bundled
  paths through `pkg_resources`, removed in newer setuptools;
- `nanoplot` pins `python=3.10` and `python-kaleido=0.2.1` for plotting
  compatibility.

## Branch-gated caller environments

Three branch-gated environments (`medaka`, `deepvariant`, `pepper`) need
network at environment-build time and are not built by the offline test
suite.

### `envs/medaka.yaml`

- medaka 1.4.4 from the PyPI cp38 wheel (ships the `medaka_variant` script
  and model data) with TensorFlow 2.2.2 from PyPI and its pinned 2.2-era
  Python stack (`tensorflow-estimator==2.2.0`, `tensorboard==2.2.2`,
  `protobuf==3.20.3`, `grpcio==1.48.2`, `keras-preprocessing==1.1.2`,
  `gast==0.3.3`, `opt-einsum==3.3.0`, ...).
- Era-matched compiled dependencies from bioconda/conda-forge:
  `numpy=1.18.5`, `h5py=2.10.0`, `pysam=0.16.0.1`, `mappy=2.17`,
  `parasail-python=1.3.3`, `pyspoa=0.0.9`, samtools/bcftools/htslib 1.12,
  `whatshap=1.1`, `cffi=1.17.0`, `intervaltree=3.1.0`, `requests=2.32.3`.
- `ont-fast5-api`'s `packaging` and `markdown`'s
  `importlib-metadata`/`zipp` closure on Python < 3.10 are pinned
  (`packaging==25.0`, `importlib-metadata==8.5.0`, `zipp==3.20.2`);
  `progressbar33==2.4` is a pure-Python sdist built by pip build
  isolation at env-creation time.
- Build-time egress: conda-forge/bioconda and PyPI. Requires conda/mamba;
  no container runtime.

### `envs/deepvariant.yaml`

- DeepVariant 1.4.0 official prebuilt binaries and the WGS model fetched at
  env-build time from Google's public GCS bucket (pinned GCS generation +
  md5; ~415 MB; helper bundle `envs/_tools/deepvariant_1_4_0`), with
  conda-forge TensorFlow 2.7.0 CPU and `numpy=1.19.2`, `pandas=1.2.4`,
  `altair=4.1.0`, `jsonschema=3.2.0`, `protobuf=3.19.6`, `scipy=1.8.0`,
  `pysam=0.16.0.1`, bioconda samtools/bcftools 1.15.1, `unzip=6.0`,
  `parallel`, and pinned Python runtime packages (`intervaltree==3.0.2`,
  `contextlib2==21.6.0`, `psutil==5.9.8`, `Pillow==9.5.0`,
  `ipython==8.12.2`, `tf-slim` commit
  `a143c8241b12e00a441678f9d527c6a488166863` tag `v1.1.0`, the
  `requests==2.32.3` closure, and pinned conda `crcmod=1.7`).
- The launcher extracts each zipapp and runs the entrypoint with
  `sys.executable` via a `runpy` bootstrap that removes the extracted
  script directory and cwd from `sys.path` (Python 3.8 ignores
  `PYTHONSAFEPATH`). The 1.4.0 `_message.so` needs only four libm symbols
  versioned `GLIBC_2.29`; `cli.py` rewrites that verneed to the ABI-identical
  `GLIBC_2.2.5`, so the binaries load on a glibc >= 2.28 host.
- `OXO_DV_ARTIFACT_CACHE` (optional; `<dir>/<version>/<artifact path>`,
  verified by size + md5) caches slow/flaky downloads; it is not required.
- Upstream hard-codes the WGS model, and only that model is staged.
- Build-time egress: GitHub (tf-slim commit), Google
  `storage.googleapis.com`, conda-forge/bioconda and PyPI. Requires
  glibc >= 2.28.

### `envs/pepper.yaml`

- PEPPER-Margin-DeepVariant r0.8 CPU: PEPPER commit `a796f0d` and Margin
  commit `69f6fff` (release_prep + pinned htslib/sonLib submodules) built
  from pinned source tarballs whose size + SHA-256 are verified before
  extraction; PEPPER's CMake htslib 1.9 and pybind11 2.6.2 archives are
  likewise verified. The pinned conda `automake=1.16.5` supplies
  `config.guess`/`config.sub`/`install-sh`/`missing`/`compile`/`depcomp`
  for both htslib trees, and both htslib `configure.ac` files receive the
  upstream 1.17 `basic_host` fix; htslib build invocations use
  `--without-libdeflate` to match the upstream static `libhts.a` linkage.
- DeepVariant 1.3.0 official binaries come from GCS (pinned generation +
  md5); the PEPPER V8 and ONT DeepVariant models are extracted from two
  sha256-pinned upstream image layers (~2 GB).
- Conda-forge TensorFlow 2.7.0 CPU, `numpy=1.19.5`, `h5py=2.10.0`,
  PyTorch 1.10.0 CPU + torchvision 0.11.2 CPU, onnxruntime 1.10.0,
  onnx 1.10.0, `PyYAML==5.4.1`, runtime `setuptools==69.5.1` (build backend
  `setuptools==70.3.0`), `hyperopt==0.2.7`, `pysam=0.19.1`,
  samtools/bcftools 1.15.1 + htslib 1.17, commit-pinned `tf-slim`, and
  pinned `requests`/`ipython` closures. `torchnet` is omitted because
  PEPPER imports it only in training/test scripts. This env is CPU-only
  (`deepvariant_gpu=true` unsupported) and stages only the ONT R9.4.1
  Guppy5 sup models; `--ont_r10_q20` and `--hifi` profiles fail clearly.
- The `run_pepper_margin_deepvariant` wrapper runs each stage via argv
  lists with fail-closed exit/output checks, validates sample
  names/arguments, and clears rule-owned intermediates and stale outputs at
  start for honest `--rerun` behavior.
- Build-time egress: GitHub (codeload/release archives + tf-slim), Google
  `storage.googleapis.com`, Docker Hub (`auth.docker.io` /
  `registry-1.docker.io` for the two model layers), conda-forge/bioconda
  and PyPI. `OXO_PEPPER_ARTIFACT_CACHE=<dir>` reuses verified source
  archives and model layers (keyed by SHA-256) and DeepVariant zipapps
  (keyed by `dv-<md5hex>`); download/configure/compile timeouts default to
  300/600/1800 s and are overridable with
  `OXO_PEPPER_DOWNLOAD_TIMEOUT`, `OXO_PEPPER_CONFIGURE_TIMEOUT` and
  `OXO_PEPPER_BUILD_TIMEOUT`. The binaries need glibc >= 2.28.
- Sdist-only PyPI pins in these specs (`wget==3.2`, `progressbar33==2.4`,
  `wrapt==1.12.1`, `intervaltree==3.0.2`, `termcolor==1.1.0`) are pure-Python
  or build an optional C extension; pip build isolation fetches its build
  toolchain from PyPI at env-creation time.

## Offline and air-gapped deployments

Stage the pinned environment directories and reference data before running
without egress. Set `jaffal_ref_dir` to a pre-extracted JAFFAL reference
directory or archive to avoid the figshare download, and set
`nanolyse_fasta` to a local lambda FASTA (the repository ships
`test/fixtures/refs/lambda.fasta.gz`) if `run_nanolyse=true`. Optional
artifact caches (`OXO_DV_ARTIFACT_CACHE`, `OXO_PEPPER_ARTIFACT_CACHE`) can
seed restricted-egress builds from a prior verified build.

## Known upstream boundaries

- `envs/pepper.yaml` supports only the ONT R9.4.1 Guppy5 sup profile and is
  CPU-only.
- DeepVariant binaries require glibc >= 2.28; the verneed patch makes them
  load on glibc 2.28, but older hosts remain unsupported.
- `medaka`, `deepvariant` and `pepper` environments require build-time
  network unless their specs and package caches are pre-staged.
