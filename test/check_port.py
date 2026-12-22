#!/usr/bin/env python3
"""Cheap offline assertions for the oxo-flow-nanoseq port.

Runs without oxo-flow or containers (stdlib only; works on Python 3.6+):
keeps the upstream-faithful config defaults, fixture overrides, README
coherence, strict pipeline shells and metadata rule inventory in sync.
"""
import hashlib
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WF = os.path.join(ROOT, "main.oxoflow")
README = os.path.join(ROOT, "README.md")
META = os.path.join(ROOT, "metadata.json")
ARGS = os.path.join(ROOT, "test", "fixtures", "fixture.args")
RUN_SH = os.path.join(ROOT, "test", "run.sh")

errors = []


def check(cond, msg):
    if not cond:
        errors.append(msg)


def read(path):
    with open(path, "r") as fh:
        return fh.read()


def parse_rules(text):
    rules = {}
    for block in re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]:
        name_m = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
        if not name_m:
            continue
        shell_m = re.search(r'(?m)^shell\s*=\s*"""\n(.*?)\n"""', block, re.S)
        rules[name_m.group(1)] = shell_m.group(1) if shell_m else ""
    return rules


def parse_env_spec(text):
    """Return (conda requirements, pip requirements) with comments stripped."""
    conda, pip = [], []
    in_pip = False
    for raw in text.splitlines():
        if re.match(r"^\s*-\s+pip:\s*(?:#.*)?$", raw):
            in_pip = True
            continue
        m = re.match(r"^\s*-\s+(.+?)\s*$", raw)
        if not m:
            continue
        value = m.group(1).split(" #", 1)[0].strip()
        (pip if in_pip else conda).append(value)
    return conda, pip


def shell_has_pipe(shell):
    for line in shell.splitlines():
        if line.lstrip().startswith("#"):
            continue
        code = line.replace("||", "")
        # Real shell pipelines have whitespace around '|' (or line-start '|');
        # case patterns like *.tar.gz|*.tgz are compact and not pipelines.
        if re.search(r"(?:^|\s)\|(?:\s|$)", code):
            return True
    return False


def main():
    wf_text = read(WF)
    readme = read(README)
    rules = parse_rules(wf_text)

    # 1. Upstream-faithful defaults in [config].
    cfg = re.search(r"(?ms)^\[config\]\n(.*?)(?=^\[\[|\Z)", wf_text).group(1)
    check(re.search(r'(?m)^barcode_kit\s*=\s*"Auto"\s*$', cfg),
          'default barcode_kit must be "Auto" (upstream default)')
    check(re.search(r"(?m)^qcat_simple\s*=\s*false\s*$", cfg),
          "default qcat_simple must be false (upstream EPI2ME model)")
    check("--kit {config.barcode_kit}" in rules.get("qcat", ""),
          "qcat shell must pass {config.barcode_kit}")
    check("--simple" in rules.get("qcat", ""),
          "qcat shell should pass --simple only when qcat_simple=true")

    # 2. Fixture overrides live in one documented file used by test/run.sh.
    check(os.path.isfile(ARGS), "missing test/fixtures/fixture.args")
    if os.path.isfile(ARGS):
        args = read(ARGS).strip()
        check("--arg barcode_kit=RBK001" in args,
              "fixture.args must pass --arg barcode_kit=RBK001")
        check("--arg qcat_simple=true" in args,
              "fixture.args must pass --arg qcat_simple=true")
        check("\n" not in args,
              "fixture.args must stay a single line for host .args parity")
    run_sh = read(RUN_SH)
    check("fixture.args" in run_sh,
          "test/run.sh must exercise test/fixtures/fixture.args")

    # 3. README stays coherent with defaults + fixture + coverage notes.
    check("barcode_kit = Auto" in readme,
          "README must document default barcode_kit = Auto")
    check("qcat_simple" in readme and "qcat_simple=true" in readme,
          "README must document the fixture qcat_simple override")
    check("barcode_kit=RBK001" in readme,
          "README must show the fixture barcode_kit=RBK001 override")
    check("test/fixtures/fixture.args" in readme,
          "README must point at test/fixtures/fixture.args")
    check("skip_fusion_analysis=true" in readme,
          "README must document fusion skip flag skip_fusion_analysis=true")
    check("not live-covered" in readme and "fusion" in readme.lower(),
          "README must state the fusion branch is not live-covered")
    check("browser UA is required" not in readme,
          "README still claims a browser UA is required for figshare")

    # 4. Strictness / staging on pipelines (masked-failure class).
    strict_needles = {
        "bedtools_genomecov": [
            "set -euo pipefail",
            "tmp=\"${out}.tmp.$$\"",
            '[ -s "$tmp" ]',
            'mv -f "$tmp" "$out"',
        ],
        "bedtools_bamtobed": [
            "set -euo pipefail",
            "tmp=\"${out}.tmp.$$\"",
            '[ -s "$tmp" ]',
            'mv -f "$tmp" "$out"',
        ],
        "nanolyse": [
            "set -euo pipefail",
            "tmp=\"${out}.tmp.$$\"",
            '[ -s "$tmp" ]',
            'mv -f "$tmp" "$out"',
        ],
        "medaka_variant": [
            "set -euo pipefail",
            'rm -rf "$OUT_DIR"',
            '[ -s "$OUT_DIR/round_1.vcf" ]',
        ],
        "fastqc": ["set -euo pipefail"],
        "nanoplot": ["set -euo pipefail"],
        "get_jaffal_ref": [
            "set -euo pipefail",
            "-fL",
            "--retry 3",
            "--connect-timeout 30",
            "--max-time",
            '[ -s "$tmp" ]',
            'mv -f "$tmp" "$out"',
        ],
    }
    for rule, needles in sorted(strict_needles.items()):
        shell = rules.get(rule, "")
        for needle in needles:
            check(needle in shell,
                  "rule %s shell missing %r" % (rule, needle))
    # bedtools_genomecov must not redirect the pipeline straight to output.
    gcov = rules.get("bedtools_genomecov", "")
    check(re.search(r"\|\s*bedtools sort\s*>\s*\{config\.out_dir\}", gcov) is None,
          "bedtools_genomecov still redirects the pipeline straight to output")
    nano_code = "\n".join(
        line for line in rules.get("nanoplot", "").splitlines()
        if not line.lstrip().startswith("#")
    )
    check("| head" not in nano_code,
          "nanoplot still has an ls | head pipeline")
    check('[ -s "$tmp" ]' in gcov and "bedGraph" in gcov,
          "bedtools_genomecov must validate non-empty bedGraph")

    # 5. No shell pipeline without pipefail anywhere in the workflow.
    piped = []
    for rule, shell in sorted(rules.items()):
        if shell_has_pipe(shell):
            piped.append(rule)
            check(re.search(r"(?m)^\s*set\s+[^\n]*pipefail", shell) is not None,
                  "rule %s has a pipeline without pipefail" % rule)
    check(len(piped) >= 4,
          "expected pipeline shells to be detected (got %r)" % piped)

    # 6. Metadata inventory coherent with the workflow file.
    meta = json.loads(read(META))
    names = set(rules.keys())
    scope = set(meta.get("scope", []))
    check(meta.get("rule_count") == len(rules),
          "metadata rule_count %r != %d workflow rules" % (meta.get("rule_count"), len(rules)))
    check(scope == names,
          "metadata scope differs from workflow rules: missing=%r extra=%r"
          % (sorted(names - scope), sorted(scope - names)))

    # 7. Env specs must embed the content hash of their _tools bundle so any
    # helper change (cli/setup/artifacts) changes the spec bytes and therefore
    # the bench env name/marker (env-prebuild hashes only the env spec file).
    def bundle_sha256(root):
        digest = hashlib.sha256()
        files = []
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = sorted(d for d in dirnames if d != "__pycache__")
            for name in sorted(filenames):
                if name.endswith(".pyc"):
                    continue
                files.append(os.path.join(dirpath, name))
        for path in sorted(files):
            rel = os.path.relpath(path, root).replace(os.sep, "/")
            data = open(path, "rb").read()
            digest.update(rel.encode("utf-8") + b"\0")
            digest.update(len(data).to_bytes(8, "big"))
            digest.update(data)
        return digest.hexdigest()

    for spec_rel, bundle_rel in (
        ("envs/deepvariant.yaml", "envs/_tools/deepvariant_1_4_0"),
        ("envs/pepper.yaml", "envs/_tools/pepper_r0_8"),
    ):
        spec_text = read(os.path.join(ROOT, spec_rel))
        m = re.search(r"(?m)^# helper-bundle-sha256:\s*([0-9a-f]{64})\s*$", spec_text)
        check(m is not None,
              "%s must embed '# helper-bundle-sha256: <sha256>' for %s" % (spec_rel, bundle_rel))
        if m:
            actual = bundle_sha256(os.path.join(ROOT, bundle_rel))
            check(m.group(1) == actual,
                  "%s helper-bundle-sha256 is stale (spec %s != bundle %s); update it after changing %s"
                  % (spec_rel, m.group(1), actual, bundle_rel))

    # 7b. Every PyPI requirement in the three variant-calling specs is an exact
    # version pin or a 40-hex commit pin, with the previously unpinned
    # closures made explicit.
    env_specs = {}
    for spec_rel in ("envs/deepvariant.yaml", "envs/pepper.yaml", "envs/medaka.yaml"):
        conda_deps, pip_deps = parse_env_spec(read(os.path.join(ROOT, spec_rel)))
        env_specs[spec_rel] = (conda_deps, pip_deps)
        for req in pip_deps:
            if req.startswith("./") or req.startswith("../"):
                continue
            if "@" in req:
                check(re.search(r"@[0-9a-f]{40}$", req) is not None,
                      "%s has a non-commit-pinned VCS requirement %r" % (spec_rel, req))
            else:
                check(re.match(r"^[A-Za-z0-9_.-]+==[^\s=]+$", req) is not None,
                      "%s has an unpinned PyPI requirement %r" % (spec_rel, req))

    dv_conda, dv_pip = env_specs["envs/deepvariant.yaml"]
    pep_conda, pep_pip = env_specs["envs/pepper.yaml"]
    med_conda, med_pip = env_specs["envs/medaka.yaml"]
    commit_pin = "tf-slim @ git+https://github.com/google-research/tf-slim.git@a143c8241b12e00a441678f9d527c6a488166863"
    for spec_rel, pip_deps in (("envs/deepvariant.yaml", dv_pip), ("envs/pepper.yaml", pep_pip)):
        check(commit_pin in pip_deps,
              "%s must pin tf-slim to commit a143c8241b12e00a441678f9d527c6a488166863" % spec_rel)
        for need in ("certifi==2024.8.30", "charset-normalizer==3.3.2",
                     "idna==3.10", "urllib3==2.2.3"):
            check(need in pip_deps, "%s missing requests closure pin %r" % (spec_rel, need))
    for need in ("backcall==0.2.0", "decorator==5.1.1", "jedi==0.18.2",
                 "parso==0.8.4", "matplotlib-inline==0.1.6", "pickleshare==0.7.5",
                 "prompt-toolkit==3.0.43", "wcwidth==0.2.13", "pygments==2.17.2",
                 "stack-data==0.6.3", "executing==2.0.1", "pure-eval==0.2.2",
                 "traitlets==5.14.3", "pexpect==4.9.0", "ptyprocess==0.7.0"):
        check(need in pep_pip, "envs/pepper.yaml missing ipython closure pin %r" % need)
    for need in ("packaging==25.0", "importlib-metadata==8.5.0", "zipp==3.20.2"):
        check(need in med_pip, "envs/medaka.yaml missing transitive pin %r" % need)
    check("crcmod=1.7=py38h01eb140_1010" in dv_conda and "crcmod==1.7" not in dv_pip,
          "envs/deepvariant.yaml must use the pinned conda crcmod build, not the PyPI sdist")

    # 7c. Helper hardening: no shell/tee masking in the PEPPER wrapper, no
    # predictable shared /tmp names or unpinned source fetches, explicit
    # sys.path filtering for Python 3.8, and DV1.4 intermediate cleanup.
    wrapper_rel = "envs/_tools/pepper_r0_8/pepper_r0_8/run_pepper_margin_deepvariant.py"
    wrapper = read(os.path.join(ROOT, wrapper_rel))
    for forbidden in ("shell=True", "subprocess.check_call", "tee ", "tempfile.mktemp"):
        check(forbidden not in wrapper, "%s still contains %r" % (wrapper_rel, forbidden))
    for need in ("_prepare_workdirs", "_ensure_outputs", "_remove_path",
                 "_validate_safe_name", "_run_stage", "os.replace"):
        check(need in wrapper, "%s missing hardening helper %r" % (wrapper_rel, need))
    dv1_rule = rules.get("deepvariant", "")
    for need in ("set -euo pipefail", "--intermediate_results_dir=\"$INT_DIR\"",
                 "trap 'rm -rf \"$INT_DIR\"' EXIT"):
        check(need in dv1_rule, "deepvariant rule missing %r" % need)
    for setup_rel in ("envs/_tools/pepper_r0_8/setup.py",
                      "envs/_tools/deepvariant_1_4_0/setup.py"):
        setup_text = read(os.path.join(ROOT, setup_rel))
        check("tempfile.mktemp" not in setup_text,
              "%s uses deprecated tempfile.mktemp" % setup_rel)
    pep_setup = read(os.path.join(ROOT, "envs/_tools/pepper_r0_8/setup.py"))
    for need in ("HTSLIB_1_9", "PYBIND11_2_6_2", "PEPPER_TREE", "MARGIN_TREE",
                 "HTSLIB_TREE", "SONLIB_TREE", "OXO_PEPPER_ARTIFACT_CACHE",
                 "EXPECTED_HASH SHA256", "SOURCE_DIR", "DOWNLOAD_COMMAND",
                 "HTSLIB_AUX_FILES", "basic_host=${host_alias:-unknown",
                 "--without-libdeflate", "_patch_margin_cmake", "_dv_cache_name",
                 "posixpath.normpath"):
        check(need in pep_setup, "PEPPER setup.py missing %r" % need)
    for forbidden in ("/tmp/oxo-pepper-layer", "lstrip(\"./\")", "dest + \".part\""):
        check(forbidden not in pep_setup, "PEPPER setup.py still contains %r" % forbidden)
    for cli_rel in (
        "envs/_tools/deepvariant_1_4_0/deepvariant_1_4_0/cli.py",
        "envs/_tools/pepper_r0_8/pepper_r0_8/cli.py",
    ):
        cli_text = read(os.path.join(ROOT, cli_rel))
        check("_BOOTSTRAP" in cli_text and "runpy.run_path" in cli_text
              and "sys.path[:]" in cli_text,
              "%s must explicitly filter script dir from sys.path on Python 3.8" % cli_rel)
        check("[sys.executable, main_filename]" not in cli_text,
              "%s still invokes the extracted script directly" % cli_rel)
    for rv_rel in (
        "envs/_tools/deepvariant_1_4_0/deepvariant_1_4_0/run_deepvariant.py",
        "envs/_tools/pepper_r0_8/pepper_r0_8/run_deepvariant.py",
    ):
        rv_text = read(os.path.join(ROOT, rv_rel))
        check("in docker" not in rv_text and "insider docker" not in rv_text,
              "%s still has stale docker wording" % rv_rel)
        check("created_intermediate_dir" in rv_text and "shutil.rmtree" in rv_text,
              "%s must clean wrapper-created intermediate dirs" % rv_rel)

    # 8. Env pins, zipapp launcher interpreter/glibc handling, build hygiene and
    # container-path removal (regression guards for the container-to-conda port).
    specs = {
        "envs/medaka.yaml": (
            "tensorflow==2.2.2", "progressbar33==2.4", "edlib==1.3.9.post1",
            "cffi=1.17.0", "intervaltree=3.1.0", "requests=2.32.3",
            "setuptools==70.3.0",
        ),
        "envs/deepvariant.yaml": (
            "tensorflow=2.7.0", "unzip=6.0", "oauth2client==4.1.3",
            "intervaltree==3.0.2", "contextlib2==21.6.0", "psutil==5.9.8",
            "Pillow==9.5.0", "ipython=8.12.2", "tf-slim",
            "google-api-python-client==2.187.0", "setuptools==70.3.0",
        ),
        "envs/pepper.yaml": (
            "pytorch=1.10.0", "torchvision=0.11.2", "unzip=6.0",
            "tensorflow=2.7.0", "PyYAML==5.4.1", "onnx==1.10.0",
            "onnxruntime=1.10.0", "pysam=0.19.1", "setuptools==69.5.1",
            "automake=1.16.5=pl5321ha770c72_0",
        ),
    }
    for spec_rel, needles in specs.items():
        text = read(os.path.join(ROOT, spec_rel))
        for needle in needles:
            check(needle in text, "%s missing required pin %r" % (spec_rel, needle))
    for cli_rel in (
        "envs/_tools/deepvariant_1_4_0/deepvariant_1_4_0/cli.py",
        "envs/_tools/pepper_r0_8/pepper_r0_8/cli.py",
    ):
        cli = read(os.path.join(ROOT, cli_rel))
        check("sys.executable" in cli and "/usr/bin/python3" not in cli,
              "%s must run zipapps with sys.executable, not /usr/bin/python3" % cli_rel)
        check("_extract_zip" in cli and "patch_glibc229_libm" in cli,
              "%s must extract zipapps and patch the GLIBC_2.29 libm verneed" % cli_rel)
        check("(?:main_)?rel_path" in cli,
              "%s must parse both main_rel_path and rel_path zipapp stub forms" % cli_rel)
    for setup_rel in (
        "envs/_tools/deepvariant_1_4_0/setup.py",
        "envs/_tools/pepper_r0_8/setup.py",
    ):
        check("_BUILD_ROOT" in read(os.path.join(ROOT, setup_rel)),
              "%s must keep build artifacts out of the repo tree" % setup_rel)
    for pyproject_rel in (
        "envs/_tools/deepvariant_1_4_0/pyproject.toml",
        "envs/_tools/pepper_r0_8/pyproject.toml",
    ):
        pp = read(os.path.join(ROOT, pyproject_rel))
        for needle in ("setuptools==70.3.0", "wheel==0.44.0", "setuptools.build_meta"):
            check(needle in pp,
                  "%s must pin build backend %r" % (pyproject_rel, needle))
    wf_text = read(WF)
    check("/opt/" not in wf_text and "/usr/local/" not in wf_text,
          "main.oxoflow still contains an absolute container path")

    # 9. Audit-B findings: SV sort compression/rerun, bam_rename barcode
    # derivation + symlink refresh, jaffal_ref scratch/lock/output mapping,
    # nanolyse output-only marking, multiqc quoting, scratch isolation.
    for rule in ("sniffles_sort_vcf", "cutesv_sort_vcf"):
        sh = rules.get(rule, "")
        for needle in ("set -euo pipefail", "--output-type z", "--temp-dir",
                       'magic=$(od', "1f8b", 'rm -f "$out"',
                       'tmp="${out}.tmp.$$"', 'mv -f "$tmp" "$out"'):
            check(needle in sh,
                  "rule %s missing audit-B guard %r" % (rule, needle))
    for rule in ("sniffles_tabix_vcf", "cutesv_tabix_vcf",
                 "medaka_tabix_vcf", "deepvariant_tabix_vcf",
                 "deepvariant_tabix_gvcf"):
        sh = rules.get(rule, "")
        check("set -euo pipefail" in sh and "tabix -f" in sh,
              "rule %s must be strict and use tabix -f for rerun" % rule)
    bn = rules.get("bam_rename", "")
    for needle in ("set -euo pipefail", 'rm -f "$out"', 'ln -s "$abs" "$out"',
                   "readlink", "sample_bams", "entries for",
                   "samples_list", "{sample}.bam"):
        check(needle in bn, "bam_rename missing audit-B guard %r" % needle)
    check("barcode01.bam" not in bn and "barcode02.bam" not in bn,
          "bam_rename still hard-codes barcode01/02 outputs")
    check(re.search(r'(?ms)name = "bam_rename".*?output = \[\s*"\{config\.out_dir\}/minimap2/\{sample\}\.bam",?\s*\]', wf_text) is not None,
          "bam_rename must derive per-sample output paths from {sample}")
    jf = rules.get("jaffal_ref", "")
    for needle in ("mktemp -d", "flock -w", "--strip-components 1",
                   "jaffa_results.fasta", "jaffa_results.csv",
                   'cp "$WORK/jaffa_results.fasta"',
                   "$OUT/{sample}.fasta", 'rm -f "$OUT_FASTA" "$OUT_CSV"'):
        check(needle in jf, "jaffal_ref missing audit-B guard %r" % needle)
    check("mv *.fasta *.csv" not in jf,
          "jaffal_ref still uses shared-cwd mv *.fasta *.csv")
    check(re.search(r'(?ms)name = "jaffal_ref".*?optional = "any"', wf_text) is not None,
          "jaffal_ref must set optional = \"any\" for the user-supplied branch")
    check(re.search(r'(?ms)name = "jaffal_ref".*?depends_on = \["get_jaffal_ref"\]', wf_text) is None,
          "jaffal_ref depends_on get_jaffal_ref prunes the user-supplied branch")
    nj = rules.get("nanolyse", "")
    for needle in ("--logfile", "output-only", "tmp_log"):
        check(needle in nj, "nanolyse missing audit-B guard %r" % needle)
    check("mv NanoLyse.log" not in nj,
          "nanolyse still moves shared-cwd NanoLyse.log")
    mq = rules.get("multiqc", "")
    for needle in ("set -euo pipefail", 'rm -rf "$OUT"',
                   "TITLE_ARGS=(", "CONFIG_ARGS=("):
        check(needle in mq, "multiqc missing audit-B guard %r" % needle)
    check('ARGS="--title' not in mq,
          "multiqc still builds a word-split title string")
    for rule in ("sniffles", "cutesv"):
        sh = rules.get(rule, "")
        check("set -euo pipefail" in sh and "mktemp -d" in sh,
              "rule %s must isolate per-sample scratch with mktemp" % rule)
    check('"$work/"' in rules.get("cutesv", ""),
          "cutesv must pass a private work_dir positional argument")
    check('rm -f "$out"' in rules.get("get_jaffal_ref", ""),
          "get_jaffal_ref must clear stale output before download")
    check("test/test_branch_rules.py" in read(RUN_SH),
          "test/run.sh must run the executable branch tests")
    for needle in ("--output-type z", "output-only", "test_branch_rules.py"):
        check(needle in readme, "README must document audit-B fix %r" % needle)

    # 10. G2 scientific-audit fixes: skip-demux staging, barcode domain,
    # condition metadata for DESeq2/DEXSeq/xPore, minimap2 ordering,
    # MultiQC skip flags, and the annotated-transcript RNA fixture.
    fs = rules.get("fastq_stage", "")
    for needle in ("stage_presplit_fastq.py", "samplesheet.valid.csv",
                   "skip_demultiplexing", "output[0]"):
        check(needle in fs, "fastq_stage missing G2 guard %r" % needle)
    check(re.search(r'(?ms)name = "qcat".*?output = \["\{config\.out_dir\}/qcat/fastq"\]',
                    wf_text) is not None,
          "qcat must declare the qcat/fastq directory (arbitrary barcode kits)")
    qc = rules.get("qcat", "")
    for needle in ("gzip -t", "qcat produced no .fastq.gz outputs"):
        check(needle in qc, "qcat missing output validation %r" % needle)
    check("barcode01.fastq.gz" not in qc and "barcode02.fastq.gz" not in qc,
          "qcat shell still hard-codes barcode01/02")
    check(re.search(r'(?ms)name = "minimap2_index".*?depends_on = \["gtf2bed"\]',
                    wf_text) is not None,
          "minimap2_index must depend_on gtf2bed for --junc-bed ordering")
    for rule in ("deseq2", "deseq2_featurecounts", "dexseq", "dexseq_featurecounts"):
        sh = rules.get(rule, "")
        for needle in ("sample_conditions.sh", "conditions.tsv", "samplesheet.valid.csv"):
            check(needle in sh, "rule %s missing condition map guard %r" % (rule, needle))
    for rel, needles in (
        ("scripts/run_deseq2.r", ("map_sample_conditions", "design = ~ condition")),
        ("scripts/run_dexseq.r", ("map_sample_conditions", "min(reps_per_condition)")),
    ):
        text = read(os.path.join(ROOT, rel))
        for needle in needles:
            check(needle in text, "%s missing G2 condition mapping %r" % (rel, needle))
        check('sub("(^[^-]+)_.*"' not in text,
              "%s still contains barcode condition regex" % rel)
        check("count_matrix.R" in text,
              "%s must source the shared count-matrix readers" % rel)
        check("strsplit(colnames" not in text,
              "%s still parses count headers by splitting on dots" % rel)
    cm = read(os.path.join(ROOT, "scripts/count_matrix.R"))
    for needle in ("normalize_count_sample_names",
                   "read_featurecounts_gene_counts",
                   "read_featurecounts_transcript_counts",
                   "check.names = FALSE"):
        check(needle in cm, "count_matrix.R missing featureCounts header guard %r" % needle)
    dex = read(os.path.join(ROOT, "scripts/run_dexseq.r"))
    check("length(sampleinfo$sample_id)/2" not in dex,
          "run_dexseq.r still uses n_samples/2 replicate filter")
    cy = read(os.path.join(ROOT, "scripts/create_yml.py"))
    for needle in ("--conditions", "conditions[barcode]", "at least two conditions"):
        check(needle in cy, "create_yml.py missing G2 condition guard %r" % needle)
    for rel in ("scripts/sample_conditions.sh", "scripts/sample_conditions.R",
                "scripts/count_matrix.R", "scripts/stage_presplit_fastq.py"):
        check(os.path.isfile(os.path.join(ROOT, rel)),
              "missing G2 helper %s" % rel)
    shc = read(os.path.join(ROOT, "scripts/sample_conditions.sh"))
    check("cond = s" in shc and "sub(/_R[0-9]+$/, \"\", cond)" in shc,
          "sample_conditions.sh must derive condition from sample_id group")
    mq = rules.get("multiqc", "")
    check('if [ ! -e "$f" ]; then' in mq,
          "multiqc must skip absent expanded inputs (skip_qc/skip_alignment)")
    check("test/test_audit_g2.py" in read(RUN_SH),
          "test/run.sh must run test_audit_g2.py")
    for needle in ("fastq_stage", "sample_conditions.sh", "mini_annotation.gtf",
                   "skip_demultiplexing=true", "test_audit_g2.py"):
        check(needle in readme, "README must document G2 fix %r" % needle)

    # 11. Usability/accuracy guards (PR #26 review): engine floors, config
    # gating/companion claims, MultiQC inputs, verification scope.
    porting = read(os.path.join(ROOT, "PORTING.md"))
    ci = read(os.path.join(ROOT, ".github/workflows/ci.yml"))
    test_real = read(os.path.join(ROOT, "test", "test_real_tools.py"))
    meta_engine = meta.get("installation", {}).get("engine", "")
    meta_reqs = " ".join(meta.get("installation", {}).get("requirements", []))

    floor_m = re.search(r"Requires \*\*oxo-flow >= (\d+\.\d+\.\d+)\*\*", readme)
    check(floor_m is not None,
          "README must state 'Requires **oxo-flow >= X.Y.Z**'")
    if floor_m:
        floor = floor_m.group(1)
        floor_t = tuple(int(x) for x in floor.split("."))
        check(floor_t >= (0, 32, 0),
              "README engine floor %s must be >= 0.32.0 (acceptance suite: "
              "expand_inputs gather #1380 + template debug)" % floor)
        check("oxo-flow >= " + floor in meta_engine,
              "metadata installation.engine must match README floor %s" % floor)
        check("oxo-flow >= " + floor in porting,
              "PORTING.md must state the README engine floor %s" % floor)
        check(
            "0.13.1" in readme and "--samples @" in readme and
            "0.16.0" in readme and "hash8" in readme and
            "0.21.0" in readme and "input_path" in readme and
            "0.21.2" in readme and 'optional = "any"' in readme and
            "0.17.0" in readme and "targeted" in readme and
            "0.32.0" in readme and "expand_inputs" in readme and "#1380" in readme,
            "README must document the per-feature engine floors "
            "(0.13.1 --samples @, 0.16.0 hash8 envs, 0.21.0 unused input_path, "
            "0.21.2 targeted optional=any from 0.17.0, 0.32.0 #1380)")
        check("0.13.1" in porting and "0.16.0" in porting and
              "0.21.0" in porting and "0.21.2" in porting and
              "optional = \"any\"" in porting and "0.17.0" in porting and
              "0.32.0" in porting and "expand_inputs" in porting and
              "#1380" in porting,
              "PORTING.md must document the per-feature engine floors")
        check("0.32.0" in meta_engine and "0.32.0" in readme,
              "metadata/README must state the 0.32.0 overall floor")
    check("Requires **oxo-flow >= 0.12.0**" not in readme and
          "oxo-flow >= 0.12.0" not in meta_engine and
          "Requires **oxo-flow >= 0.16.0**" not in readme and
          "install >= 0.16.0" not in readme and
          ">= 0.16.0" not in meta_engine and
          "Requires **oxo-flow >= 0.21.2**" not in readme and
          "oxo-flow >= 0.21.2" not in meta_engine,
          "stale 0.12/0.16/0.21 engine-floor claims remain")
    check("required here" not in porting,
          "PORTING.md must not imply 0.16.0 is the overall requirement")
    for rel in ("test/engine_floor_probe.py", "test/test_audit_g2.py",
                "test/run.sh", ".github/workflows/ci.yml"):
        check("--no-ai-recover" not in read(os.path.join(ROOT, rel)),
              "%s uses --no-ai-recover (requires oxo-flow >= 0.32.0; the "
              "suite/probe must not depend on it)" % rel)
    probe_text = read(os.path.join(ROOT, "test", "engine_floor_probe.py"))
    check('"-t", "jaffal_ref"' in probe_text,
          "engine_floor_probe.py must target jaffal_ref so dead-node "
          "pruning is exercised on affected engines")
    check('"validate", wf_skip' in probe_text and
          '"validate", wf_on' in probe_text and
          "skip_demultiplexing" in probe_text and "E010" in probe_text,
          "engine_floor_probe.py must exercise both validate gate-on/off "
          "checks for the pre-split missing input_path")
    for txt, label in ((readme, "README.md"), (porting, "PORTING.md")):
        check("targeted runs" in txt.lower() and "0.17.0" in txt and
              "0.18.0-0.21.1" not in txt,
              "%s must qualify optional=any pruning to targeted runs from "
              "0.17.0 (not all runs, not only 0.18.0-0.21.1)" % label)
    check("0.12-0.14" in porting,
          "PORTING.md should note pre-0.16 env naming used the plain YAML name")
    ci_pins = re.findall(
        r"releases/download/v(\d+\.\d+\.\d+)/oxo-flow-v\1", ci)
    readme_pins = re.findall(
        r"releases/download/v(\d+\.\d+\.\d+)/oxo-flow-v\1", readme)
    check(bool(ci_pins) and bool(floor_m) and
          tuple(int(x) for x in ci_pins[0].split(".")) >= floor_t,
          "CI must pin an oxo-flow release >= the documented floor")
    check(ci_pins and readme_pins and ci_pins[0] == readme_pins[0],
          "CI and README must pin the same oxo-flow release (got %r vs %r)"
          % (ci_pins, readme_pins))
    check("sha256sum -c -" in ci and re.search(r"\b[0-9a-f]{64}\b", ci) is not None,
          "CI must verify the release tarball checksum")
    check("test/engine_floor_probe.py" in ci,
          "CI must run test/engine_floor_probe.py")
    check("test/engine_floor_probe.py" in read(RUN_SH),
          "test/run.sh must run test/engine_floor_probe.py")
    check(os.path.isfile(os.path.join(ROOT, "test/engine_floor_probe.py")),
          "missing test/engine_floor_probe.py")
    check("sha256sum" in readme and "conda env create -n" in readme and
          "sha256sum" in porting and 'conda env create -n "${name}-${hash}"' in porting,
          "README/PORTING must give a copy-paste hash-named env pre-stage example")

    # Rule blocks for gate checks.
    blocks = {}
    for block in re.split(r"(?m)^\[\[rules\]\]\s*$", wf_text)[1:]:
        nm = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
        if nm:
            blocks[nm.group(1)] = block

    def when_of(rule):
        m = re.search(r'(?m)^when\s*=\s*("(?:[^"\\]|\\.)*"|\'(?:[^\'\\]|\\.)*\')',
                      blocks.get(rule, ""))
        return m.group(1) if m else ""

    # skip_qc does not gate MultiQC; skip_multiqc does.
    check("!config.skip_qc" in when_of("nanoplot") and
          "!config.skip_qc" in when_of("fastqc"),
          "nanoplot/fastqc must be gated by !config.skip_qc")
    check(when_of("multiqc") == '"!config.skip_multiqc"',
          "multiqc must be gated only by !config.skip_multiqc, got %r"
          % when_of("multiqc"))
    skip_qc_row = next((ln for ln in readme.splitlines()
                        if ln.startswith("| `skip_qc` |")), "")
    check("does **not** skip MultiQC" in skip_qc_row and
          "skip_multiqc" in skip_qc_row,
          "README skip_qc row must state that it does not skip MultiQC and "
          "point to skip_multiqc")
    check("skip QC rules (NanoPlot, FastQC, MultiQC)" not in readme,
          "README still claims skip_qc skips MultiQC")

    # nanopolish_fast5 gates all five directRNA modification rules.
    mod_rules = ("nanopolish_index_eventalign", "xpore_dataprep",
                 "xpore_diffmod", "m6anet_dataprep", "m6anet_inference")
    for rule in mod_rules:
        cond = when_of(rule)
        check('config.protocol == "directRNA"' in cond and
              "!config.skip_modification_analysis" in cond and
              'config.nanopolish_fast5 != ""' in cond,
              "rule %s must require directRNA, !skip_modification_analysis "
              "and nanopolish_fast5 != \"\": %r" % (rule, cond))
    skip_mod_row = next((ln for ln in readme.splitlines()
                         if ln.startswith("| `skip_modification_analysis` |")), "")
    fast5_row = next((ln for ln in readme.splitlines()
                      if ln.startswith("| `nanopolish_fast5` |")), "")
    check("all directRNA modification rules" in skip_mod_row and
          "`nanopolish_fast5`" in skip_mod_row,
          "README skip_modification_analysis row must list all directRNA "
          "modification rules and the nanopolish_fast5 requirement")
    check("all five rules" in fast5_row and "xPore/m6anet" in fast5_row,
          "README nanopolish_fast5 row must state that empty fast5 disables "
          "all five rules including xPore/m6anet")
    check("empty disables nanopolish event alignment" not in readme and
          "nanopolish also requires `nanopolish_fast5`" not in readme,
          "README still contains the narrow nanopolish_fast5 claim")
    for rule in ("xpore_dataprep", "m6anet_dataprep"):
        check('config.nanopolish_fast5 != ""' in when_of(rule),
              "%s fidelity gate must include nanopolish_fast5" % rule)

    # GTF requirement scope and samplesheet metadata-only columns.
    gtf_row = next((ln for ln in readme.splitlines()
                    if ln.startswith("| `gtf` |")), "")
    check("required" in gtf_row and "quantification" in gtf_row and
          "xPore" in gtf_row,
          "README gtf row must mark GTF required for quantification/differential "
          "and xPore, not only junction beds")
    check("only needed for the `cDNA`/`directRNA` junction-bed path" not in readme,
          "README still claims GTF is only needed for junction-bed")
    check("xPore dataprep" in meta_reqs and "quantification" in meta_reqs and
          "metadata only" in meta_reqs and "optional GTF" not in meta_reqs,
          "metadata requirements must document GTF scope and samplesheet "
          "fasta/gtf metadata-only semantics")
    check("metadata only" in readme and "do **not**" in readme and
          "per-sample references" in readme,
          "README must state samplesheet fasta/gtf cells are metadata only "
          "and do not select per-sample references")
    for rule in ("gtf2bed", "bambu", "stringtie2", "xpore_dataprep"):
        check('"{config.gtf}"' in blocks.get(rule, ""),
              "rule %s must declare {config.gtf} as an input" % rule)

    # MultiQC inputs exclude NanoPlot (port and upstream).
    mq_block = blocks.get("multiqc", "")
    check("nanoplot" not in mq_block.lower(),
          "multiqc rule must not declare NanoPlot inputs")
    check("aggregates everything" not in readme and
          "aggregates NanoPlot" not in readme and
          "does **not** aggregate NanoPlot" in readme,
          "README must correct MultiQC/NanoPlot aggregation claims")
    qc_idx = readme.find("- **MultiQC:**")
    check(qc_idx != -1 and "NanoPlot" in readme[qc_idx:qc_idx + 700],
          "README QC checklist must mention NanoPlot is not aggregated")

    # Verification scope claims match executed/optional test coverage.
    check("see test notes" not in readme,
          "README still points at nonexistent 'test notes'")
    check("tool-execution verified" not in readme,
          "README still claims 'tool-execution verified' quantification")
    vs_start = readme.find("## Verification scope")
    vs_end = readme.find("\n## ", vs_start + 1)
    vs = readme[vs_start:vs_end if vs_end != -1 else len(readme)]
    for line in vs.splitlines():
        low = line.lower()
        if not line.startswith("|"):
            continue
        if "medaka" in low:
            check("live-verified" not in low and "stub" in low and
                  "not live-covered" in low,
                  "medaka verification row must be labeled stub/not live-covered")
        if "sniffles/cutesv" in low:
            check("live-verified" not in low and "stub" in low and
                  "optional" in low,
                  "Sniffles/cuteSV verification row must be labeled stub + optional")
        if "quantification" in low:
            check("stub" in low and "not live-covered" in low,
                  "quantification verification row must be labeled stub/not live-covered")
        if "nanolyse" in low:
            check("live-verified" not in low and "stub" in low,
                  "NanoLyse verification row must be labeled stub + optional real tool")
        if "rna fusion" in low:
            check("not live-covered" in low,
                  "RNA fusion row must be labeled not live-covered")
    check("does not execute the full medaka or Sniffles/cuteSV" in readme and
          "is not invoked by `test/run.sh` or CI" in readme,
          "README must state the optional test_real_tools.py coverage and "
          "that it is not invoked by run.sh/CI")
    check("test/test_real_tools.py" in readme and "optional" in readme,
          "README must describe test_real_tools.py as optional")
    for fn in ("check_real_bcftools_tabix", "check_real_nanolyse",
               "check_real_bpipe_jaffal", "check_real_pepper_smoke"):
        check(fn in test_real,
              "test_real_tools.py coverage changed (%s missing); update README "
              "Verification scope" % fn)
    for rule in ("medaka_variant", "sniffles", "cutesv", "bambu",
                 "stringtie2", "deseq2", "dexseq", "xpore_diffmod"):
        check('run_rule("%s"' % rule not in test_real,
              "test_real_tools.py now executes %s; update README Verification "
              "scope" % rule)
    check("jaffa 2.3--hdfd78af_0" not in readme,
          "README fidelity label should match the env pin jaffa 2.3")
    check("sorted and deduplicated" in readme,
          "README sample_bams docs must state sorted/deduplicated order")
    check("not invoked by" in readme,
          "README must state optional real-tool tests are not in CI/run.sh")

    if errors:
        print("offline checks FAILED:")
        for err in errors:
            print("  - " + err)
        sys.exit(1)
    print("offline checks PASS (%d rules, %d pipeline shells with pipefail)"
          % (len(rules), len(piped)))


if __name__ == "__main__":
    main()
