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

    # 3. README stays coherent with defaults + fixture + bench coverage.
    check("barcode_kit = Auto" in readme,
          "README must document default barcode_kit = Auto")
    check("qcat_simple" in readme and "qcat_simple=true" in readme,
          "README must document the fixture qcat_simple override")
    check("barcode_kit=RBK001" in readme,
          "README must show the fixture barcode_kit=RBK001 override")
    check("test/fixtures/fixture.args" in readme,
          "README must point at test/fixtures/fixture.args")
    check("skip_fusion_analysis=true" in readme,
          "README must document bench profile skip_fusion_analysis=true")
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
            "onnxruntime=1.10.0", "pysam=0.19.1", "setuptools==70.3.0",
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

    if errors:
        print("offline checks FAILED:")
        for err in errors:
            print("  - " + err)
        sys.exit(1)
    print("offline checks PASS (%d rules, %d pipeline shells with pipefail)"
          % (len(rules), len(piped)))


if __name__ == "__main__":
    main()
