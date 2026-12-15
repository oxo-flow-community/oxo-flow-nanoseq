#!/usr/bin/env python3
"""Cheap offline assertions for the oxo-flow-nanoseq port.

Runs without oxo-flow or containers (stdlib only; works on Python 3.6+):
keeps the upstream-faithful config defaults, fixture overrides, README
coherence, strict pipeline shells and metadata rule inventory in sync.
"""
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

    if errors:
        print("offline checks FAILED:")
        for err in errors:
            print("  - " + err)
        sys.exit(1)
    print("offline checks PASS (%d rules, %d pipeline shells with pipefail)"
          % (len(rules), len(piped)))


if __name__ == "__main__":
    main()
