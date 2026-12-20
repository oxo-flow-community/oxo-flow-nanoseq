#!/usr/bin/env python3
"""Sandbox, engine-expansion and stub-tool helpers for branch execution tests."""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import glob

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STUB_SOURCE = os.path.join(ROOT, "test", "stub_tools.py")
EXECUTED_RULES = set()

TOOL_NAMES = [
    "qcat", "NanoPlot", "fastqc", "samtools", "minimap2", "bedtools",
    "bedGraphToBigWig", "bedToBigBed",
    "bcftools", "tabix", "bgzip", "graphmap2", "medaka_variant",
    "run_deepvariant", "run_pepper_margin_deepvariant", "sniffles",
    "cuteSV", "NanoLyse", "bpipe", "multiqc", "Rscript", "stringtie",
    "featureCounts", "nanopolish", "xpore", "m6anet-dataprep",
    "m6anet-run_inference", "curl",
]


def find_oxo():
    return os.environ.get("OXO", "oxo-flow")


def find_python3_with_yaml():
    """Rule shells call `python3`; dumpsoftwareversions needs >=3.9 + PyYAML."""
    probe = (
        "import sys, yaml; "
        "assert sys.version_info[0] >= 3 and sys.version_info[1] >= 9, sys.version"
    )
    candidates = [
        os.environ.get("NANOSEQ_TEST_PYTHON", ""),
        sys.executable,
        os.environ.get("BENCH_PYTHON", ""),
    ]
    # Bench host: borrow a Python >=3.9 + PyYAML interpreter from an existing
    # workflow env (no env builds); prefer common envs with PyYAML.
    for pat in (
        "~/.conda/envs/multiqc*/bin/python",
        "~/.conda/envs/bambu*/bin/python",
        "~/.conda/envs/xpore*/bin/python",
        "~/.conda/envs/deepvariant*/bin/python",
    ):
        candidates.extend(sorted(glob.glob(os.path.expanduser(pat))))
    candidates.extend([
        shutil.which("python3.13") or "",
        shutil.which("python3.12") or "",
        shutil.which("python3.11") or "",
        shutil.which("python3") or "",
    ])
    for cand in candidates:
        if not cand or not os.path.exists(cand):
            continue
        try:
            rc = subprocess.call([cand, "-c", probe],
                                 stdout=subprocess.DEVNULL,
                                 stderr=subprocess.DEVNULL)
        except OSError:
            continue
        if rc == 0:
            return cand
    return None


def format_toml_value(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, list):
        return json.dumps(value)
    return json.dumps(str(value))


def apply_overrides(text, overrides, samples=None):
    overrides = dict(overrides or {})
    lines = text.splitlines(True)
    out = []
    in_config = False
    seen = set()
    for line in lines:
        if re.match(r"^\s*\[config\]\s*$", line):
            in_config = True
            out.append(line)
            continue
        if in_config and re.match(r"^\s*\[", line) and not re.match(r"^\s*\[config\]\s*$", line):
            in_config = False
        if in_config:
            m = re.match(r"^([A-Za-z0-9_]+)\s*=", line)
            if m and m.group(1) in overrides:
                key = m.group(1)
                out.append("%s = %s\n" % (key, format_toml_value(overrides[key])))
                seen.add(key)
                continue
        out.append(line)
    missing = sorted(set(overrides) - seen)
    if missing:
        raise ValueError("unknown [config] keys in overrides: %r" % missing)
    text = "".join(out)
    if samples is not None:
        new_samples = format_toml_value(list(samples))
        text, n = re.subn(r"(?m)^(\s*samples\s*=\s*)\[[^\]]*\]",
                          lambda m: m.group(1) + new_samples, text, count=1)
        if n != 1:
            raise ValueError("could not replace [[sample_groups]] samples")
    return text


class InstanceResult(object):
    def __init__(self, name, outputs, shell, rc, stdout, stderr):
        self.name = name
        self.outputs = outputs
        self.shell = shell
        self.rc = rc
        self.stdout = stdout
        self.stderr = stderr


class Sandbox(object):
    def __init__(self, overrides=None, samples=None, oxo=None):
        self.oxo = oxo or find_oxo()
        self.overrides = dict(overrides or {})
        self.samples = samples
        self.root = tempfile.mkdtemp(prefix="oxo-nanoseq-branch-")
        self.stubs = os.path.join(self.root, ".stubs")
        self.tmp = os.path.join(self.root, ".tmp")
        self.log = os.path.join(self.root, ".stub-calls.jsonl")
        os.makedirs(self.stubs)
        os.makedirs(self.tmp)
        self._copy_repo()
        for tool in TOOL_NAMES:
            link = os.path.join(self.stubs, tool)
            if os.path.lexists(link):
                os.unlink(link)
            os.symlink(STUB_SOURCE, link)
        py3 = find_python3_with_yaml()
        if py3:
            os.symlink(py3, os.path.join(self.stubs, "python3"))
        # BSD/macOS zcat only accepts .Z; GNU zcat accepts .gz.  Shim it so
        # local runs match the Linux bench host (gzip -dc is equivalent).
        zcat = os.path.join(self.stubs, "zcat")
        with open(zcat, "w") as fh:
            fh.write("#!/bin/sh\nexec gzip -dc \"$@\"\n")
        os.chmod(zcat, 0o755)
        self.env = os.environ.copy()
        self.env["PATH"] = self.stubs + os.pathsep + self.env.get("PATH", "")
        self.env["TMPDIR"] = self.tmp
        self.env["STUB_LOG"] = self.log
        self.env["OXO"] = self.oxo
        # Keep conda env activation from leaking into shell tests.
        for key in ("CONDA_PREFIX", "CONDA_DEFAULT_ENV", "CONDA_PROMPT_MODIFIER"):
            self.env.pop(key, None)

    def _copy_repo(self):
        for name in ("scripts", "assets"):
            shutil.copytree(os.path.join(ROOT, name), os.path.join(self.root, name))
        fixtures_src = os.path.join(ROOT, "test", "fixtures")
        fixtures_dst = os.path.join(self.root, "test", "fixtures")
        shutil.copytree(fixtures_src, fixtures_dst)
        # Engine 0.37+ dry-run validates declared conda specs exist; expose
        # the repository envs/ directory in the sandbox without copying it.
        envs_dst = os.path.join(self.root, "envs")
        if not os.path.lexists(envs_dst):
            os.symlink(os.path.join(ROOT, "envs"), envs_dst)
        text = open(os.path.join(ROOT, "main.oxoflow")).read()
        text = apply_overrides(text, self.overrides, self.samples)
        with open(os.path.join(self.root, "main.oxoflow"), "w") as fh:
            fh.write(text)

    def cleanup(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def reset_log(self):
        if os.path.exists(self.log):
            os.remove(self.log)

    def calls(self):
        if not os.path.exists(self.log):
            return []
        recs = []
        with open(self.log) as fh:
            for line in fh:
                line = line.strip()
                if line:
                    recs.append(json.loads(line))
        return recs

    def debug_instances(self, rule, env_extra=None):
        env = self.env.copy()
        if env_extra:
            env.update(env_extra)
        proc = subprocess.run(
            [self.oxo, "debug", os.path.join(self.root, "main.oxoflow"), "--rule", rule],
            cwd=self.root, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        if proc.returncode != 0:
            raise RuntimeError("oxo-flow debug failed for %s: %s" % (rule, proc.stderr[-2000:]))
        text = proc.stderr
        instances = []
        for part in re.split(r"(?m)^── Rule: ", text)[1:]:
            head = part.splitlines()[0]
            name = head.split(" ──", 1)[0].strip()
            om = re.search(r"(?m)^  Outputs: (.*)$", part)
            outputs = json.loads(om.group(1)) if om else []
            sm = re.search(
                r"(?ms)^  Shell \(expanded\): (.*?)(?=\n\n  Dependencies:|\Z)", part)
            if not sm:
                raise RuntimeError("could not parse expanded shell for %s/%s" % (rule, name))
            shell = sm.group(1)
            # Drop trailing blank lines that belong to the debug formatting.
            shell = re.sub(r"\n+$", "\n", shell)
            instances.append((name, outputs, shell))
        if not instances:
            raise RuntimeError("no expanded instances for rule %s" % rule)
        return instances

    def prepare_output_parents(self, outputs):
        for out in outputs:
            path = out.rstrip("/")
            if not path:
                continue
            parent = os.path.dirname(path)
            if parent:
                os.makedirs(os.path.join(self.root, parent), exist_ok=True)
            if out.endswith("/"):
                os.makedirs(os.path.join(self.root, path), exist_ok=True)

    def run_shell(self, shell, env_extra=None, timeout=120):
        env = self.env.copy()
        if env_extra:
            env.update(env_extra)
        proc = subprocess.run(
            ["bash", "-c", shell], cwd=self.root, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True, timeout=timeout,
        )
        return proc.returncode, proc.stdout, proc.stderr

    def run_rule(self, rule, env_extra=None, expect_rc=0, precreate=None,
                 instances=None, parallel=False, timeout=120, check_outputs=True):
        EXECUTED_RULES.add(rule)
        exp = self.debug_instances(rule, env_extra=env_extra)
        if instances is not None:
            exp = [exp[i] for i in instances]
        if precreate:
            for rel, content in precreate.items():
                path = os.path.join(self.root, rel)
                parent = os.path.dirname(path)
                if parent:
                    os.makedirs(parent, exist_ok=True)
                mode = "wb" if isinstance(content, bytes) else "w"
                with open(path, mode) as fh:
                    fh.write(content)
        results = []
        if parallel:
            procs = []
            for name, outputs, shell in exp:
                self.prepare_output_parents(outputs)
                env = self.env.copy()
                if env_extra:
                    env.update(env_extra)
                p = subprocess.Popen(
                    ["bash", "-c", shell], cwd=self.root, env=env,
                    stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                    universal_newlines=True)
                procs.append((name, outputs, shell, p))
            for name, outputs, shell, p in procs:
                out, err = p.communicate(timeout=timeout)
                results.append(InstanceResult(name, outputs, shell, p.returncode, out, err))
        else:
            for name, outputs, shell in exp:
                self.prepare_output_parents(outputs)
                rc, out, err = self.run_shell(shell, env_extra=env_extra, timeout=timeout)
                results.append(InstanceResult(name, outputs, shell, rc, out, err))
        for res in results:
            if res.rc != expect_rc:
                raise AssertionError(
                    "rule %s instance %s expected rc=%s got rc=%s\nSTDOUT:\n%s\nSTDERR:\n%s"
                    % (rule, res.name, expect_rc, res.rc, res.stdout[-3000:], res.stderr[-5000:]))
            if expect_rc == 0 and check_outputs:
                for out in res.outputs:
                    path = os.path.join(self.root, out.rstrip("/"))
                    if not os.path.exists(path):
                        raise AssertionError(
                            "rule %s instance %s did not produce declared output %s"
                            % (rule, res.name, out))
        return results
