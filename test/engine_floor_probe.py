#!/usr/bin/env python3
"""Probe the installed oxo-flow against the documented floor and features.

The README/PORTING/metadata floor is oxo-flow >= 0.32.0 because the
workflow, its documented recipes and the acceptance suite use features whose
engine fixes landed at 0.13.1 (--samples @file), 0.16.0 (content-addressed
<name>-<hash8> envs), 0.21.0 (skip missing-input checks for when-gated-off
rules), 0.21.2 (keep optional="any" rules when their producers are
when-gated false; targeted pruning affects <= 0.21.1) and 0.32.0
(expand_inputs gathers stay planned when skip_qc/skip_alignment removes QC
inputs, #1380; template-expanded debug used by test/run.sh). This probe
executes the documented shapes offline, without building environments or
running real tools.
"""
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
README = os.path.join(ROOT, "README.md")
META = os.path.join(ROOT, "metadata.json")
OXO = os.environ.get("OXO", "oxo-flow")


def fail(message):
    print("engine-floor probe FAILED: " + message)
    sys.exit(1)


def check(cond, message):
    if not cond:
        fail(message)


def semver(text):
    parts = text.split(".")
    check(len(parts) >= 2 and all(p.isdigit() for p in parts[:3]),
          "unparseable semantic version %r" % text)
    while len(parts) < 3:
        parts.append("0")
    return tuple(int(p) for p in parts[:3])


def documented_floor():
    readme = open(README).read()
    m = re.search(r"Requires \*\*oxo-flow >= (\d+\.\d+\.\d+)\*\*", readme)
    check(m is not None,
          "README must state 'Requires **oxo-flow >= X.Y.Z**'")
    floor = m.group(1)
    meta = json.load(open(META))
    engine = meta.get("installation", {}).get("engine", "")
    check("oxo-flow >= " + floor in engine,
          "metadata installation.engine floor does not match README floor %s"
          % floor)
    return floor


def probe_version(floor):
    proc = subprocess.run([OXO, "--version"], stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, universal_newlines=True,
                          timeout=60)
    check(proc.returncode == 0,
          "cannot run %s --version: %s" % (OXO, proc.stdout[-500:]))
    m = re.search(r"(\d+\.\d+\.\d+)", proc.stdout)
    check(m is not None, "unparseable --version output: %r" % proc.stdout)
    version = m.group(1)
    check(semver(version) >= semver(floor),
          "installed oxo-flow %s is below the documented floor %s"
          % (version, floor))
    return version


def dry_run(extra, out_dir):
    cmd = [OXO, "dry-run", os.path.join(ROOT, "main.oxoflow"), "--json",
           "--arg", "out_dir=" + out_dir] + list(extra)
    proc = subprocess.run(cmd, cwd=ROOT, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True,
                          timeout=120)
    check(proc.returncode == 0,
          "dry-run failed (%s): %s" % (" ".join(extra), proc.stderr[-2000:]))
    return json.loads(proc.stdout)


def status_map(data):
    plan = data.get("plan")
    if plan is None:
        plan = data.get("checkpoint_preview", {}).get("plan", [])
    return dict((entry["name"], entry["status"]) for entry in plan)


def match_status(statuses, prefix):
    hits = [st for name, st in statuses.items()
            if name == prefix or name.startswith(prefix + "_cohort_")]
    check(hits, "no planned rule matching %r in dry-run plan" % prefix)
    if "run" in hits:
        return "run"
    if "skip" in hits:
        return "skip"
    return hits[0]


def probe_env_naming(tmp):
    """verify the engine addresses envs as <name>-<sha256(spec)[:8]>."""
    work = os.path.join(tmp, "envprobe")
    envs = os.path.join(work, "envs")
    stubs = os.path.join(work, ".stubs")
    fake_prefix = os.path.join(work, "fake-prefix")
    os.makedirs(envs)
    os.makedirs(stubs)
    os.makedirs(os.path.join(fake_prefix, "bin"))
    open(os.path.join(fake_prefix, "bin", "python"), "w").write("#!/bin/sh\n")
    spec = os.path.join(envs, "probe.yaml")
    open(spec, "w").write(
        "name: probe\n"
        "channels:\n"
        "  - conda-forge\n"
        "dependencies:\n"
        "  - python=3.9\n")
    open(os.path.join(work, "probe.oxoflow"), "w").write(
        '[workflow]\n'
        'name = "probe"\n'
        'version = "1.0.0"\n'
        'description = "env naming probe"\n'
        'author = "test"\n'
        '\n'
        '[config]\n'
        'out_dir = "results"\n'
        '\n'
        '[[sample_groups]]\n'
        'name = "g"\n'
        'samples = ["s1"]\n'
        '\n'
        '[[rules]]\n'
        'name = "r"\n'
        'output = ["{config.out_dir}/out.txt"]\n'
        'shell = """\n'
        'set -euo pipefail\n'
        'echo hi > {output[0]}\n'
        '"""\n'
        '\n'
        '[rules.environment]\n'
        'conda = "envs/probe.yaml"\n')
    fake_conda = os.path.join(stubs, "conda")
    open(fake_conda, "w").write(
        "#!/usr/bin/env bash\n"
        "log=\"$(dirname \"$0\")/conda.log\"\n"
        "printf '%%s\\n' \"$*\" >> \"$log\"\n"
        "case \"$1\" in\n"
        "  --version) echo 'conda 24.1.0'; exit 0 ;;\n"
        "  info) if [[ \"$*\" == *--json* ]]; then\n"
        "          echo '{\"root_prefix\":\"%s\"}'\n"
        "        else echo \"%s\"; fi; exit 0 ;;\n"
        "  env) echo '{\"envs\":[\"%s\"]}'; exit 0 ;;\n"
        "  run)\n"
        "    shift\n"
        "    while [ \"$#\" -gt 0 ]; do\n"
        "      case \"$1\" in\n"
        "        --no-capture-output|--live-stream) shift ;;\n"
        "        -n|--name|-p|--prefix) shift 2 ;;\n"
        "        --) shift; break ;;\n"
        "        *) break ;;\n"
        "      esac\n"
        "    done\n"
        "    export CONDA_PREFIX=\"%s\"\n"
        "    exec \"$@\"\n"
        "    ;;\n"
        "  *) exit 0 ;;\n"
        "esac\n" % (fake_prefix, fake_prefix, fake_prefix, fake_prefix))
    os.chmod(fake_conda, 0o755)
    log = os.path.join(stubs, "conda.log")
    env = os.environ.copy()
    env["PATH"] = stubs + os.pathsep + env.get("PATH", "")
    for key in ("CONDA_EXE", "CONDA_PREFIX", "CONDA_DEFAULT_ENV", "CONDA_SHLVL",
                "MAMBA_EXE", "CONDA_PYTHON_EXE"):
        env.pop(key, None)
    proc = subprocess.run(
        [OXO, "run", os.path.join(work, "probe.oxoflow"), "-j", "1"],
        cwd=work, env=env, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, universal_newlines=True, timeout=120)
    check(proc.returncode == 0,
          "minimal env-naming workflow failed: %s" % proc.stdout[-3000:])
    lines = open(log).read().splitlines() if os.path.exists(log) else []
    names = []
    for line in lines:
        m = re.search(r"(?:^|\s)-n\s+(\S+)", line)
        if m:
            names.append(m.group(1))
    expected = ("probe-" + hashlib.sha256(open(spec, "rb").read())
                .hexdigest()[:8])
    check(names, "engine did not invoke conda run -n <env>: %r" % lines)
    check(expected in names,
          "engine did not use content-addressed env %s (saw %r); "
          "oxo-flow >= 0.16.0 required" % (expected, names))
    check("probe" not in names,
          "engine used plain env name 'probe'; hashed name required")


def probe_samples_at_file(tmp):
    # Distinct group/sample IDs: the shipped defaults are [[sample_groups]]
    # name = "cohort", samples = ["barcode01", "barcode02"] (main.oxoflow).
    # Probing with those exact IDs cannot distinguish replacement from a
    # no-op or append, so a sheet with different IDs proves `--samples
    # @file` REPLACES the defaults and the old default IDs are absent.
    sheet = os.path.join(tmp, "samplesheet.tsv")
    open(sheet, "w").write(
        "name\tsamples\n"
        "nsprobe\tfollowA,followB\n")
    data = dry_run(["--samples", "@" + sheet], os.path.join(tmp, "out-cohort"))
    samples = data.get("samples", {}).get("ready_names", [])
    check(sorted(samples) == ["followA", "followB"],
          "--samples @file selected %r instead of followA/followB"
          % samples)
    groups = data.get("sample_groups", [])
    check(any(g.get("name") == "nsprobe" and
              sorted(g.get("samples", [])) == ["followA", "followB"]
              for g in groups),
          "--samples @file did not define the nsprobe group: %r" % groups)
    group_names = [g.get("name") for g in groups]
    check("cohort" not in group_names,
          "--samples @file left the default 'cohort' group in the plan: %r"
          % groups)
    group_samples = sorted(
        s for g in groups for s in g.get("samples", []))
    check("barcode01" not in group_samples and "barcode02" not in group_samples,
          "--samples @file kept the default barcode samples in the plan: %r"
          % groups)


def probe_fusion_optional_any(tmp):
    out = os.path.join(tmp, "out-fusion")
    qdir = os.path.join(out, "qcat", "fastq")
    os.makedirs(qdir)
    open(os.path.join(qdir, "barcode01.fastq.gz"), "wb").write(b"stub")
    ref = os.path.join(tmp, "jaffal_ref")
    os.makedirs(ref)
    open(os.path.join(ref, "JAFFAL.groovy"), "w").write("// stub groovy\n")
    gtf = os.path.join(ROOT, "test", "fixtures", "rna", "mini_annotation.gtf")
    data = dry_run([
        "--samples", "first:1",
        "-t", "jaffal_ref",
        "--arg", "protocol=cDNA",
        "--arg", "jaffal_ref_dir=" + ref,
        "--arg", "gtf=" + gtf,
        "--arg", "gtf_base=mini_annotation",
    ], out)
    statuses = status_map(data)
    # Targeting jaffal_ref is essential: untargeted full-DAG plans skip
    # dead-node pruning even on engines before 0.21.2, so an untargeted
    # probe cannot detect the #801 regression. On 0.17.0-0.21.1 the
    # targeted plan is pruned to empty and jaffal_ref disappears.
    jaffal = [(name, st) for name, st in statuses.items()
              if name.startswith("jaffal_ref")]
    check(jaffal,
          "targeted dry-run (-t jaffal_ref) produced no jaffal_ref rule: "
          "engines <= 0.21.1 can prune optional=\"any\" rules when the "
          "producer is when-gated false; oxo-flow >= 0.21.2 is required (#801)")
    check(any(st == "run" for _, st in jaffal),
          "targeted jaffal_ref was skipped for a user-supplied "
          "jaffal_ref_dir (statuses=%r); oxo-flow >= 0.21.2 is required to "
          "keep optional=\"any\" rules when the producer is when-gated "
          "false (#801)" % jaffal)
    check(statuses.get("get_jaffal_ref") in (None, "skip"),
          "get_jaffal_ref should be skipped/absent with user jaffal_ref_dir: %r"
          % statuses.get("get_jaffal_ref"))


def _validate_workflow(tmp, name, skip_demux, missing):
    work = os.path.join(tmp, name)
    os.makedirs(work)
    for entry in ("scripts", "assets", "test", "envs"):
        os.symlink(os.path.join(ROOT, entry), os.path.join(work, entry))
    text = open(os.path.join(ROOT, "main.oxoflow")).read()
    text, n1 = re.subn(r"(?m)^skip_demultiplexing\s*=\s*(true|false)\s*$",
                       "skip_demultiplexing = " + ("true" if skip_demux else "false"),
                       text, count=1)
    text, n2 = re.subn(r'(?m)^input_path\s*=\s*"[^"]*"\s*$',
                       'input_path = "' + missing + '"', text, count=1)
    check(n1 == 1 and n2 == 1,
          "could not rewrite skip_demultiplexing/input_path for validate probe")
    wf = os.path.join(work, "main.oxoflow")
    open(wf, "w").write(text)
    return wf


def probe_presplit_unused_input(tmp):
    out = os.path.join(tmp, "out-presplit")
    sheet = os.path.join(ROOT, "test", "fixtures",
                         "samplesheet_two_conditions.csv")
    missing = os.path.join(tmp, "missing-unused.fastq.gz")
    data = dry_run([
        "--samples", "first:1",
        "--arg", "skip_demultiplexing=true",
        "--arg", "input=" + sheet,
        "--arg", "input_path=" + missing,
    ], out)
    statuses = status_map(data)
    check(match_status(statuses, "qcat") == "skip",
          "qcat should be skipped when skip_demultiplexing=true")
    check(match_status(statuses, "fastq_stage") == "run",
          "fastq_stage should run when skip_demultiplexing=true")
    check(not os.path.exists(missing),
          "probe unexpectedly created the unused input_path")

    # #497 is a validate/missing-source gate, not a dry-run plan check:
    # validate the real workflow with the missing unused input_path while
    # skip_demultiplexing=true (must pass), then with the gate off (must
    # fail the E010/missing-input check). This catches both a missing
    # when-gated-off skip and a globally disabled input-existence check.
    wf_skip = _validate_workflow(tmp, "validate-skip", True, missing)
    proc = subprocess.run([OXO, "validate", wf_skip], cwd=os.path.dirname(wf_skip),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          universal_newlines=True, timeout=120)
    check(proc.returncode == 0,
          "validate failed with skip_demultiplexing=true and a missing unused "
          "input_path; engine >= 0.21.0 skips missing-input checks for "
          "when-gated-off rules (#497): %s" % proc.stdout[-3000:])
    wf_on = _validate_workflow(tmp, "validate-on", False, missing)
    proc_on = subprocess.run([OXO, "validate", wf_on], cwd=os.path.dirname(wf_on),
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             universal_newlines=True, timeout=120)
    check(proc_on.returncode != 0 and
          ("does not exist" in proc_on.stdout or "E010" in proc_on.stdout),
          "validate must fail on the missing input_path when "
          "skip_demultiplexing=false (control for #497): rc=%d output=%s"
          % (proc_on.returncode, proc_on.stdout[-3000:]))


def main():
    floor = documented_floor()
    version = probe_version(floor)
    print("==> engine version %s satisfies documented floor %s"
          % (version, floor))
    tmp = tempfile.mkdtemp(prefix="oxo-nanoseq-floor-")
    try:
        probe_env_naming(tmp)
        print("==> PASS env hashing (<name>-<hash8>)")
        probe_samples_at_file(tmp)
        print("==> PASS --samples @cohort.tsv sample-sheet replacement")
        probe_fusion_optional_any(tmp)
        print("==> PASS targeted optional=\"any\" user-supplied jaffal_ref "
              "branch stays planned")
        probe_presplit_unused_input(tmp)
        print("==> PASS pre-split recipe with unused input_path")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("engine-floor probe PASS (oxo-flow %s, floor %s)"
          % (version, floor))


if __name__ == "__main__":
    main()
