#!/usr/bin/env python3
"""Executed G2 scientific-audit regression tests for oxo-flow-nanoseq.

Covers the five audit findings with deterministic fixtures and boundary
stubs, plus explicit mutation checks that restore the old buggy behavior and
prove the assertions catch it. Tool stubs model command/output contracts, not
the scientific algorithms (the README labels this boundary honestly).
"""
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from branch_harness import ROOT, Sandbox, find_oxo  # noqa: E402

FAILURES = []


def check(cond, msg):
    if not cond:
        FAILURES.append(msg)


def read(path):
    with open(path) as handle:
        return handle.read()


def gz_write(path, text):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with gzip.open(path, "wt") as handle:
        handle.write(text)


def gz_read(path):
    with gzip.open(path, "rt") as handle:
        return handle.read()


def dry_plan(sb, args=None, samples=None):
    cmd = [sb.oxo, "dry-run", os.path.join(sb.root, "main.oxoflow"), "--json"]
    if samples is not None:
        cmd += ["--samples", ",".join(samples)]
    cmd += list(args or [])
    proc = subprocess.run(
        cmd, cwd=sb.root, env=sb.env, stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, universal_newlines=True,
    )
    if proc.returncode != 0:
        raise AssertionError("dry-run failed: %s" % proc.stderr[-3000:])
    data = json.loads(proc.stdout)
    return data, dict((p["name"], p["status"]) for p in data["plan"])


def debug_text(sb, rule):
    proc = subprocess.run(
        [sb.oxo, "debug", os.path.join(sb.root, "main.oxoflow"), "--rule", rule],
        cwd=sb.root, env=sb.env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    if proc.returncode != 0:
        raise AssertionError("debug failed for %s: %s" % (rule, proc.stderr[-3000:]))
    return proc.stderr


def find_calls(sb, tool):
    if not os.path.exists(sb.log):
        return []
    calls = []
    with open(sb.log) as handle:
        for line in handle:
            line = line.strip()
            if line:
                rec = json.loads(line)
                if rec["tool"] == tool:
                    calls.append(rec)
    return calls


def make_validated_sheet(root, rows):
    sheet = os.path.join(root, "presplit.csv")
    with open(sheet, "w") as handle:
        handle.write("group,replicate,barcode,input_file,fasta,gtf\n")
        for row in rows:
            handle.write(",".join(row) + "\n")
    return sheet


def run_shell_cmd(cmd, cwd):
    return subprocess.run(
        cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True,
    )


# ---------------------------------------------------------------------------
# Finding: skip_demultiplexing unreachable downstream + configurable barcodes
# ---------------------------------------------------------------------------
def test_skip_demultiplexing_plan():
    samples = ["barcode01", "barcode02", "barcode03", "barcode04"]
    sb = Sandbox(
        samples=samples,
        overrides={
            "skip_demultiplexing": True,
            "input": "test/fixtures/samplesheet_two_conditions.csv",
        },
    )
    try:
        data, status = dry_plan(sb)
        check(status.get("qcat") == "skip", "qcat should be skipped with skip_demultiplexing")
        for n in ("fastq_stage_cohort_barcode01", "fastq_stage_cohort_barcode02",
                  "fastq_stage_cohort_barcode03", "fastq_stage_cohort_barcode04"):
            check(status.get(n) == "run", "skip_demux staging not scheduled: %s (%r)"
                  % (n, status.get(n)))
        downstream = [
            "nanoplot_cohort_barcode01", "fastqc_cohort_barcode01",
            "minimap2_index", "minimap2_align_cohort_barcode01",
            "samtools_view_cohort_barcode01", "samtools_sort_cohort_barcode01",
            "samtools_index_cohort_barcode01", "samtools_stats_cohort_barcode01",
            "samtools_idxstats_cohort_barcode01", "samtools_flagstat_cohort_barcode01",
            "bedtools_genomecov_cohort_barcode01",
            "ucsc_bedgraphtobigwig_cohort_barcode01", "multiqc",
            "dumpsoftwareversions",
        ]
        for n in downstream:
            check(status.get(n) == "run", "skip_demux downstream rule not reachable: %s (%r)"
                  % (n, status.get(n)))
        check(len([s for s in status.values() if s == "run"]) >= 30,
              "skip_demux plan should execute the downstream cohort")

        # Mutation: remove fastq_stage from a copy -> downstream becomes unreachable.
        wf = os.path.join(sb.root, "main.oxoflow")
        text = read(wf)
        start = text.index('name = "fastq_stage"')
        start = text.rfind("[[rules]]", 0, start)
        end = text.index('# ---------------------------------------------------------------------------\n# 3. NanoPlot', start)
        mutated = text[:start] + text[end:]
        mutated = mutated.replace(
            'output = ["{config.out_dir}/qcat/fastq"]',
            'output = [\n    "{config.out_dir}/qcat/fastq/barcode01.fastq.gz",\n'
            '    "{config.out_dir}/qcat/fastq/barcode02.fastq.gz",\n]',
            1,
        )
        mut_wf = os.path.join(sb.root, "mut.oxoflow")
        open(mut_wf, "w").write(mutated)
        proc = subprocess.run(
            [sb.oxo, "dry-run", mut_wf, "--json"], cwd=sb.root, env=sb.env,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        if proc.returncode != 0:
            # Also acceptable: the planner refuses the broken graph.
            check(True, "mutant rejected")
        else:
            mstatus = dict((p["name"], p["status"])
                           for p in json.loads(proc.stdout)["plan"])
            check(mstatus.get("minimap2_align_cohort_barcode01") != "run",
                  "mutation removing fastq_stage did not make downstream unreachable")
    finally:
        sb.cleanup()


def test_skip_demultiplexing_execution():
    sb = Sandbox(
        samples=["barcode01", "barcode02"],
        overrides={"skip_demultiplexing": True, "input": "presplit.csv"},
    )
    try:
        fq1 = os.path.join(sb.root, "in", "first.fastq.gz")
        fq2 = os.path.join(sb.root, "in", "second.fastq.gz")
        gz_write(fq1, "@b1\nACGT\n+\nIIII\n")
        gz_write(fq2, "@b2\nTGCA\n+\nIIII\n")
        make_validated_sheet(sb.root, [
            ("sample", "1", "01", "in/first.fastq.gz", "test/fixtures/refs/genome.fa", ""),
            ("sample", "2", "02", fq2, "test/fixtures/refs/genome.fa", ""),
        ])
        sb.run_rule("samplesheet_check")
        out1 = os.path.join(sb.root, "results/qcat/fastq/barcode01.fastq.gz")
        out2 = os.path.join(sb.root, "results/qcat/fastq/barcode02.fastq.gz")
        # Stale output must be replaced by the staged input.
        gz_write(out1, "@stale\nAAAA\n+\nIIII\n")
        sb.run_rule("fastq_stage")
        check(gz_read(out1) == "@b1\nACGT\n+\nIIII\n", "barcode01 staged content mismatch")
        check(gz_read(out2) == "@b2\nTGCA\n+\nIIII\n", "barcode02 staged content mismatch")
        for path in (out1, out2):
            check(run_shell_cmd(["gzip", "-t", path], sb.root).returncode == 0,
                  "staged output is not valid gzip: %s" % path)

        # Missing input_file fails closed and leaves no stale output.
        make_validated_sheet(sb.root, [
            ("sample", "1", "01", "", "test/fixtures/refs/genome.fa", ""),
            ("sample", "2", "02", "", "test/fixtures/refs/genome.fa", ""),
        ])
        sb.run_rule("samplesheet_check")
        sb.run_rule("fastq_stage", expect_rc=1)
        check(not os.path.exists(out1) and not os.path.exists(out2),
              "failed staging left stale barcode outputs")

        # Corrupt gzip input fails closed and removes the staged output.
        bad = os.path.join(sb.root, "in", "bad.fastq.gz")
        open(bad, "wb").write(b"not a gzip fastq\n")
        make_validated_sheet(sb.root, [
            ("sample", "1", "01", "in/bad.fastq.gz", "test/fixtures/refs/genome.fa", ""),
            ("sample", "2", "02", "in/bad.fastq.gz", "test/fixtures/refs/genome.fa", ""),
        ])
        sb.run_rule("samplesheet_check")
        sb.run_rule("fastq_stage", expect_rc=1)
        check(not os.path.exists(out1) and not os.path.exists(out2),
              "corrupt gzip input left stale staged output")

        # Fallback directory discovery (directory input option).
        sb2 = Sandbox(
            samples=["barcode01"],
            overrides={"skip_demultiplexing": True,
                       "input": "presplit.csv",
                       "pre_split_fastq_dir": "presplit_dir"},
        )
        try:
            fb = os.path.join(sb2.root, "presplit_dir")
            gz_write(os.path.join(fb, "barcode01.fastq.gz"), "@fb\nGGGG\n+\nIIII\n")
            make_validated_sheet(sb2.root, [
                ("sample", "1", "01", "", "test/fixtures/refs/genome.fa", ""),
            ])
            sb2.run_rule("samplesheet_check")
            sb2.run_rule("fastq_stage")
            fb_out = os.path.join(sb2.root, "results/qcat/fastq/barcode01.fastq.gz")
            check(gz_read(fb_out) == "@fb\nGGGG\n+\nIIII\n",
                  "pre_split_fastq_dir fallback staging failed")
        finally:
            sb2.cleanup()
    finally:
        sb.cleanup()



def test_configurable_barcodes():
    samples = ["barcode10", "barcode11"]
    sb = Sandbox(samples=samples)
    try:
        sb.env["STUB_QCAT_BARCODES"] = "barcode10,barcode11"
        sb.run_rule("samplesheet_check")
        sb.run_rule("qcat")
        for b in samples:
            p = os.path.join(sb.root, "results/qcat/fastq/%s.fastq.gz" % b)
            check(os.path.isfile(p) and gz_read(p), "qcat non-01/02 output missing: " + b)
        sb.run_rule("fastq_stage")
        for b in samples:
            p = os.path.join(sb.root, "results/qcat/fastq/%s.fastq.gz" % b)
            check(os.path.isfile(p), "fastq_stage validation missing " + b)
        _, status = dry_plan(sb)
        for b in samples:
            check(status.get("nanoplot_cohort_" + b) == "run",
                  "non-01/02 barcode not scheduled downstream: " + b)
            check(status.get("fastqc_cohort_" + b) == "run",
                  "non-01/02 barcode fastqc not scheduled: " + b)
        # qcat accepts another kit's barcode names, but the configured
        # sample contract fails closed at fastq_stage on a domain mismatch.
        sb2 = Sandbox(samples=samples)
        try:
            sb2.env["STUB_QCAT_BARCODES"] = "barcode01,barcode02"
            sb2.run_rule("samplesheet_check")
            sb2.run_rule("qcat")
            sb2.run_rule("fastq_stage", expect_rc=1)
            for b in samples:
                check(not os.path.exists(os.path.join(
                    sb2.root, "results/qcat/fastq/%s.fastq.gz" % b)),
                    "domain-mismatch staging left output for " + b)
        finally:
            sb2.cleanup()
    finally:
        sb.cleanup()


# ---------------------------------------------------------------------------
# Finding: condition metadata for DESeq2/DEXSeq/xPore
# ---------------------------------------------------------------------------
def test_condition_metadata():
    sb = Sandbox(samples=["barcode01", "barcode02", "barcode03", "barcode04"],
                 overrides={"input": "test/fixtures/samplesheet_two_conditions.csv"})
    try:
        proc = run_shell_cmd([
            sys.executable, "scripts/check_samplesheet.py",
            "test/fixtures/samplesheet_two_conditions.csv", "not_changed",
            os.path.join(sb.root, "valid.csv"),
        ], sb.root)
        check(proc.returncode == 0, "two-condition samplesheet validation failed: %s"
              % proc.stderr)
        valid = os.path.join(sb.root, "valid.csv")
        cond_tsv = os.path.join(sb.root, "conditions.tsv")
        proc = run_shell_cmd(
            ["bash", "scripts/sample_conditions.sh", valid, cond_tsv], sb.root)
        check(proc.returncode == 0, "sample_conditions.sh failed: %s" % proc.stderr)
        rows = {}
        with open(cond_tsv) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rows[row["barcode"]] = (row["condition"], row["replicate"])
        expected = {
            "barcode01": ("control", "1"),
            "barcode02": ("control", "2"),
            "barcode03": ("treated", "1"),
            "barcode04": ("treated", "2"),
        }
        check(rows == expected, "condition map mismatch: %r != %r" % (rows, expected))
        # Old upstream regex on barcode IDs yields barcode-only groups.
        old_conditions = dict(
            (b, re.sub(r"^([^-]+)_.*", r"\1", b)) for b in rows
        )
        check(len(set(old_conditions.values())) == len(rows) and
              old_conditions != dict((b, v[0]) for b, v in rows.items()),
              "old barcode regex unexpectedly matched the condition map")
        # Duplicate barcode and missing/bad rows fail closed.
        dup = os.path.join(sb.root, "dup.csv")
        open(dup, "w").write(
            "sample_id\tbarcode\tcondition\treplicate\n"
            "control_R1\tbarcode01\tcontrol\t1\n"
            "treated_R1\tbarcode01\ttreated\t1\n"
        )
        dup_out = os.path.join(sb.root, "dup.tsv")
        proc = run_shell_cmd(["bash", "scripts/sample_conditions.sh", dup, dup_out], sb.root)
        check(proc.returncode != 0 and not os.path.exists(dup_out),
              "duplicate barcode samplesheet was accepted")
        bad = os.path.join(sb.root, "bad.csv")
        open(bad, "w").write("sample\tbarcode\nno_suffix\tbarcode01\n")
        bad_out = os.path.join(sb.root, "bad.tsv")
        proc = run_shell_cmd(["bash", "scripts/sample_conditions.sh", bad, bad_out], sb.root)
        check(proc.returncode != 0 and not os.path.exists(bad_out),
              "malformed validated samplesheet was accepted")

        # Mutation: map condition to barcode in a temp copy -> invariant fails.
        mut = os.path.join(sb.root, "mut_conditions.sh")
        text = read(os.path.join(sb.root, "scripts/sample_conditions.sh"))
        text = text.replace("cond = s\n    sub(/_R[0-9]+$/, \"\", cond)",
                            "cond = b")
        open(mut, "w").write(text)
        mut_tsv = os.path.join(sb.root, "mut_conditions.tsv")
        proc = run_shell_cmd(["bash", mut, valid, mut_tsv], sb.root)
        check(proc.returncode == 0, "condition mutation script failed unexpectedly")
        with open(mut_tsv) as handle:
            mut_rows = dict((r["barcode"], r["condition"])
                            for r in csv.DictReader(handle, delimiter="\t"))
        check(all(mut_rows[b] == b for b in mut_rows),
              "condition mutation did not reproduce barcode grouping")
        check(mut_rows != dict((b, v[0]) for b, v in rows.items()),
              "condition mutation was not distinguishable from fixed map")

        # Optional use of real base R (present on the dev host; skipped in
        # CI images without R). The Python/shell tests above always run.
        rscript = shutil.which("Rscript")
        if rscript:
            r_probe = os.path.join(sb.root, "probe.R")
            open(r_probe, "w").write(
                'source("scripts/sample_conditions.R")\n'
                'm <- map_sample_conditions(c("barcode01","barcode02","barcode03","barcode04"), "%s")\n'
                'stopifnot(identical(m$condition, c("control","control","treated","treated")))\n'
                'old <- sub("(^[^-]+)_.*", "\\\\1", c("barcode01","barcode02","barcode03","barcode04"))\n'
                'stopifnot(!identical(old, m$condition))\n'
                'cat("R condition mapping OK\\n")\n' % cond_tsv
            )
            p = run_shell_cmd([rscript, r_probe], sb.root)
            check(p.returncode == 0, "R condition helper probe failed: %s" % p.stderr)
            r_mut = os.path.join(sb.root, "mut_conditions.R")
            rtext = read(os.path.join(sb.root, "scripts/sample_conditions.R"))
            rtext = rtext.replace(
                '    condition <- map$condition[idx]',
                '    condition <- sample_ids')
            open(r_mut, "w").write(rtext)
            r_bad = os.path.join(sb.root, "bad.R")
            open(r_bad, "w").write(
                'source("%s")\n'
                'm <- map_sample_conditions(c("barcode01","barcode02","barcode03","barcode04"), "%s")\n'
                'stopifnot(identical(m$condition, c("control","control","treated","treated")))\n'
                % (r_mut, cond_tsv)
            )
            p = run_shell_cmd([rscript, r_bad], sb.root)
            check(p.returncode != 0,
                  "R mutation using barcode conditions was not caught")
        else:
            print("SKIP R helper probe (Rscript unavailable)")
    finally:
        sb.cleanup()

    # Rule-shell integration: all four DE rules pass the condition map to
    # Rscript and the real shell + stub contract rejects the old two-arg call.
    for rule, count_rel, seen_name in (
        ("deseq2", "results/bambu/counts_gene.txt", "deseq2.conditions.seen"),
        ("dexseq", "results/bambu/counts_transcript.txt", "dexseq.conditions.seen"),
    ):
        sb = Sandbox(samples=["barcode01", "barcode02", "barcode03", "barcode04"],
                     overrides={
                         "input": "test/fixtures/samplesheet_two_conditions.csv",
                         "protocol": "cDNA", "skip_fusion_analysis": True,
                         "quantification_method": "bambu",
                     })
        try:
            sb.run_rule("samplesheet_check")
            counts = os.path.join(sb.root, count_rel)
            os.makedirs(os.path.dirname(counts), exist_ok=True)
            open(counts, "w").write("id\tbarcode01\tbarcode02\tbarcode03\tbarcode04\nG1\t1\t2\t3\t4\n")
            sb.reset_log()
            sb.run_rule(rule, env_extra={"STUB_REQUIRE_CONDITIONS": "1"})
            calls = [c for c in find_calls(sb, "Rscript")
                     if c["argv"] and c["argv"][0].endswith("run_%s.r" % rule)]
            check(len(calls) == 1, "%s did not call its Rscript once" % rule)
            check(len(calls[0]["argv"]) >= 4,
                  "%s Rscript call missing condition map argument: %r"
                  % (rule, calls[0]["argv"]))
            seen_path = os.path.join(sb.root, seen_name)
            check(os.path.isfile(seen_path), "%s did not consume condition map" % rule)
            seen = read(seen_path) if os.path.isfile(seen_path) else ""
            check("control" in seen and "treated" in seen,
                  "%s condition map lacks conditions: %r" % (rule, seen))
        finally:
            sb.cleanup()

    # Mutation: old two-arg Rscript call must fail the condition requirement.
    sb = Sandbox(samples=["barcode01", "barcode02"],
                 overrides={
                     "input": "test/fixtures/samplesheet_two_conditions.csv",
                     "protocol": "cDNA", "skip_fusion_analysis": True,
                 })
    try:
        sb.run_rule("samplesheet_check")
        counts = os.path.join(sb.root, "results/bambu/counts_gene.txt")
        os.makedirs(os.path.dirname(counts), exist_ok=True)
        open(counts, "w").write("gene\tbarcode01\tbarcode02\nG1\t1\t2\n")
        wf = os.path.join(sb.root, "main.oxoflow")
        text = read(wf)
        text = text.replace(
            'Rscript scripts/run_deseq2.r bambu "{input[0]}" "$scratch/conditions.tsv"',
            'Rscript scripts/run_deseq2.r bambu "{input[0]}"')
        open(wf, "w").write(text)
        sb.run_rule("deseq2", env_extra={"STUB_REQUIRE_CONDITIONS": "1"}, expect_rc=4)
    finally:
        sb.cleanup()

    # xPore create_yml.py executed directly + rule-shell integration.
    cond_tsv = os.path.join(tempfile.mkdtemp(prefix="ns-cond-"), "conditions.tsv")
    os.makedirs(os.path.dirname(cond_tsv), exist_ok=True)
    open(cond_tsv, "w").write(
        "sample_id\tbarcode\tcondition\treplicate\n"
        "control_R1\tbarcode01\tcontrol\t1\n"
        "control_R2\tbarcode02\tcontrol\t2\n"
        "treated_R1\tbarcode03\ttreated\t1\n"
        "treated_R2\tbarcode04\ttreated\t2\n"
    )
    yml = os.path.join(os.path.dirname(cond_tsv), "diffmod.yml")
    proc = run_shell_cmd([
        sys.executable, "scripts/create_yml.py", "--conditions", cond_tsv, yml,
        "d/control_A,barcode01", "d/control_B,barcode02",
        "d/treated_A,barcode03", "d/treated_B,barcode04",
    ], ROOT)
    check(proc.returncode == 0, "create_yml.py failed: %s" % proc.stderr)
    text = read(yml) if os.path.isfile(yml) else ""
    check("control:" in text and "treated:" in text and "barcode01:" not in text,
          "create_yml.py did not use condition groups: %r" % text)
    check("rep1: d/control_A" in text and "rep2: d/control_B" in text,
          "create_yml.py replicate mapping wrong: %r" % text)
    # A one-condition map is rejected: no differential contrast exists.
    one_tsv = os.path.join(os.path.dirname(cond_tsv), "one_condition.tsv")
    open(one_tsv, "w").write(
        "sample_id\tbarcode\tcondition\treplicate\n"
        "control_R1\tbarcode01\tcontrol\t1\n"
    )
    one_out = os.path.join(os.path.dirname(cond_tsv), "one.yml")
    proc = run_shell_cmd([
        sys.executable, "scripts/create_yml.py", "--conditions", one_tsv,
        one_out, "d/control_A,barcode01",
    ], ROOT)
    check(proc.returncode != 0, "create_yml.py accepted a single-condition map")

    # Mutation: old basename grouping produces barcode-only condition keys.
    mut_yml = os.path.join(os.path.dirname(cond_tsv), "mut_create_yml.py")
    code = read(os.path.join(ROOT, "scripts/create_yml.py"))
    code = code.replace("condition = conditions[barcode]", "condition = barcode")
    open(mut_yml, "w").write(code)
    mut_out = os.path.join(os.path.dirname(cond_tsv), "mut.yml")
    proc = run_shell_cmd([
        sys.executable, mut_yml, "--conditions", cond_tsv, mut_out,
        "d/control_A,barcode01", "d/control_B,barcode02",
    ], ROOT)
    check(proc.returncode == 0, "create_yml mutation failed unexpectedly")
    mut_text = read(mut_out) if os.path.isfile(mut_out) else ""
    check("barcode01:" in mut_text and "control:" not in mut_text,
          "create_yml mutation did not reproduce barcode-only grouping")
    shutil.rmtree(os.path.dirname(cond_tsv), ignore_errors=True)

    # xPore rule shell with two-condition fixture and 4 dataprep dirs.
    sb = Sandbox(samples=["barcode01", "barcode02", "barcode03", "barcode04"],
                 overrides={
                     "input": "test/fixtures/samplesheet_two_conditions.csv",
                     "protocol": "directRNA", "nanopolish_fast5": "fast5",
                     "skip_quantification": True, "skip_fusion_analysis": True,
                     "gtf": "test/fixtures/rna/mini_annotation.gtf",
                     "gtf_base": "mini_annotation",
                 })
    try:
        os.makedirs(os.path.join(sb.root, "fast5"), exist_ok=True)
        open(os.path.join(sb.root, "fast5", "read.fast5"), "wb").write(b"fast5")
        sb.run_rule("samplesheet_check")
        for b in ("barcode01", "barcode02", "barcode03", "barcode04"):
            d = os.path.join(sb.root, "results/rna_modifications/xpore/dataprep", b)
            os.makedirs(d, exist_ok=True)
            open(os.path.join(d, "dataprep.json"), "w").write('{"ok":true}\n')
        sb.run_rule("xpore_diffmod")
        seen = read(os.path.join(sb.root, "diffmod_config.seen"))
        check("control:" in seen and "treated:" in seen,
              "xpore rule shell did not map conditions: %r" % seen)
        check("barcode01:" not in seen and "barcode02:" not in seen,
              "xpore rule shell kept barcode conditions: %r" % seen)
    finally:
        sb.cleanup()


# ---------------------------------------------------------------------------
# Finding: minimap2_index ordering to gtf2bed
# ---------------------------------------------------------------------------
def test_minimap2_gtf_dependency():
    sb = Sandbox(overrides={
        "protocol": "cDNA", "gtf": "test/fixtures/rna/mini_annotation.gtf",
        "gtf_base": "mini_annotation", "skip_fusion_analysis": True,
        "skip_quantification": True,
    })
    try:
        dbg = debug_text(sb, "minimap2_index")
        deps = re.search(r"^  Dependencies: (.*)$", dbg, re.M)
        check(deps is not None and "gtf2bed" in deps.group(1),
              "minimap2_index lacks gtf2bed dependency: %r"
              % (deps.group(1) if deps else None))
        # Mutation: drop depends_on from a scratch copy -> dependency disappears.
        wf = os.path.join(sb.root, "main.oxoflow")
        text = read(wf)
        mut = text.replace('depends_on = ["gtf2bed"]\noutput = ["{config.out_dir}/minimap2/{config.reference_name}.mmi"]',
                           'output = ["{config.out_dir}/minimap2/{config.reference_name}.mmi"]')
        check(mut != text, "minimap2_index depends_on anchor missing")
        mwf = os.path.join(sb.root, "mut.oxoflow")
        open(mwf, "w").write(mut)
        proc = subprocess.run(
            [sb.oxo, "debug", mwf, "--rule", "minimap2_index"], cwd=sb.root,
            env=sb.env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        mdeps = re.search(r"^  Dependencies: (.*)$", proc.stderr, re.M)
        check(proc.returncode == 0 and mdeps is not None and
              "gtf2bed" not in mdeps.group(1),
              "mutation removing gtf2bed dependency was not detected")
    finally:
        sb.cleanup()

    # Executed ordering: target minimap2_index through the real engine with
    # stubs + fake conda; the cDNA index must see the gtf2bed BED already.
    sb = Sandbox(overrides={
        "protocol": "cDNA", "gtf": "test/fixtures/rna/mini_annotation.gtf",
        "gtf_base": "mini_annotation", "skip_fusion_analysis": True,
        "skip_quantification": True,
    })
    try:
        envs_dst = os.path.join(sb.root, "envs")
        if not os.path.exists(envs_dst):
            os.symlink(os.path.join(ROOT, "envs"), envs_dst)
        fake_conda = os.path.join(sb.stubs, "conda")
        open(fake_conda, "w").write(
            "#!/usr/bin/env bash\n"
            "printf '%s\\n' \"$*\" >> \"$(dirname \"$0\")/../fakeconda.log\"\n"
            "if [ \"$1\" = \"run\" ]; then\n"
            "  shift\n"
            "  while [ \"$#\" -gt 0 ]; do\n"
            "    case \"$1\" in\n"
            "      --no-capture-output|--live-stream) shift ;;\n"
            "      -n|--name|-p|--prefix) shift 2 ;;\n"
            "      --) shift; break ;;\n"
            "      *) break ;;\n"
            "    esac\n"
            "  done\n"
            "  exec \"$@\"\n"
            "fi\n"
            "case \"$*\" in\n"
            "  --version) echo 'conda 24.1.0' ;;\n"
            "  *'info --base'*) echo /tmp/oxo-fake-conda-base ;;\n"
            "  *'info --json'*) echo '{\"root_prefix\":\"/tmp/oxo-fake-conda-base\"}' ;;\n"
            "  *'env list'*) echo '{\"envs\":[\"/tmp/oxo-fake-conda-base\"]}' ;;\n"
            "esac\nexit 0\n"
        )
        os.chmod(fake_conda, 0o755)
        env = sb.env.copy()
        for key in ("CONDA_EXE", "CONDA_PREFIX", "CONDA_DEFAULT_ENV",
                    "CONDA_SHLVL", "MAMBA_EXE", "CONDA_PYTHON_EXE"):
            env.pop(key, None)
        proc = subprocess.run(
            [sb.oxo, "run", os.path.join(sb.root, "main.oxoflow"),
             "--target", "minimap2_index", "--skip-env-setup", "--no-ai-recover",
             "-j", "2"],
            cwd=sb.root, env=env, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, universal_newlines=True, timeout=180,
        )
        check(proc.returncode == 0, "targeted engine run failed: %s" % proc.stdout[-4000:])
        # Stub minimap2 index rejects --junc-bed when the BED is absent, so a
        # successful targeted run proves gtf2bed ran first.
        bed = os.path.join(sb.root, "results/genome/mini_annotation.bed")
        check(os.path.getsize(bed) > 0 if os.path.isfile(bed) else False,
              "targeted engine run did not produce the annotated BED first")
        mmi = os.path.join(sb.root, "results/minimap2/genome.fa.mmi")
        check(os.path.isfile(mmi) and os.path.getsize(mmi) > 0,
              "targeted engine run did not produce minimap2 index")
        check("minimap2_index" in proc.stdout and "gtf2bed" in proc.stdout,
              "targeted engine run did not schedule gtf2bed and minimap2_index")
    finally:
        sb.cleanup()


# ---------------------------------------------------------------------------
# Finding: MultiQC skip flags + annotated-transcript RNA fixture
# ---------------------------------------------------------------------------
def test_multiqc_skip_flags():
    for label, overrides, present in (
        ("both-skipped", {"skip_qc": True, "skip_alignment": True}, []),
        ("qc-only", {"skip_alignment": True}, ["fastqc"]),
        ("alignment-only", {"skip_qc": True}, ["samtools"]),
    ):
        sb = Sandbox(overrides=overrides)
        try:
            sb.run_rule("dumpsoftwareversions")
            if "fastqc" in present:
                for b in ("barcode01", "barcode02"):
                    gz_write(os.path.join(sb.root, "results/fastqc/%s_fastqc.html" % b),
                             "<html>fastqc</html>\n")
                    open(os.path.join(sb.root, "results/fastqc/%s_fastqc.zip" % b), "wb").write(b"PK")
            if "samtools" in present:
                for b in ("barcode01", "barcode02"):
                    for suffix in (".stats", ".flagstat", ".idxstats"):
                        p = os.path.join(sb.root, "results/minimap2/samtools_stats/%s%s" % (b, suffix))
                        os.makedirs(os.path.dirname(p), exist_ok=True)
                        open(p, "w").write("60\n")
            sb.reset_log()
            sb.run_rule("multiqc")
            outdir = os.path.join(sb.root, "results/multiqc/minimap2")
            check(os.path.isfile(os.path.join(outdir, "multiqc_report.html")),
                  "multiqc report missing for " + label)
            links = []
            for name in os.listdir(outdir):
                p = os.path.join(outdir, name)
                if os.path.islink(p):
                    links.append((name, os.path.exists(p)))
            check(links, "multiqc did not link any report inputs for " + label)
            check(all(ok for _, ok in links),
                  "multiqc left dangling symlinks for %s: %r" % (label, links))
            names = [n for n, _ in links]
            samtools_names = [n for n in names
                              if n.endswith((".stats", ".flagstat", ".idxstats"))]
            if "fastqc" not in present:
                check(not any("fastqc" in n for n in names),
                      "multiqc linked absent fastqc inputs for " + label)
            if "samtools" not in present:
                check(not samtools_names,
                      "multiqc linked absent samtools inputs for " + label)
            if "fastqc" in present:
                check(any("fastqc" in n for n in names),
                      "multiqc missed present fastqc inputs for " + label)
            if "samtools" in present:
                check(samtools_names,
                      "multiqc missed present samtools inputs for " + label)
        finally:
            sb.cleanup()

    # Mutation: removing the exists guard creates dangling links.
    sb = Sandbox(overrides={"skip_qc": True, "skip_alignment": True})
    try:
        sb.run_rule("dumpsoftwareversions")
        wf = os.path.join(sb.root, "main.oxoflow")
        text = read(wf)
        mut = text.replace(
            "    if [ ! -e \"$f\" ]; then\n        continue\n    fi\n",
            "")
        check(mut != text, "multiqc missing-input guard anchor missing")
        open(wf, "w").write(mut)
        sb.run_rule("multiqc")
        outdir = os.path.join(sb.root, "results/multiqc/minimap2")
        dangling = [n for n in os.listdir(outdir)
                    if os.path.islink(os.path.join(outdir, n)) and
                    not os.path.exists(os.path.join(outdir, n))]
        check(dangling, "mutation removing multiqc guard did not create dangling links")
    finally:
        sb.cleanup()


def test_rna_annotated_fixture_execution():
    samples = ["barcode01", "barcode02", "barcode03", "barcode04"]
    common = {
        "protocol": "cDNA",
        "reference": "test/fixtures/rna/mini_genome.fa",
        "reference_name": "mini_genome.fa",
        "gtf": "test/fixtures/rna/mini_annotation.gtf",
        "gtf_base": "mini_annotation",
        "input": "test/fixtures/samplesheet_two_conditions.csv",
        "skip_fusion_analysis": True,
        "skip_qc": True,
    }
    sb = Sandbox(samples=samples, overrides=common)
    try:
        sb.env["STUB_QCAT_BARCODES"] = ",".join(samples)
        sb.run_rule("samplesheet_check")
        sb.run_rule("qcat")
        sb.run_rule("fastq_stage")
        sb.run_rule("samtools_faidx")
        sb.run_rule("get_chrom_sizes")
        sb.run_rule("gtf2bed")
        bed = read(os.path.join(sb.root, "results/genome/mini_annotation.bed"))
        check(bed.strip(), "gtf2bed produced no annotation BED from RNA fixture")
        sb.run_rule("minimap2_index")
        idx_calls = [c for c in find_calls(sb, "minimap2") if "-d" in c["argv"]]
        check(idx_calls and "--junc-bed" in idx_calls[0]["argv"],
              "RNA minimap2 index did not use annotated BED")
        sb.run_rule("minimap2_align")
        sb.run_rule("samtools_view")
        sb.run_rule("samtools_sort")
        sb.run_rule("samtools_index")
        sb.run_rule("bambu")
        counts = read(os.path.join(sb.root, "results/bambu/counts_gene.txt"))
        for b in samples:
            check(b in counts, "bambu stub counts missing sample " + b)
        sb.run_rule("deseq2", env_extra={"STUB_REQUIRE_CONDITIONS": "1"})
        seen = read(os.path.join(sb.root, "deseq2.conditions.seen"))
        check("control" in seen and "treated" in seen,
              "annotated RNA fixture DESeq2 condition map missing groups: %r" % seen)
        sb.run_rule("dexseq", env_extra={"STUB_REQUIRE_CONDITIONS": "1"})
        seen = read(os.path.join(sb.root, "dexseq.conditions.seen"))
        check("control" in seen and "treated" in seen,
              "annotated RNA fixture DEXSeq condition map missing groups: %r" % seen)
    finally:
        sb.cleanup()

    # directRNA modification branch on the same annotated-transcript fixture.
    sb = Sandbox(samples=samples, overrides={
        "protocol": "directRNA",
        "reference": "test/fixtures/rna/mini_genome.fa",
        "reference_name": "mini_genome.fa",
        "gtf": "test/fixtures/rna/mini_annotation.gtf",
        "gtf_base": "mini_annotation",
        "input": "test/fixtures/samplesheet_two_conditions.csv",
        "nanopolish_fast5": "fast5",
        "skip_quantification": True, "skip_fusion_analysis": True,
        "skip_qc": True,
    })
    try:
        sb.env["STUB_QCAT_BARCODES"] = ",".join(samples)
        os.makedirs(os.path.join(sb.root, "fast5"), exist_ok=True)
        open(os.path.join(sb.root, "fast5", "read.fast5"), "wb").write(b"fast5")
        sb.run_rule("samplesheet_check")
        sb.run_rule("qcat")
        sb.run_rule("fastq_stage")
        sb.run_rule("samtools_faidx")
        sb.run_rule("get_chrom_sizes")
        sb.run_rule("gtf2bed")
        sb.run_rule("minimap2_index")
        sb.run_rule("minimap2_align")
        sb.run_rule("samtools_view")
        sb.run_rule("samtools_sort")
        sb.run_rule("samtools_index")
        sb.run_rule("nanopolish_index_eventalign")
        sb.run_rule("xpore_dataprep")
        sb.run_rule("xpore_diffmod")
        seen = read(os.path.join(sb.root, "diffmod_config.seen"))
        check("control:" in seen and "treated:" in seen,
              "annotated directRNA xPore config lacks condition groups: %r" % seen)
    finally:
        sb.cleanup()


def main():
    tests = [
        test_skip_demultiplexing_plan,
        test_skip_demultiplexing_execution,
        test_configurable_barcodes,
        test_condition_metadata,
        test_minimap2_gtf_dependency,
        test_multiqc_skip_flags,
        test_rna_annotated_fixture_execution,
    ]
    for fn in tests:
        print("==> " + fn.__name__)
        try:
            fn()
        except Exception as exc:
            FAILURES.append("%s raised: %r" % (fn.__name__, exc))
            raise
    if FAILURES:
        print("G2 audit tests FAILED (%d):" % len(FAILURES))
        for failure in FAILURES:
            print("  - " + failure)
        sys.exit(1)
    print("G2 audit tests PASS")


if __name__ == "__main__":
    main()
