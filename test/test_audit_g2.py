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
from r_stubs import (  # noqa: E402
    install_stub_library, r_binaries, run_r_script,
)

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


def featurecounts_counts_text(kind, samples):
    """Real subread featureCounts multi-sample output with BAM argv headers."""
    annotation = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
    bam_headers = ["results/minimap2/%s.sorted.bam" % b for b in samples]
    lines = ["# Program:featureCounts v2.0.6; Command:featureCounts test"]
    if kind == "transcript":
        header = annotation + ["gene_id"] + bam_headers
        rows = [
            ("T1", "chr1", "1", "100", "+", "100", "G1"),
            ("T2", "chr1", "101", "150", "+", "50", "G1"),
            ("T3", "chr1", "200", "300", "+", "100", "G2"),
        ]
    else:
        header = annotation + bam_headers
        rows = [
            ("G1", "chr1", "1", "100", "+", "100"),
            ("G2", "chr1", "200", "300", "+", "100"),
        ]
    lines.append("\t".join(header))
    for r_i, row in enumerate(rows):
        counts = [str(10 + r_i + 2 * j) for j in range(len(samples))]
        lines.append("\t".join(list(row) + counts))
    return "\n".join(lines) + "\n"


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
            # The planner refuses the broken graph because the fixed qcat
            # outputs only cover barcode01/02 while the fixture has four.
            diag = proc.stderr + proc.stdout
            check("barcode03" in diag and "no rule produces it" in diag,
                  "skip-demux mutation failed without the expected missing-"
                  "producer diagnosis: %r" % diag[-1000:])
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

        # Empty validated samplesheet fails closed but still clears stale output.
        open(os.path.join(sb.root, "results/pipeline_info/samplesheet.valid.csv"),
             "w").write("")
        gz_write(out1, "@stale\nAAAA\n+\nIIII\n")
        sb.run_rule("fastq_stage", expect_rc=1)
        check(not os.path.exists(out1),
              "empty samplesheet guard left stale staged output")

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

        # Valid gzip whose first line is "@" but is not a 4-line FASTQ
        # (missing "+" separator) fails closed.
        badfq = os.path.join(sb.root, "in", "not_fastq.fastq.gz")
        gz_write(badfq, "@header\nACGT\nnot-a-plus\nIIII\n")
        make_validated_sheet(sb.root, [
            ("sample", "1", "01", "in/not_fastq.fastq.gz", "test/fixtures/refs/genome.fa", ""),
            ("sample", "2", "02", "in/not_fastq.fastq.gz", "test/fixtures/refs/genome.fa", ""),
        ])
        sb.run_rule("samplesheet_check")
        sb.run_rule("fastq_stage", expect_rc=1)
        check(not os.path.exists(out1) and not os.path.exists(out2),
              "non-FASTQ @-prefixed input left stale staged output")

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
    samples4 = ["barcode01", "barcode02", "barcode03", "barcode04"]
    for rule, r_script, quant, count_rel, seen_name in (
        ("deseq2", "run_deseq2.r", "bambu",
         "results/bambu/counts_gene.txt", "deseq2.conditions.seen"),
        ("dexseq", "run_dexseq.r", "bambu",
         "results/bambu/counts_transcript.txt", "dexseq.conditions.seen"),
        ("deseq2_featurecounts", "run_deseq2.r", "stringtie2",
         "results/stringtie2/featureCounts/counts_gene.txt",
         "deseq2.conditions.seen"),
        ("dexseq_featurecounts", "run_dexseq.r", "stringtie2",
         "results/stringtie2/featureCounts/counts_transcript.txt",
         "dexseq.conditions.seen"),
    ):
        sb = Sandbox(samples=samples4,
                     overrides={
                         "input": "test/fixtures/samplesheet_two_conditions.csv",
                         "protocol": "cDNA", "skip_fusion_analysis": True,
                         "quantification_method": quant,
                     })
        try:
            sb.run_rule("samplesheet_check")
            counts = os.path.join(sb.root, count_rel)
            os.makedirs(os.path.dirname(counts), exist_ok=True)
            if quant == "stringtie2":
                kind = "transcript" if "transcript" in count_rel else "gene"
                open(counts, "w").write(featurecounts_counts_text(kind, samples4))
            else:
                open(counts, "w").write(
                    "id\tbarcode01\tbarcode02\tbarcode03\tbarcode04\nG1\t1\t2\t3\t4\n")
            sb.reset_log()
            sb.run_rule(rule, env_extra={"STUB_REQUIRE_CONDITIONS": "1"})
            calls = [c for c in find_calls(sb, "Rscript")
                     if c["argv"] and c["argv"][0].endswith(r_script)]
            check(len(calls) == 1, "%s did not call %s once" % (rule, r_script))
            check(len(calls[0]["argv"]) >= 4,
                  "%s Rscript call missing condition map argument: %r"
                  % (rule, calls[0]["argv"]))
            check(calls[0]["argv"][1] == quant,
                  "%s Rscript method mismatch: %r" % (rule, calls[0]["argv"]))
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


# ---------------------------------------------------------------------------
# Finding: featureCounts DE rules on real multi-sample path headers
# ---------------------------------------------------------------------------
def test_featurecounts_de_headers():
    samples = ["barcode01", "barcode02", "barcode03", "barcode04"]
    expected_conditions = [
        "barcode01=control", "barcode02=control",
        "barcode03=treated", "barcode04=treated",
    ]
    sb = Sandbox(samples=samples, overrides={
        "protocol": "cDNA",
        "reference": "test/fixtures/rna/mini_genome.fa",
        "reference_name": "mini_genome.fa",
        "gtf": "test/fixtures/rna/mini_annotation.gtf",
        "gtf_base": "mini_annotation",
        "input": "test/fixtures/samplesheet_two_conditions.csv",
        "skip_fusion_analysis": True,
        "skip_qc": True,
        "quantification_method": "stringtie2",
    })
    try:
        sb.env["STUB_QCAT_BARCODES"] = ",".join(samples)
        sb.run_rule("samplesheet_check")
        for rule in ("qcat", "fastq_stage", "samtools_faidx", "get_chrom_sizes",
                     "gtf2bed", "minimap2_index", "minimap2_align",
                     "samtools_view", "samtools_sort", "samtools_index",
                     "stringtie2", "stringtie_merge"):
            sb.run_rule(rule)
        sb.reset_log()
        sb.run_rule("subread_featurecounts")

        fc = find_calls(sb, "featureCounts")
        check(len(fc) == 2, "expected 2 featureCounts calls, got %d" % len(fc))
        bam_args = ["results/minimap2/%s.sorted.bam" % b for b in samples]
        gene_counts = os.path.join(
            sb.root, "results/stringtie2/featureCounts/counts_gene.txt")
        tx_counts = os.path.join(
            sb.root, "results/stringtie2/featureCounts/counts_transcript.txt")
        gene_header = read(gene_counts).splitlines()[1].split("\t")
        tx_header = read(tx_counts).splitlines()[1].split("\t")
        check(all(a in fc[0]["argv"] for a in bam_args),
              "featureCounts BAM argv unexpected: %r" % fc[0]["argv"])
        check(gene_header[-len(samples):] == bam_args,
              "featureCounts gene stub header not from BAM argv: %r" % gene_header)
        check(tx_header[-len(samples):] == bam_args,
              "featureCounts transcript stub header not from BAM argv: %r" % tx_header)
        check("gene_id" in tx_header,
              "featureCounts transcript stub missing gene_id extra attribute")

        cond_tsv = os.path.join(sb.root, "conditions.tsv")
        proc = run_shell_cmd([
            "bash", "scripts/sample_conditions.sh",
            os.path.join(sb.root, "results/pipeline_info/samplesheet.valid.csv"),
            cond_tsv,
        ], sb.root)
        check(proc.returncode == 0, "sample_conditions.sh failed: %s" % proc.stderr)

        # Workflow rules both execute with the real featureCounts header in
        # place and pass the condition map to Rscript.
        for rule, r_script, counts_rel, seen_name in (
            ("deseq2_featurecounts", "run_deseq2.r",
             "results/stringtie2/featureCounts/counts_gene.txt",
             "deseq2.conditions.seen"),
            ("dexseq_featurecounts", "run_dexseq.r",
             "results/stringtie2/featureCounts/counts_transcript.txt",
             "dexseq.conditions.seen"),
        ):
            sb.reset_log()
            sb.run_rule(rule, env_extra={"STUB_REQUIRE_CONDITIONS": "1"})
            calls = [c for c in find_calls(sb, "Rscript")
                     if c["argv"] and c["argv"][0].endswith(r_script)]
            check(len(calls) == 1, "%s did not call %s once" % (rule, r_script))
            check(calls and calls[0]["argv"][1] == "stringtie2",
                  "%s Rscript method mismatch: %r"
                  % (rule, calls[0]["argv"] if calls else None))
            check(calls and calls[0]["argv"][2] == counts_rel,
                  "%s Rscript counts path mismatch: %r"
                  % (rule, calls[0]["argv"] if calls else None))
            seen_path = os.path.join(sb.root, seen_name)
            seen = read(seen_path) if os.path.isfile(seen_path) else ""
            check("control" in seen and "treated" in seen,
                  "%s condition map lacks conditions: %r" % (rule, seen))

        rscript, _ = r_binaries()
        if not rscript:
            print("SKIP R featureCounts header integration (Rscript unavailable)")
            return
        rtmp = tempfile.mkdtemp(prefix="ns-fc-r-")
        try:
            lib = os.path.join(rtmp, "lib")
            install_stub_library(lib)
            base_env = {"STUB_R_EXPECTED_SAMPLES": ",".join(samples)}

            # Execute the real R scripts on the actual stub-written
            # featureCounts files (path headers, 4 samples, 2 conditions).
            run_deseq = os.path.join(rtmp, "run_deseq")
            os.makedirs(run_deseq)
            seen_deseq = os.path.join(run_deseq, "conditions.seen")
            env_deseq = dict(base_env, STUB_R_CONDITIONS_SEEN=seen_deseq)
            p = run_r_script(
                os.path.join(ROOT, "scripts", "run_deseq2.r"),
                ["stringtie2", gene_counts, cond_tsv],
                run_deseq, lib, env_extra=env_deseq,
            )
            check(p.returncode == 0,
                  "run_deseq2.r failed on real featureCounts headers: %s"
                  % p.stderr[-1500:])
            out = os.path.join(run_deseq, "deseq2.results.txt")
            check(os.path.isfile(out) and "log2FoldChange" in read(out),
                  "run_deseq2.r produced no DESeq2 results")
            seen_text = read(seen_deseq) if os.path.isfile(seen_deseq) else ""
            check(seen_text.splitlines() == expected_conditions,
                  "run_deseq2.r condition mapping wrong: %r" % seen_text)

            run_dex = os.path.join(rtmp, "run_dex")
            os.makedirs(run_dex)
            seen_dex = os.path.join(run_dex, "conditions.seen")
            env_dex = dict(base_env, STUB_R_CONDITIONS_SEEN=seen_dex)
            p = run_r_script(
                os.path.join(ROOT, "scripts", "run_dexseq.r"),
                ["stringtie2", tx_counts, cond_tsv],
                run_dex, lib, env_extra=env_dex,
            )
            check(p.returncode == 0,
                  "run_dexseq.r failed on real featureCounts headers: %s"
                  % p.stderr[-1500:])
            out = os.path.join(run_dex, "dexseq.results.txt")
            check(os.path.isfile(out) and "log2fold_treated_control" in read(out),
                  "run_dexseq.r produced no DEXSeq results")
            seen_text = read(seen_dex) if os.path.isfile(seen_dex) else ""
            check(seen_text.splitlines() == expected_conditions,
                  "run_dexseq.r condition mapping wrong: %r" % seen_text)

            # Direct normalization probe + exact reproduction of the old
            # split-on-dot parsing failure.
            probe = os.path.join(rtmp, "probe.R")
            open(probe, "w").write(
                'source("%s")\n'
                'source("%s")\n'
                'norm <- normalize_count_sample_names(c('
                '"results/minimap2/barcode01.sorted.bam", '
                '"/abs/dir/barcode02.bam", "barcode03.sorted", '
                '"barcode04", "sample.ctrl.sorted.bam"))\n'
                'stopifnot(identical(norm, c("barcode01", "barcode02", '
                '"barcode03", "barcode04", "sample.ctrl")))\n'
                'raw <- c("results/minimap2/barcode01.sorted.bam", '
                '"results/minimap2/barcode02.sorted.bam")\n'
                'old <- unlist(lapply(strsplit(make.names(raw), "\\\\."), '
                '"[[", 1))\n'
                'stopifnot(identical(old, c("results", "results")))\n'
                'msg <- tryCatch({ map_sample_conditions(old, "%s"); '
                '"NO ERROR" }, error = function(e) conditionMessage(e))\n'
                'stopifnot(grepl("No samplesheet condition row", msg))\n'
                'cat("old header parsing fails closed\\n")\n'
                % (os.path.join(ROOT, "scripts", "sample_conditions.R"),
                   os.path.join(ROOT, "scripts", "count_matrix.R"), cond_tsv)
            )
            p = run_shell_cmd([rscript, probe], rtmp)
            check(p.returncode == 0,
                  "R header normalization/old-parse probe failed: %s" % p.stderr)

            # Mutation: restore old split-on-dot header parsing in a scratch
            # copy of count_matrix.R -> both R scripts must fail.
            mut_scripts = os.path.join(rtmp, "mut_scripts")
            shutil.copytree(os.path.join(ROOT, "scripts"), mut_scripts)
            cm_path = os.path.join(mut_scripts, "count_matrix.R")
            cm_text = read(cm_path)
            old_block = (
                '    x <- sub("^.*/", "", x)\n'
                '    x <- sub("\\\\.(bam|cram|sam)$", "", x, ignore.case = TRUE)\n'
                '    x <- sub("\\\\.sorted$", "", x, ignore.case = TRUE)\n'
            )
            mut_block = (
                '    x <- make.names(x)\n'
                '    x <- unlist(lapply(strsplit(x, "\\\\."), "[[", 1))\n'
            )
            mutated = cm_text.replace(old_block, mut_block)
            check(mutated != cm_text,
                  "count_matrix.R normalization block anchor missing")
            open(cm_path, "w").write(mutated)
            mut_run = os.path.join(rtmp, "mut_run")
            os.makedirs(mut_run)
            p = run_r_script(
                os.path.join(mut_scripts, "run_deseq2.r"),
                ["stringtie2", gene_counts, cond_tsv],
                mut_run, lib, env_extra=env_deseq,
            )
            check(p.returncode != 0 and "results" in p.stderr,
                  "old deseq2 header parsing mutation was not caught: %s"
                  % p.stderr[-800:])
            p = run_r_script(
                os.path.join(mut_scripts, "run_dexseq.r"),
                ["stringtie2", tx_counts, cond_tsv],
                mut_run, lib, env_extra=env_dex,
            )
            check(p.returncode != 0 and "results" in p.stderr,
                  "old dexseq header parsing mutation was not caught: %s"
                  % p.stderr[-800:])

            # Bambu-style headers still parse (regression guard).
            bambu_gene = os.path.join(rtmp, "bambu_gene.txt")
            open(bambu_gene, "w").write(
                "GENEID\tbarcode01.sorted\tbarcode02.sorted\t"
                "barcode03.sorted\tbarcode04.sorted\n"
                "G1\t10\t12\t14\t16\nG2\t11\t13\t15\t17\n")
            bambu_tx = os.path.join(rtmp, "bambu_tx.txt")
            open(bambu_tx, "w").write(
                "TXNAME\tGENEID\tbarcode01.sorted\tbarcode02.sorted\t"
                "barcode03.sorted\tbarcode04.sorted\n"
                "T1\tG1\t10\t12\t14\t16\nT2\tG1\t11\t13\t15\t17\n"
                "T3\tG2\t12\t14\t16\t18\n")
            bdir = os.path.join(rtmp, "bambu_run")
            os.makedirs(bdir)
            p = run_r_script(
                os.path.join(ROOT, "scripts", "run_deseq2.r"),
                ["bambu", bambu_gene, cond_tsv],
                bdir, lib, env_extra=base_env,
            )
            check(p.returncode == 0,
                  "run_deseq2.r bambu regression: %s" % p.stderr[-800:])
            p = run_r_script(
                os.path.join(ROOT, "scripts", "run_dexseq.r"),
                ["bambu", bambu_tx, cond_tsv],
                bdir, lib, env_extra=base_env,
            )
            check(p.returncode == 0,
                  "run_dexseq.r bambu regression: %s" % p.stderr[-800:])
        finally:
            shutil.rmtree(rtmp, ignore_errors=True)
    finally:
        sb.cleanup()


# ---------------------------------------------------------------------------
# Finding: documented config gates (skip_qc vs MultiQC, fast5 gate scope,
# GTF requirements, samplesheet fasta/gtf columns are metadata only)
# ---------------------------------------------------------------------------
def test_documented_config_contracts():
    wf_text = read(os.path.join(ROOT, "main.oxoflow"))
    blocks = {}
    for block in re.split(r"(?m)^\[\[rules\]\]\s*$", wf_text)[1:]:
        m = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
        if m:
            blocks[m.group(1)] = block

    # skip_qc gates NanoPlot/FastQC only; MultiQC is gated by skip_multiqc.
    for rule in ("nanoplot", "fastqc"):
        when = re.search(r'(?m)^when\s*=\s*"([^"]+)"', blocks.get(rule, ""))
        check(when and "!config.skip_qc" in when.group(1),
              "%s must be gated by !config.skip_qc" % rule)
    mq_when = re.search(r'(?m)^when\s*=\s*"([^"]+)"', blocks.get("multiqc", ""))
    check(mq_when and mq_when.group(1) == "!config.skip_multiqc",
          "multiqc must be gated only by !config.skip_multiqc, got %r"
          % (mq_when.group(1) if mq_when else None))

    # MultiQC inputs must not include NanoPlot.
    mq_block = blocks.get("multiqc", "")
    check("nanoplot" not in mq_block.lower(),
          "multiqc rule must not declare NanoPlot inputs")

    # All five directRNA modification rules require nanopolish_fast5 != "".
    mod_rules = (
        "nanopolish_index_eventalign", "xpore_dataprep", "xpore_diffmod",
        "m6anet_dataprep", "m6anet_inference",
    )
    for rule in mod_rules:
        when = re.search(r"(?m)^when\s*=\s*'([^']+)'", blocks.get(rule, ""))
        cond = when.group(1) if when else ""
        check('config.protocol == "directRNA"' in cond
              and "!config.skip_modification_analysis" in cond
              and 'config.nanopolish_fast5 != ""' in cond,
              "%s must require directRNA, !skip_modification_analysis and "
              "nanopolish_fast5 != \"\": %r" % (rule, cond))

    # GTF is a declared input of the RNA quantification/xPore rules.
    for rule in ("bambu", "stringtie2", "xpore_dataprep"):
        check('"{config.gtf}"' in blocks.get(rule, ""),
              "%s must declare {config.gtf} as an input" % rule)

    # Executed plan checks for the doc claims.
    sb = Sandbox()
    try:
        data, status = dry_plan(sb, args=["--arg", "skip_qc=true"])
        check(status.get("nanoplot_cohort_barcode01") == "skip"
              and status.get("fastqc_cohort_barcode01") == "skip",
              "skip_qc should skip NanoPlot/FastQC")
        check(status.get("multiqc") == "run",
              "skip_qc alone must not skip MultiQC")
        data, status = dry_plan(sb, args=["--arg", "skip_multiqc=true"])
        check(status.get("multiqc") == "skip",
              "skip_multiqc should skip MultiQC")
        check(status.get("nanoplot_cohort_barcode01") == "run"
              and status.get("fastqc_cohort_barcode01") == "run",
              "skip_multiqc alone must not skip NanoPlot/FastQC")
        def rule_status(statuses, rule):
            if rule in statuses:
                return statuses[rule]
            hits = [v for k, v in statuses.items()
                    if k.startswith(rule + "_cohort_")]
            if "run" in hits:
                return "run"
            if "skip" in hits:
                return "skip"
            return None

        data, status = dry_plan(sb, args=["--arg", "protocol=directRNA"])
        for rule in mod_rules:
            check(rule_status(status, rule) == "skip",
                  "empty nanopolish_fast5 must skip %s (whole branch)" % rule)
        data, status = dry_plan(sb, args=[
            "--arg", "protocol=directRNA", "--arg", "nanopolish_fast5=fast5",
            "--arg", "skip_quantification=true", "--arg",
            "skip_fusion_analysis=true",
        ])
        for rule in mod_rules:
            check(rule_status(status, rule) == "run",
                  "configured nanopolish_fast5 should run %s" % rule)
    finally:
        sb.cleanup()

    # Samplesheet fasta/gtf cells are validated metadata only; rule commands
    # use the global config.reference / config.gtf overrides.
    sb = Sandbox(overrides={
        "reference": "test/fixtures/rna/mini_genome.fa",
        "input": "presplit.csv",
        "protocol": "cDNA",
        "skip_fusion_analysis": True,
        "skip_quantification": False,
        "gtf": "test/fixtures/rna/mini_annotation.gtf",
        "gtf_base": "mini_annotation",
    })
    try:
        make_validated_sheet(sb.root, [
            ("control", "1", "01", "", "other_ref.fa", "other_annot.gtf"),
            ("treated", "1", "02", "", "other_ref.fa", "other_annot.gtf"),
        ])
        sb.run_rule("samplesheet_check")
        valid = read(os.path.join(
            sb.root, "results/pipeline_info/samplesheet.valid.csv"))
        check("other_ref.fa" in valid and "other_annot.gtf" in valid,
              "samplesheet_check should preserve validated fasta/gtf cells")
        dbg_ref = debug_text(sb, "samtools_faidx")
        check("test/fixtures/rna/mini_genome.fa" in dbg_ref
              and "other_ref.fa" not in dbg_ref,
              "rules must use global config.reference, not samplesheet fasta")
        dbg_bambu = debug_text(sb, "bambu")
        check("test/fixtures/rna/mini_annotation.gtf" in dbg_bambu
              and "other_annot.gtf" not in dbg_bambu,
              "rules must use global config.gtf, not samplesheet gtf")
    finally:
        sb.cleanup()


def main():
    tests = [
        test_skip_demultiplexing_plan,
        test_skip_demultiplexing_execution,
        test_configurable_barcodes,
        test_condition_metadata,
        test_featurecounts_de_headers,
        test_minimap2_gtf_dependency,
        test_multiqc_skip_flags,
        test_documented_config_contracts,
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
