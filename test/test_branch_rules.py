#!/usr/bin/env python3
"""Executable branch tests for oxo-flow-nanoseq.

Engine `debug` renders every rule's real expanded shell from main.oxoflow
(with per-scenario config overrides); the shells are then executed in
isolated sandboxes with deterministic boundary stubs on PATH.  The stubs
assert tool-boundary contracts (e.g. bcftools --output-type z, tabix -f,
cuteSV private work dir) and write minimal real outputs with numeric content;
they do not run the upstream scientific algorithms.  Real-tool integration
checks live in test_real_tools.py (run where the pinned envs are installed).
"""
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time

from branch_harness import ROOT, Sandbox, EXECUTED_RULES, find_oxo, apply_overrides

FAILURES = []


def check(cond, msg):
    if not cond:
        FAILURES.append(msg)


def read(path):
    with open(path) as fh:
        return fh.read()


def read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def gz_text(path):
    with gzip.open(path, "rt") as fh:
        return fh.read()


def read_lines(path):
    return [ln for ln in read(path).splitlines() if ln]


def find_calls(sb, tool):
    return [c for c in sb.calls() if c["tool"] == tool]


def make_tar_gz(path, members):
    with tarfile.open(path, "w:gz") as tf:
        for name, data in members:
            raw = data.encode("utf-8") if isinstance(data, str) else data
            info = tarfile.TarInfo(name)
            info.size = len(raw)
            info.mode = 0o644
            tf.addfile(info, io.BytesIO(raw))


def run_test(name, fn):
    print("==> " + name)
    try:
        fn()
    except Exception as exc:
        FAILURES.append("%s raised: %r" % (name, exc))
        raise
    finally:
        pass


# ---------------------------------------------------------------------------
# Default DNA path (all default-on rules)
# ---------------------------------------------------------------------------
def test_default_path():
    sb = Sandbox(overrides={
        "gtf": "test/fixtures/refs/mini.gtf",
        "gtf_base": "mini",
        "multiqc_title": "My Title With Spaces",
        "multiqc_config": "my config.yml",
    })
    try:
        shutil.copy(os.path.join(sb.root, "assets", "multiqc_config.yml"),
                    os.path.join(sb.root, "my config.yml"))

        sb.run_rule("samplesheet_check")
        out = read_lines(os.path.join(sb.root, "results/pipeline_info/samplesheet.valid.csv"))
        check(len(out) >= 3, "samplesheet_check should emit header + sample rows: %r" % out)

        sb.run_rule("qcat")
        sb.run_rule("fastq_stage")
        for b in ("barcode01", "barcode02"):
            p = os.path.join(sb.root, "results/qcat/fastq/%s.fastq.gz" % b)
            check(gz_text(p).count("\n") >= 4, "qcat gz fastq empty for " + b)
        check(not os.path.exists(os.path.join(sb.root, "unzipped.fastq")),
              "qcat left shared unzipped.fastq behind")

        sb.run_rule("nanoplot")
        for b in ("barcode01", "barcode02"):
            log = os.path.join(sb.root, "results/nanoplot/%s/NanoPlot.log" % b)
            check("reads 60" in read(log), "NanoPlot log not moved for " + b)
            check(os.path.exists(os.path.join(sb.root, "results/nanoplot/%s/NanoPlot-report.html" % b)),
                  "NanoPlot report missing for " + b)

        # Stale link target must be replaced on rerun (old `[ -f ] || ln` bug).
        stale_link = os.path.join(sb.root, "barcode01.fastq.gz")
        with open(stale_link, "w") as fh:
            fh.write("stale")
        sb.run_rule("fastqc")
        for b in ("barcode01", "barcode02"):
            check(os.path.islink(os.path.join(sb.root, b + ".fastq.gz")),
                  "fastqc input link missing for " + b)
            check(os.path.exists(os.path.join(sb.root, "results/fastqc/%s_fastqc.html" % b)),
                  "fastqc html missing for " + b)
            check("60" in read(os.path.join(sb.root, "results/fastqc/%s_fastqc.html" % b)),
                  "fastqc numeric report missing for " + b)

        sb.run_rule("samtools_faidx")
        fai = read_lines(os.path.join(sb.root, "results/genome/genome.fa.fai"))
        check(len(fai) >= 1 and fai[0].split("\t")[1].isdigit(),
              "samtools_faidx output lacks numeric sizes: %r" % fai)
        expected_sizes = {}
        cur = None
        for line in read_lines(os.path.join(sb.root, "test/fixtures/refs/genome.fa")):
            if line.startswith(">"):
                cur = line[1:].split()[0]
                expected_sizes[cur] = 0
            else:
                expected_sizes[cur] += len(line.strip())
        sb.run_rule("get_chrom_sizes")
        sizes = read_lines(os.path.join(sb.root, "results/genome/genome.fa.sizes"))
        got = dict((ln.split("\t")[0], int(ln.split("\t")[1])) for ln in sizes)
        check(got == expected_sizes, "chrom sizes mismatch: %r != %r" % (got, expected_sizes))

        sb.run_rule("gtf2bed")
        bed = read_lines(os.path.join(sb.root, "results/genome/mini.bed"))
        check(len(bed) >= 1 and len(bed[0].split("\t")) >= 12,
              "gtf2bed output is not BED12: %r" % bed[:1])

        sb.run_rule("minimap2_index")
        sb.run_rule("minimap2_align")
        for b in ("barcode01", "barcode02"):
            sam = read(os.path.join(sb.root, "results/minimap2/%s.sam" % b))
            check(sam.startswith("@HD") and sam.count("\n") >= 3,
                  "minimap2_align SAM missing for " + b)
        calls = find_calls(sb, "minimap2")
        align_calls = [c for c in calls if "-d" not in c["argv"]]
        check(any("-ax" in c["argv"] and "map-ont" in c["argv"] for c in align_calls),
              "minimap2 aligner missing DNA -ax map-ont preset")
        check(any("--MD" in c["argv"] for c in align_calls) is False,
              "minimap2 should not pass --MD when call_variants is false")

        sb.run_rule("samtools_view")
        sb.run_rule("samtools_sort")
        sb.run_rule("samtools_index")
        sb.run_rule("samtools_stats")
        sb.run_rule("samtools_idxstats")
        sb.run_rule("samtools_flagstat")
        for b in ("barcode01", "barcode02"):
            for suffix in (".stats", ".idxstats", ".flagstat"):
                p = os.path.join(sb.root, "results/minimap2/samtools_stats/%s%s" % (b, suffix))
                text = read(p)
                check("60" in text, "%s lacks numeric count for %s" % (suffix, b))

        sb.run_rule("bedtools_genomecov")
        for b in ("barcode01", "barcode02"):
            bg = read_lines(os.path.join(sb.root, "results/minimap2/bigwig/%s.bedGraph" % b))
            check(bg == sorted(bg) and len(bg) == 2,
                  "bedtools genomecov output not sorted/numeric for %s: %r" % (b, bg))
        sb.run_rule("ucsc_bedgraphtobigwig")

        sb.run_rule("dumpsoftwareversions")
        check("nanoseq" in read(os.path.join(sb.root, "results/pipeline_info/software_versions.yml")),
              "dumpsoftwareversions output missing nanoseq block")

        # MultiQC: title/config with spaces must each stay one argv token;
        # stale files in the output dir must be cleared on rerun.
        stale = os.path.join(sb.root, "results/multiqc/minimap2/multiqc_data/stale.txt")
        os.makedirs(os.path.dirname(stale), exist_ok=True)
        with open(stale, "w") as fh:
            fh.write("stale")
        sb.reset_log()
        sb.run_rule("multiqc")
        check(not os.path.exists(stale), "multiqc did not clear stale output dir")
        mq = find_calls(sb, "multiqc")
        check(len(mq) == 1, "expected one multiqc call, got %d" % len(mq))
        argv = mq[0]["argv"]
        if "--title" in argv:
            check(argv[argv.index("--title") + 1] == "My Title With Spaces",
                  "multiQC title split/mangled: %r" % argv)
        else:
            check(False, "multiQC --title missing from argv: %r" % argv)
        if "--config" in argv:
            cfg = argv[argv.index("--config") + 1]
            check(os.path.isabs(cfg) and os.path.isfile(cfg),
                  "multiQC --config not resolved to absolute existing path: %r" % cfg)
        else:
            check(False, "multiQC --config missing from argv: %r" % argv)
        outdir = os.path.join(sb.root, "results/multiqc/minimap2")
        check(os.path.exists(os.path.join(outdir, "multiqc_report.html")),
              "multiqc report missing")
        for name in os.listdir(outdir):
            p = os.path.join(outdir, name)
            if os.path.islink(p):
                check(os.path.exists(p), "dangling multiqc input symlink: " + name)
        linked = sorted(n for n in os.listdir(outdir)
                        if os.path.islink(os.path.join(outdir, n)))
        check(not any("nanoplot" in n.lower() for n in linked),
              "multiqc must not aggregate NanoPlot outputs: %r" % linked)
        check(any("fastqc" in n for n in linked) and
              any(n.endswith(".stats") for n in linked),
              "multiqc missing expected FastQC/samtools inputs: %r" % linked)

        # Failure injection: a failing multiqc rerun must not leave stale report.
        sb.run_rule("multiqc", env_extra={"STUB_FAIL": "multiqc"}, expect_rc=7)
        check(not os.path.exists(os.path.join(outdir, "multiqc_report.html")),
              "failed multiqc rerun left stale report behind")

        # Failure injection on pipeline rules with pre-existing stale outputs.
        sb.run_rule("bedtools_genomecov", env_extra={"STUB_FAIL": "bedtools:genomecov"},
                    expect_rc=7)
        check(not os.path.exists(os.path.join(
            sb.root, "results/minimap2/bigwig/barcode01.bedGraph")),
            "failed bedtools genomecov rerun left stale bedGraph")
        sb.run_rule("fastqc", env_extra={"STUB_FAIL": "fastqc"}, expect_rc=7)
        check(not os.path.exists(os.path.join(
            sb.root, "results/fastqc/barcode01_fastqc.html")),
            "failed fastqc rerun left stale html")
    finally:
        sb.cleanup()


# ---------------------------------------------------------------------------
# Core audit fixes: SV bcftools sort/tabix, bam_rename, nanolyse, jaffal
# ---------------------------------------------------------------------------
def _seed_alignment(sb):
    sb.run_rule("qcat")
    sb.run_rule("samtools_faidx")
    sb.run_rule("get_chrom_sizes")
    sb.run_rule("minimap2_index")
    sb.run_rule("minimap2_align")
    sb.run_rule("samtools_view")


def test_sv_sort_tabix():
    sb = Sandbox(overrides={
        "call_variants": True,
        "variant_caller": "medaka",
        "structural_variant_caller": "sniffles",
    })
    try:
        _seed_alignment(sb)
        sb.run_rule("samtools_sort_index")
        sb.run_rule("sniffles")
        # bcftools sort must be called with --output-type z, emit BGZF/gzip
        # and sorted numeric POS; temp dir must be private per instance.
        sb.reset_log()
        sb.run_rule("sniffles_sort_vcf")
        bc = find_calls(sb, "bcftools")
        check(len(bc) == 2, "expected 2 bcftools sort calls, got %d" % len(bc))
        for c in bc:
            argv = c["argv"]
            check("--output-type" in argv and "z" in argv,
                  "bcftools sort missing --output-type z: %r" % argv)
            check("--temp-dir" in argv, "bcftools sort missing --temp-dir: %r" % argv)
        for b in ("barcode01", "barcode02"):
            p = os.path.join(sb.root, "results/variant_calling/sniffles/%s.vcf.gz" % b)
            raw = read_bytes(p)
            check(raw[:2] == b"\x1f\x8b", "sorted VCF is not gzip/BGZF for " + b)
            recs = [ln for ln in gz_text(p).splitlines() if ln and not ln.startswith("#")]
            positions = [int(ln.split("\t")[1]) for ln in recs]
            check(positions == sorted(positions) and len(positions) == 2,
                  "sorted VCF positions not ascending for %s: %r" % (b, positions))
        # tabix rerun: pre-create stale index; -f must overwrite it.
        stale_idx = os.path.join(sb.root, "results/variant_calling/sniffles/barcode01.vcf.gz.tbi")
        with open(stale_idx, "w") as fh:
            fh.write("stale")
        sb.run_rule("sniffles_tabix_vcf")
        check("records=2" in read(stale_idx), "tabix did not refresh stale index")
        # Failure injection: uncompressed bcftools output must fail the rule's
        # compression guard, and no stale output may survive.
        sb.run_rule("sniffles_sort_vcf",
                    env_extra={"STUB_BCFTOOLS_FORCE_PLAIN": "1"}, expect_rc=1)
        check(not os.path.exists(os.path.join(
            sb.root, "results/variant_calling/sniffles/barcode01.vcf.gz")),
            "uncompressed bcftools output left stale VCF behind")
        # Failure injection: tabix on bad input fails closed.
        sb.run_rule("sniffles_tabix_vcf", env_extra={"STUB_FAIL": "tabix"}, expect_rc=7)
    finally:
        sb.cleanup()


def test_bam_rename():
    ov = {
        "skip_alignment": True,
        "bam_suffix": ".bam",
    }
    sb = Sandbox(overrides=dict(ov, sample_bams="data/one.bam,data/two.bam"))
    try:
        os.makedirs(os.path.join(sb.root, "data"))
        open(os.path.join(sb.root, "data", "one.bam"), "wb").write(b"BAM-ONE\n")
        open(os.path.join(sb.root, "data", "two.bam"), "wb").write(b"BAM-TWO\n")
        # Relative sample_bams must still resolve from links in results/.
        sb.run_rule("bam_rename")
        l1 = os.path.join(sb.root, "results/minimap2/barcode01.bam")
        l2 = os.path.join(sb.root, "results/minimap2/barcode02.bam")
        check(os.path.islink(l1) and read_bytes(l1) == b"BAM-ONE\n", "barcode01 link target wrong")
        check(os.path.islink(l2) and read_bytes(l2) == b"BAM-TWO\n", "barcode02 link target wrong")
        check(os.path.isabs(os.readlink(l1)), "bam_rename symlink target not absolute")

        # Rerun with swapped sample_bams must REPLACE links (not skip them).
        sb2 = Sandbox(overrides=dict(ov, sample_bams="data/two.bam,data/one.bam"))
        try:
            os.makedirs(os.path.join(sb2.root, "data"))
            open(os.path.join(sb2.root, "data", "one.bam"), "wb").write(b"BAM-ONE\n")
            open(os.path.join(sb2.root, "data", "two.bam"), "wb").write(b"BAM-TWO\n")
            sb2.run_rule("bam_rename")
            l1 = os.path.join(sb2.root, "results/minimap2/barcode01.bam")
            check(read_bytes(l1) == b"BAM-TWO\n", "rerun did not update barcode01 link")
        finally:
            sb2.cleanup()

        # Stale broken symlink must be replaced.
        broken = os.path.join(sb.root, "results/minimap2/barcode01.bam")
        os.unlink(broken)
        os.symlink("does-not-exist.bam", broken)
        sb.run_rule("bam_rename")
        check(read_bytes(broken) == b"BAM-ONE\n", "stale broken symlink not repaired")

        # Missing BAM / wrong count / empty BAM must fail clearly.
        os.remove(os.path.join(sb.root, "data/two.bam"))
        res = sb.run_rule("bam_rename", expect_rc=1, instances=[1])
        check("not found" in res[0].stderr or "BAM" in res[0].stderr,
              "missing BAM failure not clear: %r" % res[0].stderr[-500:])
        sb.cleanup()
        sb = Sandbox(overrides=dict(ov, sample_bams="data/one.bam"))
        os.makedirs(os.path.join(sb.root, "data"))
        open(os.path.join(sb.root, "data", "one.bam"), "wb").write(b"BAM-ONE\n")
        res = sb.run_rule("bam_rename", expect_rc=1)
        check("entries for" in res[0].stderr, "mismatched sample_bams count not clear")
    finally:
        sb.cleanup()


def test_nanolyse():
    sb = Sandbox(overrides={"run_nanolyse": True})
    try:
        # Contaminant + clean read fixture; run qcat then nanolyse.
        sb.run_rule("qcat", env_extra={"STUB_QCAT_GZ": "1"})
        # Rewrite one input fastq with a contaminant read name.
        p = os.path.join(sb.root, "results/qcat/fastq/barcode01.fastq.gz")
        with gzip.open(p, "wt") as fh:
            fh.write("@contaminant_read\nACGT\n+\nIIII\n@clean_read\nTTTT\n+\nIIII\n")
        sb.reset_log()
        res = sb.run_rule("nanolyse")
        check(all("output-only" in r.stderr for r in res),
              "nanolyse warning missing: %r" % [r.stderr for r in res])
        out = gz_text(os.path.join(sb.root, "results/nanolyse/barcode01.fastq.gz"))
        check("clean_read" in out and "contaminant_read" not in out,
              "NanoLyse stub output mismatch: %r" % out)
        check(not os.path.exists(os.path.join(sb.root, "NanoLyse.log")),
              "NanoLyse wrote shared cwd NanoLyse.log")
        nl = find_calls(sb, "NanoLyse")
        check(nl and all("--logfile" in c["argv"] for c in nl),
              "NanoLyse --logfile not passed: %r" % nl)
        logp = os.path.join(sb.root, "results/nanolyse/barcode01.nanolyse.log")
        check("removed 1 reads" in read(logp), "per-sample nanolyse log missing/wrong")
        # Failure injection: stale outputs must be removed and no log remains.
        sb.run_rule("nanolyse", env_extra={"STUB_FAIL": "NanoLyse"}, expect_rc=7)
        check(not os.path.exists(os.path.join(sb.root, "results/nanolyse/barcode01.fastq.gz")),
              "failed nanolyse left stale fastq")
        check(not os.path.exists(logp), "failed nanolyse left stale log")
        check(not os.path.exists(os.path.join(sb.root, "NanoLyse.log")),
              "failed nanolyse wrote shared NanoLyse.log")
    finally:
        sb.cleanup()


def _make_jaffal_archive(path):
    make_tar_gz(path, [
        ("for_jaffal/JAFFAL.groovy", "# stub JAFFAL groovy\n"),
        ("for_jaffal/lib/helper.groovy", "// helper\n"),
    ])


def test_jaffal_ref():
    # 1) User-supplied pre-extracted directory, two samples in parallel.
    sb = Sandbox(overrides={
        "protocol": "cDNA", "skip_fusion_analysis": False,
        "jaffal_ref_dir": "myref/for_jaffal",
    })
    try:
        refdir = os.path.join(sb.root, "myref", "for_jaffal")
        os.makedirs(refdir)
        open(os.path.join(refdir, "JAFFAL.groovy"), "w").write("# stub\n")
        sb.run_rule("qcat")
        sb.reset_log()
        res = sb.run_rule("jaffal_ref", parallel=True)
        check(len(res) == 2, "expected 2 jaffal instances")
        for b in ("barcode01", "barcode02"):
            fa = read(os.path.join(sb.root, "results/jaffal/%s.fasta" % b))
            csv = read(os.path.join(sb.root, "results/jaffal/%s.csv" % b))
            check(b + "_fusion" in fa and b + "_fusion" in csv,
                  "jaffal sample-specific outputs wrong for " + b)
        bp = find_calls(sb, "bpipe")
        check(len(bp) == 2 and len(set(c["cwd"] for c in bp)) == 2,
              "jaffal samples shared cwd: %r" % [c["cwd"] for c in bp])
        check(all(c["cwd"] != sb.root for c in bp),
              "bpipe ran in shared repo cwd")
        check(all("refBase=" + os.path.realpath(refdir) in " ".join(c["argv"]) for c in bp),
              "bpipe refBase not passed: %r" % [c["argv"] for c in bp])
        # Failure injection: stale sample outputs cleared, failure propagates.
        sb.run_rule("jaffal_ref", env_extra={"STUB_FAIL": "bpipe"}, expect_rc=7)
        check(not os.path.exists(os.path.join(sb.root, "results/jaffal/barcode01.fasta")),
              "failed jaffal left stale fasta")
    finally:
        sb.cleanup()

    # 2) User-supplied archive with a top-level for_jaffal/ dir: strip it,
    #    serialize concurrent extraction, and replace a partial stale tree.
    sb = Sandbox(overrides={
        "protocol": "cDNA", "skip_fusion_analysis": False,
        "jaffal_ref_dir": "ref.tar.gz",
    })
    try:
        _make_jaffal_archive(os.path.join(sb.root, "ref.tar.gz"))
        sb.run_rule("qcat")
        partial = os.path.join(sb.root, "results/jaffal/for_jaffal/partial")
        os.makedirs(partial, exist_ok=True)
        open(os.path.join(partial, "junk"), "w").write("x")
        sb.run_rule("jaffal_ref", parallel=True)
        sentinel = os.path.join(sb.root, "results/jaffal/for_jaffal/JAFFAL.groovy")
        check(os.path.isfile(sentinel), "archive extraction did not yield JAFFAL.groovy")
        check(not os.path.exists(os.path.join(sb.root, "results/jaffal/for_jaffal/for_jaffal")),
              "archive extraction left nested for_jaffal/for_jaffal")
        check(not os.path.exists(partial), "partial stale ref tree not replaced")
        leftovers = [n for n in os.listdir(os.path.join(sb.root, "results/jaffal"))
                     if n.startswith(".for_jaffal.extract") or n.startswith(".for_jaffal.old")]
        check(not leftovers, "extraction staging leaked: %r" % leftovers)
    finally:
        sb.cleanup()

    # 3) Auto-download branch: get_jaffal_ref + jaffal_ref.
    sb = Sandbox(overrides={
        "protocol": "cDNA", "skip_fusion_analysis": False,
        "jaffal_ref_dir": "",
    })
    try:
        payload = os.path.join(sb.root, "payload.tar.gz")
        _make_jaffal_archive(payload)
        sb.run_rule("qcat")
        sb.run_rule("get_jaffal_ref", env_extra={"STUB_CURL_PAYLOAD": payload})
        check(os.path.getsize(os.path.join(
            sb.root, "results/jaffal/for_jaffal.tar.gz")) > 0,
            "get_jaffal_ref output missing")
        sb.run_rule("jaffal_ref")
        check(os.path.isfile(os.path.join(
            sb.root, "results/jaffal/for_jaffal/JAFFAL.groovy")),
            "auto-download reference extraction failed")
        # Failure injection: pre-existing bundle is cleared on failed rerun.
        sb.run_rule("get_jaffal_ref", env_extra={"STUB_FAIL": "curl"}, expect_rc=7)
        check(not os.path.exists(os.path.join(
            sb.root, "results/jaffal/for_jaffal.tar.gz")),
            "failed get_jaffal_ref rerun left stale bundle")
    finally:
        sb.cleanup()

    # 4) Missing JAFFAL.groovy in archive / user dir fails clearly.
    sb = Sandbox(overrides={
        "protocol": "cDNA", "skip_fusion_analysis": False,
        "jaffal_ref_dir": "bad.tar.gz",
    })
    try:
        make_tar_gz(os.path.join(sb.root, "bad.tar.gz"), [("other/file.txt", "x")])
        sb.run_rule("qcat")
        res = sb.run_rule("jaffal_ref", expect_rc=1, instances=[0])
        check("JAFFAL.groovy" in res[0].stderr, "missing sentinel error not clear")
    finally:
        sb.cleanup()


def _seed_sorted_alignment(sb, gtf=False):
    sb.run_rule("qcat")
    sb.run_rule("samtools_faidx")
    sb.run_rule("get_chrom_sizes")
    if gtf:
        sb.run_rule("gtf2bed")
    sb.run_rule("minimap2_index")
    sb.run_rule("minimap2_align")
    sb.run_rule("samtools_view")
    sb.run_rule("samtools_sort")
    sb.run_rule("samtools_index")


def test_graphmap2_and_bigbed():
    # graphmap2 aligner branch on cDNA with GTF junctions.
    sb = Sandbox(overrides={
        "aligner": "graphmap2", "protocol": "cDNA",
        "gtf": "test/fixtures/refs/mini.gtf", "gtf_base": "mini",
        "skip_fusion_analysis": True, "skip_quantification": True,
    })
    try:
        sb.run_rule("qcat")
        sb.run_rule("samtools_faidx")
        sb.run_rule("get_chrom_sizes")
        sb.run_rule("gtf2bed")
        sb.reset_log()
        sb.run_rule("graphmap2_index")
        idx = os.path.join(sb.root, "results/minimap2/genome.fa.gmidx")
        check(os.path.getsize(idx) > 0, "graphmap2 index missing")
        gm = [c for c in find_calls(sb, "graphmap2") if "-I" in c["argv"]]
        check(gm and "-x" in gm[0]["argv"] and "rnaseq" in gm[0]["argv"],
              "graphmap2 index missing cDNA -x rnaseq: %r" % (gm[0]["argv"] if gm else None))
        check(gm and "--gtf" in gm[0]["argv"], "graphmap2 index missing --gtf")
        # Failure injection clears stale cwd/output gmidx.
        open(idx, "w").write("stale")
        open(os.path.join(sb.root, "genome.fa.gmidx"), "w").write("stale-cwd")
        sb.run_rule("graphmap2_index", env_extra={"STUB_FAIL": "graphmap2"}, expect_rc=7)
        check(not os.path.exists(idx), "failed graphmap2_index left stale output")
        check(not os.path.exists(os.path.join(sb.root, "genome.fa.gmidx")),
              "failed graphmap2_index left stale cwd index")
        sb.run_rule("graphmap2_index")
        sb.reset_log()
        sb.run_rule("graphmap2_align")
        for b in ("barcode01", "barcode02"):
            sam = read(os.path.join(sb.root, "results/minimap2/%s.sam" % b))
            check("r1" in sam, "graphmap2 align SAM missing for " + b)
        align = [c for c in find_calls(sb, "graphmap2") if "-I" not in c["argv"]]
        check(align and "--extcigar" in align[0]["argv"] and "--gtf" in align[0]["argv"],
              "graphmap2 align missing --extcigar/--gtf: %r" % (align[0]["argv"] if align else None))
        stale = os.path.join(sb.root, "results/minimap2/barcode01.sam")
        sb.run_rule("graphmap2_align", env_extra={"STUB_FAIL": "graphmap2"}, expect_rc=7)
        check(not os.path.exists(stale), "failed graphmap2_align left stale SAM")
    finally:
        sb.cleanup()

    # cDNA run also exercises genomic BigBed branch and minimap2 splice flags.
    sb = Sandbox(overrides={
        "protocol": "cDNA", "gtf": "test/fixtures/refs/mini.gtf",
        "gtf_base": "mini", "skip_fusion_analysis": True,
        "skip_quantification": True,
    })
    try:
        _seed_sorted_alignment(sb, gtf=True)
        calls = find_calls(sb, "minimap2")
        align = [c for c in calls if "-d" not in c["argv"]]
        check(align and "splice" in align[0]["argv"] and "--junc-bed" in align[0]["argv"],
              "minimap2 cDNA flags missing: %r" % (align[0]["argv"] if align else None))
        sb.run_rule("bedtools_bamtobed")
        for b in ("barcode01", "barcode02"):
            bed = read_lines(os.path.join(sb.root, "results/minimap2/bigbed/%s.bed12" % b))
            check(bed and len(bed[0].split("\t")) == 12, "BED12 malformed for " + b)
        sb.run_rule("ucsc_bed12tobigbed")
        # Failure injection and stale cleanup for both rules.
        stale12 = os.path.join(sb.root, "results/minimap2/bigbed/barcode01.bed12")
        sb.run_rule("bedtools_bamtobed", env_extra={"STUB_FAIL": "bedtools:bamtobed"},
                    expect_rc=7)
        check(not os.path.exists(stale12), "failed bamtobed left stale BED12")
        sb.run_rule("bedtools_bamtobed")
        stalebb = os.path.join(sb.root, "results/minimap2/bigbed/barcode01.bigBed")
        sb.run_rule("ucsc_bed12tobigbed", env_extra={"STUB_FAIL": "bedToBigBed"},
                    expect_rc=7)
        check(not os.path.exists(stalebb), "failed bedToBigBed left stale bigBed")
    finally:
        sb.cleanup()


def test_variant_callers():
    # Medaka short-variant branch (with split/phase flags and stale cleanup).
    sb = Sandbox(overrides={
        "call_variants": True, "variant_caller": "medaka",
        "structural_variant_caller": "sniffles",
        "split_mnps": True, "phase_vcf": True,
    })
    try:
        sb.run_rule("qcat")
        sb.run_rule("samtools_faidx")
        sb.run_rule("get_chrom_sizes")
        sb.run_rule("minimap2_index")
        sb.run_rule("minimap2_align")
        md_calls = [c for c in find_calls(sb, "minimap2")
                    if "-d" not in c["argv"] and "--MD" in c["argv"]]
        check(bool(md_calls), "minimap2 align missing --MD in call_variants branch")
        sb.run_rule("samtools_view")
        # samtools_sort_index stale-cleanup failure injection.
        sb.run_rule("samtools_sort_index")
        stale_bam = os.path.join(sb.root, "results/minimap2/barcode01.sorted.bam")
        stale_bai = stale_bam + ".bai"
        sb.run_rule("samtools_sort_index", env_extra={"STUB_FAIL": "samtools:sort"},
                    expect_rc=7)
        check(not os.path.exists(stale_bam) and not os.path.exists(stale_bai),
              "failed samtools_sort_index left stale BAM/BAI")
        sb.run_rule("samtools_sort_index")

        sb.reset_log()
        sb.run_rule("medaka_variant")
        for b in ("barcode01", "barcode02"):
            vcf = os.path.join(sb.root, "results/variant_calling/medaka_variant/%s/round_1.vcf" % b)
            check(os.path.isfile(vcf) and "chr1" in read(vcf),
                  "medaka round_1.vcf missing for " + b)
        mk = find_calls(sb, "medaka_variant")
        check(len(mk) == 2 and all("-l" in c["argv"] and "-p" in c["argv"] for c in mk),
              "medaka flags -l/-p missing: %r" % [c["argv"] for c in mk])
        # Failure injection: stale round_1.vcf must not survive a failed rerun.
        sb.run_rule("medaka_variant", env_extra={"STUB_FAIL": "medaka_variant"},
                    expect_rc=7)
        check(not os.path.exists(os.path.join(
            sb.root, "results/variant_calling/medaka_variant/barcode01/round_1.vcf")),
            "failed medaka rerun left stale round_1.vcf")
        sb.run_rule("medaka_variant")

        sb.run_rule("medaka_bgzip_vcf")
        for b in ("barcode01", "barcode02"):
            p = os.path.join(sb.root, "results/variant_calling/medaka_variant/%s.vcf.gz" % b)
            check(read_bytes(p)[:2] == b"\x1f\x8b" and "chr1" in gz_text(p),
                  "medaka bgzip output invalid for " + b)
        sb.run_rule("medaka_bgzip_vcf", env_extra={"STUB_FAIL": "bgzip"}, expect_rc=7)
        check(not os.path.exists(os.path.join(
            sb.root, "results/variant_calling/medaka_variant/barcode01.vcf.gz")),
            "failed bgzip rerun left stale vcf.gz")
        sb.run_rule("medaka_bgzip_vcf")

        tbi = os.path.join(sb.root, "results/variant_calling/medaka_variant/barcode01.vcf.gz.tbi")
        open(tbi, "w").write("stale")
        sb.run_rule("medaka_tabix_vcf")
        check("records=2" in read(tbi), "medaka tabix did not overwrite stale index")
        sb.run_rule("medaka_tabix_vcf", env_extra={"STUB_FAIL": "tabix"}, expect_rc=7)
        check(not os.path.exists(tbi), "failed tabix rerun left stale index")
        sb.run_rule("medaka_tabix_vcf")
    finally:
        sb.cleanup()

    # DeepVariant branch (vcf + gvcf + both tabix + intermediate cleanup).
    sb = Sandbox(overrides={"call_variants": True, "variant_caller": "deepvariant"})
    try:
        _seed_sorted_alignment(sb)
        sb.run_rule("samtools_sort_index")
        sb.reset_log()
        sb.run_rule("deepvariant")
        dv = find_calls(sb, "run_deepvariant")
        check(len(dv) == 2 and "WGS" in dv[0]["argv"],
              "DeepVariant --model_type WGS missing: %r" % (dv[0]["argv"] if dv else None))
        check("--num_shards=6" in dv[0]["argv"], "DeepVariant --num_shards wrong")
        for b in ("barcode01", "barcode02"):
            for suf in (".vcf.gz", ".g.vcf.gz"):
                p = os.path.join(sb.root, "results/variant_calling/deepvariant/%s%s" % (b, suf))
                check(os.path.isfile(p) and read_bytes(p)[:2] == b"\x1f\x8b",
                      "DeepVariant output missing/gzip for %s%s" % (b, suf))
            intdir = os.path.join(sb.root, "results/variant_calling/deepvariant/%s.intermediate_results" % b)
            check(not os.path.exists(intdir), "DeepVariant intermediate dir not cleaned")
        # Failure injection with pre-existing stale outputs + intermediate dir.
        stale_vcf = os.path.join(sb.root, "results/variant_calling/deepvariant/barcode01.vcf.gz")
        stale_gvcf = os.path.join(sb.root, "results/variant_calling/deepvariant/barcode01.g.vcf.gz")
        open(stale_vcf, "wb").write(b"stale")
        open(stale_gvcf, "wb").write(b"stale")
        intdir = os.path.join(sb.root, "results/variant_calling/deepvariant/barcode01.intermediate_results")
        os.makedirs(intdir, exist_ok=True)
        open(os.path.join(intdir, "stale"), "w").write("x")
        sb.run_rule("deepvariant", env_extra={"STUB_FAIL": "run_deepvariant"}, expect_rc=7)
        check(not os.path.exists(stale_vcf) and not os.path.exists(stale_gvcf),
              "failed DeepVariant rerun left stale VCFs")
        check(not os.path.exists(intdir), "failed DeepVariant rerun left intermediate dir")
        sb.run_rule("deepvariant")
        for rule, out in (("deepvariant_tabix_vcf", "barcode01.vcf.gz.tbi"),
                          ("deepvariant_tabix_gvcf", "barcode01.g.vcf.gz.tbi")):
            tbi = os.path.join(sb.root, "results/variant_calling/deepvariant", out)
            open(tbi, "w").write("stale")
            sb.run_rule(rule)
            check("records=1" in read(tbi), "%s did not overwrite stale index" % rule)
            sb.run_rule(rule, env_extra={"STUB_FAIL": "tabix"}, expect_rc=7)
            check(not os.path.exists(tbi), "%s failed rerun left stale index" % rule)
            sb.run_rule(rule)
    finally:
        sb.cleanup()

    # PEPPER-Margin-DeepVariant branch: CPU flag off/on + output validation.
    for gpu in (False, True):
        sb = Sandbox(overrides={
            "call_variants": True,
            "variant_caller": "pepper_margin_deepvariant",
            "deepvariant_gpu": gpu,
        })
        try:
            _seed_sorted_alignment(sb)
            sb.run_rule("samtools_sort_index")
            sb.reset_log()
            sb.run_rule("pepper_margin_deepvariant")
            calls = find_calls(sb, "run_pepper_margin_deepvariant")
            check(len(calls) == 2 and all("--ont_r9_guppy5_sup" in c["argv"] for c in calls),
                  "PEPPER missing --ont_r9_guppy5_sup")
            check(all(("-g" in c["argv"]) == gpu for c in calls),
                  "PEPPER -g mismatch for gpu=%s: %r" % (gpu, [c["argv"] for c in calls]))
            for b in ("barcode01", "barcode02"):
                p = os.path.join(
                    sb.root,
                    "results/variant_calling/margin_pepper_deepvariant/%s.vcf.gz" % b)
                check(os.path.isfile(p) and read_bytes(p)[:2] == b"\x1f\x8b",
                      "PEPPER output missing/gzip for " + b)
            sb.run_rule("pepper_margin_deepvariant",
                        env_extra={"STUB_FAIL": "run_pepper_margin_deepvariant"},
                        expect_rc=7)
        finally:
            sb.cleanup()


def test_cutesv_branch():
    sb = Sandbox(overrides={
        "call_variants": True, "variant_caller": "medaka",
        "structural_variant_caller": "cutesv",
    })
    try:
        _seed_sorted_alignment(sb)
        sb.run_rule("samtools_sort_index")
        sb.reset_log()
        sb.run_rule("cutesv", parallel=True)
        calls = find_calls(sb, "cuteSV")
        check(len(calls) == 2, "expected 2 cuteSV calls")
        workdirs = []
        for c in calls:
            pos = [a for a in c["argv"] if not a.startswith("-") and a not in ("6", "barcode01", "barcode02")]
            check(any(a.startswith(sb.tmp) and a.endswith("/") for a in c["argv"]),
                  "cuteSV work_dir is not private scratch: %r" % c["argv"])
            workdirs.extend([a for a in c["argv"] if a.startswith(sb.tmp)])
        check(len(set(workdirs)) == 2, "cuteSV instances shared work_dir: %r" % workdirs)
        check(not any(os.path.exists(os.path.join(sb.root, n)) for n in ("INS.sigs", "DEL.sigs")),
              "cuteSV wrote signature files in shared cwd")
        for b in ("barcode01", "barcode02"):
            vcf = os.path.join(sb.root, "results/variant_calling/cutesv/%s_cuteSV.vcf" % b)
            check(os.path.isfile(vcf) and "chr1" in read(vcf), "cuteSV VCF missing for " + b)
        # Failure injection + stale cleanup.
        stale = os.path.join(sb.root, "results/variant_calling/cutesv/barcode01_cuteSV.vcf")
        sb.run_rule("cutesv", env_extra={"STUB_FAIL": "cuteSV"}, expect_rc=7)
        check(not os.path.exists(stale), "failed cuteSV rerun left stale VCF")
        sb.run_rule("cutesv")
        # Sort compression and tabix rerun.
        sb.reset_log()
        sb.run_rule("cutesv_sort_vcf")
        bc = find_calls(sb, "bcftools")
        check(len(bc) == 2 and all("--output-type" in c["argv"] and "z" in c["argv"] for c in bc),
              "cuteSV bcftools sort missing --output-type z")
        for b in ("barcode01", "barcode02"):
            p = os.path.join(sb.root, "results/variant_calling/cutesv/%s.vcf.gz" % b)
            recs = [ln for ln in gz_text(p).splitlines() if ln and not ln.startswith("#")]
            pos = [int(ln.split("\t")[1]) for ln in recs]
            check(pos == sorted(pos) and len(pos) == 2, "cuteSV sorted VCF not numeric-sorted")
        sb.run_rule("cutesv_sort_vcf",
                    env_extra={"STUB_BCFTOOLS_FORCE_PLAIN": "1"}, expect_rc=1)
        sb.run_rule("cutesv_sort_vcf")
        tbi = os.path.join(sb.root, "results/variant_calling/cutesv/barcode01.vcf.gz.tbi")
        open(tbi, "w").write("stale")
        sb.run_rule("cutesv_tabix_vcf")
        check("records=2" in read(tbi), "cuteSV tabix did not refresh stale index")
        sb.run_rule("cutesv_tabix_vcf", env_extra={"STUB_FAIL": "tabix"}, expect_rc=7)
        check(not os.path.exists(tbi), "failed cuteSV tabix rerun left stale index")
        sb.run_rule("cutesv_tabix_vcf")
    finally:
        sb.cleanup()


def test_quantification_branches():
    # bambu + DESeq2 + DEXSeq (default quantification_method=bambu).
    sb = Sandbox(overrides={
        "protocol": "cDNA", "gtf": "test/fixtures/refs/mini.gtf",
        "gtf_base": "mini", "quantification_method": "bambu",
        "skip_fusion_analysis": True,
    })
    try:
        sb.run_rule("samplesheet_check")
        _seed_sorted_alignment(sb, gtf=True)
        calls = find_calls(sb, "minimap2")
        align = [c for c in calls if "-d" not in c["argv"]]
        check(align and "splice" in align[0]["argv"] and "--junc-bed" in align[0]["argv"],
              "minimap2 cDNA splice flags missing")
        sb.reset_log()
        sb.run_rule("bambu")
        for name in ("counts_gene.txt", "counts_transcript.txt", "extended_annotations.gtf"):
            p = os.path.join(sb.root, "results/bambu", name)
            check(os.path.getsize(p) > 0, "bambu output missing: " + name)
        rs = find_calls(sb, "Rscript")
        check(len(rs) == 1 and rs[0]["argv"][0] == "scripts/run_bambu.r",
              "bambu did not invoke scripts/run_bambu.r")
        argv = rs[0]["argv"]
        check("--tag=." in argv and "--ncore=6" in argv,
              "bambu args missing tag/ncore: %r" % argv)
        check(any("barcode01.sorted.bam" in a for a in argv)
              and any("barcode02.sorted.bam" in a for a in argv),
              "bambu missing per-sample BAM inputs: %r" % argv)
        # Failure injection with stale cwd + output files.
        open(os.path.join(sb.root, "counts_gene.txt"), "w").write("stale")
        sb.run_rule("bambu", env_extra={"STUB_FAIL": "Rscript"}, expect_rc=7)
        check(not os.path.exists(os.path.join(sb.root, "results/bambu/counts_gene.txt")),
              "failed bambu rerun left stale output")
        check(not os.path.exists(os.path.join(sb.root, "counts_gene.txt")),
              "failed bambu rerun left stale cwd temp")
        sb.run_rule("bambu")

        sb.run_rule("deseq2")
        res = os.path.join(sb.root, "results/bambu/deseq2/deseq2.results.txt")
        check("log2FoldChange" in read(res), "DESeq2 output content missing")
        open(os.path.join(sb.root, "deseq2.results.txt"), "w").write("stale")
        sb.run_rule("deseq2", env_extra={"STUB_FAIL": "Rscript"}, expect_rc=7)
        check(not os.path.exists(res), "failed DESeq2 rerun left stale result")
        check(not os.path.exists(os.path.join(sb.root, "deseq2.results.txt")),
              "failed DESeq2 rerun left stale cwd temp")
        sb.run_rule("deseq2")

        sb.run_rule("dexseq")
        res = os.path.join(sb.root, "results/bambu/dexseq/dexseq.results.txt")
        check("padj" in read(res), "DEXSeq output content missing")
        open(os.path.join(sb.root, "dexseq.results.txt"), "w").write("stale")
        sb.run_rule("dexseq", env_extra={"STUB_FAIL": "Rscript"}, expect_rc=7)
        check(not os.path.exists(res), "failed DEXSeq rerun left stale result")
        check(not os.path.exists(os.path.join(sb.root, "dexseq.results.txt")),
              "failed DEXSeq rerun left stale cwd temp")
        sb.run_rule("dexseq")
    finally:
        sb.cleanup()

    # stringtie2 + merge + featureCounts + DESeq2/DEXSeq featureCounts.
    sb = Sandbox(overrides={
        "protocol": "cDNA", "gtf": "test/fixtures/refs/mini.gtf",
        "gtf_base": "mini", "quantification_method": "stringtie2",
        "skip_fusion_analysis": True,
    })
    try:
        sb.run_rule("samplesheet_check")
        _seed_sorted_alignment(sb, gtf=True)
        sb.reset_log()
        sb.run_rule("stringtie2")
        for b in ("barcode01", "barcode02"):
            p = os.path.join(sb.root, "results/stringtie2/%s.stringtie.gtf" % b)
            check(os.path.getsize(p) > 0, "stringtie2 output missing for " + b)
        st = find_calls(sb, "stringtie")
        check(len(st) == 2 and all("-L" in c["argv"] and "-G" in c["argv"] for c in st),
              "stringtie2 flags -L/-G missing")
        stale = os.path.join(sb.root, "results/stringtie2/barcode01.stringtie.gtf")
        sb.run_rule("stringtie2", env_extra={"STUB_FAIL": "stringtie"}, expect_rc=7)
        check(not os.path.exists(stale), "failed stringtie2 rerun left stale GTF")
        sb.run_rule("stringtie2")

        sb.reset_log()
        sb.run_rule("stringtie_merge")
        merged = os.path.join(sb.root, "results/stringtie2/stringtie.merged.gtf")
        check(os.path.getsize(merged) > 0, "stringtie merged GTF missing")
        stm = find_calls(sb, "stringtie")
        check(stm and "--merge" in stm[0]["argv"] and "-G" in stm[0]["argv"],
              "stringtie --merge flags missing: %r" % (stm[0]["argv"] if stm else None))
        sb.run_rule("stringtie_merge", env_extra={"STUB_FAIL": "stringtie"}, expect_rc=7)
        check(not os.path.exists(merged), "failed stringtie_merge rerun left stale GTF")
        sb.run_rule("stringtie_merge")

        sb.reset_log()
        sb.run_rule("subread_featurecounts")
        for name in ("counts_gene.txt", "counts_gene.txt.summary",
                     "counts_transcript.txt", "counts_transcript.txt.summary"):
            p = os.path.join(sb.root, "results/stringtie2/featureCounts", name)
            check(os.path.getsize(p) > 0, "featureCounts output missing: " + name)
        fc = find_calls(sb, "featureCounts")
        check(len(fc) == 2, "expected 2 featureCounts calls")
        check("gene_id" in fc[0]["argv"] and "transcript_id" in fc[1]["argv"],
              "featureCounts gene/transcript flags missing: %r" % [c["argv"] for c in fc])
        check("--extraAttributes" in fc[1]["argv"],
              "featureCounts transcript call missing --extraAttributes")
        sb.run_rule("subread_featurecounts", env_extra={"STUB_FAIL": "featureCounts"},
                    expect_rc=7)
        check(not os.path.exists(os.path.join(
            sb.root, "results/stringtie2/featureCounts/counts_gene.txt")),
            "failed featureCounts rerun left stale counts")
        sb.run_rule("subread_featurecounts")

        sb.run_rule("deseq2_featurecounts")
        res = os.path.join(sb.root, "results/bambu/deseq2/deseq2.results.txt")
        check("log2FoldChange" in read(res), "DESeq2 featureCounts result missing")
        sb.run_rule("deseq2_featurecounts", env_extra={"STUB_FAIL": "Rscript"}, expect_rc=7)
        check(not os.path.exists(res), "failed deseq2_featurecounts left stale result")
        sb.run_rule("deseq2_featurecounts")

        sb.run_rule("dexseq_featurecounts")
        res = os.path.join(sb.root, "results/bambu/dexseq/dexseq.results.txt")
        check("padj" in read(res), "DEXSeq featureCounts result missing")
        sb.run_rule("dexseq_featurecounts", env_extra={"STUB_FAIL": "Rscript"}, expect_rc=7)
        check(not os.path.exists(res), "failed dexseq_featurecounts left stale result")
        sb.run_rule("dexseq_featurecounts")
    finally:
        sb.cleanup()


def test_modification_branches():
    samples = ("barcode01", "barcode02", "barcode03", "barcode04")
    sb = Sandbox(
        samples=list(samples),
        overrides={
            "input": "test/fixtures/samplesheet_two_conditions.csv",
            "protocol": "directRNA", "gtf": "test/fixtures/rna/mini_annotation.gtf",
            "gtf_base": "mini", "nanopolish_fast5": "fast5",
            "skip_modification_analysis": False, "skip_xpore": False,
            "skip_m6anet": False, "skip_fusion_analysis": True,
            "skip_quantification": True,
        },
    )
    try:
        sb.env["STUB_QCAT_BARCODES"] = ",".join(samples)
        os.makedirs(os.path.join(sb.root, "fast5"))
        open(os.path.join(sb.root, "fast5", "read.fast5"), "wb").write(b"fast5")
        sb.run_rule("samplesheet_check")
        _seed_sorted_alignment(sb, gtf=True)
        calls = find_calls(sb, "minimap2")
        align = [c for c in calls if "-d" not in c["argv"]]
        check(align and "splice" in align[0]["argv"] and "-k14" in align[0]["argv"]
              and "-uf" in align[0]["argv"],
              "minimap2 directRNA flags missing: %r" % (align[0]["argv"] if align else None))

        sb.reset_log()
        sb.run_rule("nanopolish_index_eventalign")
        for b in samples:
            summary = os.path.join(sb.root, "results/rna_modifications/nanopolish/%s_summary.txt" % b)
            ev = os.path.join(sb.root, "results/rna_modifications/nanopolish/%s_eventalign.txt" % b)
            check(os.path.getsize(summary) > 0 and os.path.getsize(ev) > 0,
                  "nanopolish outputs missing for " + b)
        npc = find_calls(sb, "nanopolish")
        check(sum(1 for c in npc if c["argv"][0] == "index") == len(samples)
              and sum(1 for c in npc if c["argv"][0] == "eventalign") == len(samples),
              "nanopolish index/eventalign calls missing: %r" % [c["argv"] for c in npc])
        check(all("--scale-events" in c["argv"] and "--signal-index" in c["argv"]
                  for c in npc if c["argv"][0] == "eventalign"),
              "nanopolish eventalign flags missing")
        stale_sum = os.path.join(sb.root,
                                 "results/rna_modifications/nanopolish/barcode01_summary.txt")
        sb.run_rule("nanopolish_index_eventalign",
                    env_extra={"STUB_FAIL": "nanopolish:index"}, expect_rc=7)
        check(not os.path.exists(stale_sum), "failed nanopolish rerun left stale summary")
        sb.run_rule("nanopolish_index_eventalign")

        sb.run_rule("xpore_dataprep")
        for b in samples:
            d = os.path.join(sb.root, "results/rna_modifications/xpore/dataprep", b)
            check(os.path.isfile(os.path.join(d, "dataprep.json")),
                  "xpore dataprep missing for " + b)
        stale_d = os.path.join(sb.root, "results/rna_modifications/xpore/dataprep/barcode01")
        sb.run_rule("xpore_dataprep", env_extra={"STUB_FAIL": "xpore:dataprep"},
                    expect_rc=7)
        check(not os.path.exists(stale_d), "failed xpore dataprep left stale dir")
        sb.run_rule("xpore_dataprep")

        sb.run_rule("xpore_diffmod")
        out_d = os.path.join(sb.root,
                             "results/rna_modifications/xpore/diffmod/diffmod_outputs")
        check(os.path.isfile(os.path.join(out_d, "diffmod.tsv")),
              "xpore diffmod output missing")
        seen = read(os.path.join(sb.root, "diffmod_config.seen"))
        check("control:" in seen and "treated:" in seen,
              "xpore diffmod config missing condition groups: %r" % seen)
        check("barcode01:" not in seen and "barcode02:" not in seen,
              "xpore diffmod config still uses barcode-only conditions: %r" % seen)
        for b in samples:
            check(b in seen, "xpore diffmod config missing sample %s: %r" % (b, seen))
        check("nanoseq" not in seen, "unexpected config noise")
        open(os.path.join(sb.root, "diffmod_config.yml"), "w").write("stale")
        sb.run_rule("xpore_diffmod", env_extra={"STUB_FAIL": "xpore:diffmod"},
                    expect_rc=7)
        check(not os.path.exists(out_d), "failed xpore diffmod left stale output")
        check(not os.path.exists(os.path.join(sb.root, "diffmod_config.yml")),
              "failed xpore diffmod left stale config")
        sb.run_rule("xpore_diffmod")

        sb.run_rule("m6anet_dataprep")
        for b in samples:
            d = os.path.join(sb.root, "results/rna_modifications/m6anet/dataprep", b)
            check(os.path.isfile(os.path.join(d, "data.json")),
                  "m6anet dataprep missing for " + b)
        stale_d = os.path.join(sb.root, "results/rna_modifications/m6anet/dataprep/barcode01")
        sb.run_rule("m6anet_dataprep", env_extra={"STUB_FAIL": "m6anet-dataprep"},
                    expect_rc=7)
        check(not os.path.exists(stale_d), "failed m6anet dataprep left stale dir")
        sb.run_rule("m6anet_dataprep")

        sb.run_rule("m6anet_inference")
        for b in samples:
            d = os.path.join(sb.root, "results/rna_modifications/m6anet/inference",
                             "%s_results" % b)
            check(os.path.isfile(os.path.join(d, "results.json")),
                  "m6anet inference missing for " + b)
        stale_d = os.path.join(sb.root, "results/rna_modifications/m6anet/inference",
                               "barcode01_results")
        sb.run_rule("m6anet_inference", env_extra={"STUB_FAIL": "m6anet-run_inference"},
                    expect_rc=7)
        check(not os.path.exists(stale_d), "failed m6anet inference left stale dir")
        sb.run_rule("m6anet_inference")
    finally:
        sb.cleanup()

def _dry_plan(sb, args):
    cmd = [sb.oxo, "dry-run", os.path.join(sb.root, "main.oxoflow"), "--json",
           "--samples", "first:1"] + list(args)
    proc = subprocess.run(cmd, cwd=sb.root, env=sb.env, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True)
    if proc.returncode != 0:
        raise RuntimeError("dry-run failed: %s" % proc.stderr[-2000:])
    d = json.loads(proc.stdout)
    return dict((p["name"], p["status"]) for p in d["plan"]), d


def _status(statuses, prefix):
    hits = [s for n, s in statuses.items()
            if n == prefix or n.startswith(prefix + "_cohort_")
            or n.startswith(prefix + "_samples_")]
    check(bool(hits), "no planned rule matching %r in %r" % (prefix, sorted(statuses)))
    return "run" if "run" in hits else ("skip" if hits else "missing")


def test_plan_gating():
    sb = Sandbox()
    try:
        base = {}
        d = None
        st, d = _dry_plan(sb, [])
        # Default path runs; gated branches are skipped.
        for pfx in ("samplesheet_check", "qcat", "nanoplot", "fastqc",
                    "samtools_faidx", "get_chrom_sizes", "minimap2_index",
                    "minimap2_align", "samtools_view", "samtools_sort",
                    "samtools_index", "samtools_stats", "samtools_idxstats",
                    "samtools_flagstat", "bedtools_genomecov",
                    "ucsc_bedgraphtobigwig", "dumpsoftwareversions", "multiqc"):
            check(_status(st, pfx) == "run", "default plan should run " + pfx)
        for pfx in ("gtf2bed", "graphmap2_index", "graphmap2_align",
                    "samtools_sort_index", "bam_rename", "bedtools_bamtobed",
                    "ucsc_bed12tobigbed", "medaka_variant", "medaka_bgzip_vcf",
                    "medaka_tabix_vcf", "deepvariant", "deepvariant_tabix_vcf",
                    "deepvariant_tabix_gvcf", "pepper_margin_deepvariant",
                    "sniffles", "sniffles_sort_vcf", "sniffles_tabix_vcf",
                    "cutesv", "cutesv_sort_vcf", "cutesv_tabix_vcf", "bambu",
                    "stringtie2", "stringtie_merge", "subread_featurecounts",
                    "deseq2", "deseq2_featurecounts", "dexseq",
                    "dexseq_featurecounts", "nanopolish_index_eventalign",
                    "xpore_dataprep", "xpore_diffmod", "m6anet_dataprep",
                    "m6anet_inference", "get_jaffal_ref", "jaffal_ref", "nanolyse"):
            check(_status(st, pfx) == "skip", "default plan should skip " + pfx)

        st, _ = _dry_plan(sb, ["--arg", "call_variants=true",
                              "--arg", "variant_caller=medaka",
                              "--arg", "structural_variant_caller=sniffles"])
        for pfx in ("medaka_variant", "medaka_bgzip_vcf", "medaka_tabix_vcf",
                    "samtools_sort_index", "sniffles", "sniffles_sort_vcf",
                    "sniffles_tabix_vcf"):
            check(_status(st, pfx) == "run", "medaka branch should run " + pfx)
        for pfx in ("deepvariant", "pepper_margin_deepvariant", "cutesv",
                    "samtools_sort", "samtools_index"):
            check(_status(st, pfx) == "skip", "medaka branch should skip " + pfx)

        st, _ = _dry_plan(sb, ["--arg", "call_variants=true",
                              "--arg", "variant_caller=deepvariant"])
        for pfx in ("deepvariant", "deepvariant_tabix_vcf", "deepvariant_tabix_gvcf"):
            check(_status(st, pfx) == "run", "deepvariant branch should run " + pfx)
        for pfx in ("medaka_variant", "pepper_margin_deepvariant"):
            check(_status(st, pfx) == "skip", "deepvariant branch should skip " + pfx)

        st, _ = _dry_plan(sb, ["--arg", "call_variants=true",
                              "--arg", "variant_caller=pepper_margin_deepvariant"])
        check(_status(st, "pepper_margin_deepvariant") == "run",
              "PEPPER branch should run")
        check(_status(st, "medaka_variant") == "skip"
              and _status(st, "deepvariant") == "skip",
              "PEPPER branch should skip medaka/deepvariant")

        st, _ = _dry_plan(sb, ["--arg", "call_variants=true",
                              "--arg", "structural_variant_caller=cutesv"])
        for pfx in ("cutesv", "cutesv_sort_vcf", "cutesv_tabix_vcf"):
            check(_status(st, pfx) == "run", "cutesv branch should run " + pfx)
        for pfx in ("sniffles", "sniffles_sort_vcf", "sniffles_tabix_vcf"):
            check(_status(st, pfx) == "skip", "cutesv branch should skip " + pfx)

        st, _ = _dry_plan(sb, ["--arg", "call_variants=true",
                              "--arg", "variant_caller=medaka",
                              "--arg", "skip_vc=true", "--arg", "skip_sv=true"])
        for pfx in ("medaka_variant", "deepvariant", "pepper_margin_deepvariant",
                    "sniffles", "cutesv"):
            check(_status(st, pfx) == "skip", "skip_vc/skip_sv should skip " + pfx)
        check(_status(st, "samtools_sort_index") == "run",
              "samtools_sort_index should run when call_variants=true")

        st, _ = _dry_plan(sb, ["--arg", "call_variants=true",
                              "--arg", "variant_caller=medaka",
                              "--arg", "protocol=cDNA"])
        for pfx in ("medaka_variant", "deepvariant", "pepper_margin_deepvariant",
                    "sniffles", "cutesv"):
            check(_status(st, pfx) == "skip", "non-DNA protocol should skip " + pfx)

        # Engine 0.37 dry-run preview treats optional="any" rules as
        # runnable only when at least one input exists on disk; materialize
        # the canonical qcat outputs so the user-supplied jaffal_ref branch
        # is planned consistently across engine versions.
        qdir = os.path.join(sb.root, "results/qcat/fastq")
        os.makedirs(qdir, exist_ok=True)
        for b in ("barcode01", "barcode02"):
            open(os.path.join(qdir, b + ".fastq.gz"), "wb").write(b"stub")
        st, _ = _dry_plan(sb, ["--arg", "protocol=cDNA"])
        for pfx in ("bambu", "deseq2", "dexseq", "jaffal_ref",
                    "get_jaffal_ref", "bedtools_bamtobed", "ucsc_bed12tobigbed"):
            check(_status(st, pfx) == "run", "cDNA default should run " + pfx)
        for pfx in ("stringtie2", "stringtie_merge", "subread_featurecounts",
                    "deseq2_featurecounts", "dexseq_featurecounts", "nanolyse",
                    "nanopolish_index_eventalign", "xpore_dataprep", "xpore_diffmod",
                    "m6anet_dataprep", "m6anet_inference"):
            check(_status(st, pfx) == "skip", "cDNA default should skip " + pfx)

        st, _ = _dry_plan(sb, ["--arg", "protocol=cDNA",
                              "--arg", "quantification_method=stringtie2"])
        for pfx in ("stringtie2", "stringtie_merge", "subread_featurecounts",
                    "deseq2_featurecounts", "dexseq_featurecounts"):
            check(_status(st, pfx) == "run", "stringtie2 branch should run " + pfx)
        for pfx in ("bambu", "deseq2", "dexseq"):
            check(_status(st, pfx) == "skip", "stringtie2 branch should skip " + pfx)

        st, _ = _dry_plan(sb, ["--arg", "protocol=cDNA",
                              "--arg", "skip_quantification=true"])
        for pfx in ("bambu", "stringtie2", "stringtie_merge",
                    "subread_featurecounts", "deseq2", "deseq2_featurecounts",
                    "dexseq", "dexseq_featurecounts"):
            check(_status(st, pfx) == "skip", "skip_quantification should skip " + pfx)

        st, _ = _dry_plan(sb, ["--arg", "protocol=cDNA",
                              "--arg", "skip_differential_analysis=true"])
        check(_status(st, "bambu") == "run",
              "skip_differential_analysis keeps bambu")
        for pfx in ("deseq2", "dexseq", "deseq2_featurecounts",
                    "dexseq_featurecounts"):
            check(_status(st, pfx) == "skip", "skip_differential should skip " + pfx)

        st, _ = _dry_plan(sb, ["--arg", "protocol=directRNA",
                              "--arg", "nanopolish_fast5=fast5"])
        for pfx in ("nanopolish_index_eventalign", "xpore_dataprep",
                    "xpore_diffmod", "m6anet_dataprep", "m6anet_inference"):
            check(_status(st, pfx) == "run", "directRNA fast5 should run " + pfx)
        st, _ = _dry_plan(sb, ["--arg", "protocol=directRNA"])
        for pfx in ("nanopolish_index_eventalign", "xpore_dataprep",
                    "xpore_diffmod", "m6anet_dataprep", "m6anet_inference"):
            check(_status(st, pfx) == "skip", "unset nanopolish_fast5 must skip " + pfx)
        st, _ = _dry_plan(sb, ["--arg", "protocol=directRNA",
                              "--arg", "nanopolish_fast5=fast5",
                              "--arg", "skip_modification_analysis=true"])
        for pfx in ("nanopolish_index_eventalign", "xpore_dataprep",
                    "xpore_diffmod", "m6anet_dataprep", "m6anet_inference"):
            check(_status(st, pfx) == "skip",
                  "skip_modification_analysis should skip " + pfx)

        st, _ = _dry_plan(sb, ["--arg", "protocol=cDNA",
                              "--arg", "skip_fusion_analysis=true"])
        check(_status(st, "get_jaffal_ref") == "skip"
              and _status(st, "jaffal_ref") == "skip",
              "skip_fusion_analysis should skip JAFFAL rules")
        st, _ = _dry_plan(sb, ["--arg", "protocol=cDNA",
                              "--arg", "jaffal_ref_dir=/tmp/jaffal-ref"])
        check(_status(st, "get_jaffal_ref") == "skip"
              and _status(st, "jaffal_ref") == "run",
              "user jaffal_ref_dir should skip download and run jaffal_ref")

        st, _ = _dry_plan(sb, ["--arg", "aligner=graphmap2"])
        check(_status(st, "graphmap2_index") == "run"
              and _status(st, "graphmap2_align") == "run",
              "graphmap2 aligner branch should run graphmap2 rules")
        check(_status(st, "minimap2_index") == "skip"
              and _status(st, "minimap2_align") == "skip",
              "graphmap2 aligner should skip minimap2 rules")

        st, _ = _dry_plan(sb, ["--arg", "skip_alignment=true",
                              "--arg", "sample_bams=a.bam,b.bam",
                              "--arg", "bam_suffix=.bam"])
        check(_status(st, "bam_rename") == "run",
              "skip_alignment + sample_bams should run bam_rename")
        for pfx in ("minimap2_align", "samtools_view", "samtools_sort",
                    "samtools_index", "samtools_stats", "samtools_idxstats",
                    "samtools_flagstat", "bedtools_genomecov",
                    "ucsc_bedgraphtobigwig", "bedtools_bamtobed",
                    "ucsc_bed12tobigbed"):
            check(_status(st, pfx) == "skip",
                  "skip_alignment should skip " + pfx)
        st, _ = _dry_plan(sb, ["--arg", "skip_alignment=true"])
        check(_status(st, "bam_rename") == "skip",
              "skip_alignment without sample_bams must skip bam_rename")

        st, _ = _dry_plan(sb, ["--arg", "skip_qc=true"])
        check(_status(st, "nanoplot") == "skip"
              and _status(st, "fastqc") == "skip",
              "skip_qc should skip NanoPlot and FastQC")
        check(_status(st, "multiqc") == "run",
              "skip_qc alone must not skip MultiQC (use skip_multiqc)")
        st, _ = _dry_plan(sb, ["--arg", "skip_multiqc=true"])
        check(_status(st, "multiqc") == "skip", "skip_multiqc should skip multiqc")
        check(_status(st, "nanoplot") == "run" and _status(st, "fastqc") == "run",
              "skip_multiqc alone must not skip NanoPlot/FastQC")
        st, _ = _dry_plan(sb, ["--arg", "skip_bigwig=true"])
        check(_status(st, "bedtools_genomecov") == "skip"
              and _status(st, "ucsc_bedgraphtobigwig") == "skip",
              "skip_bigwig should skip bigWig track")
        st, _ = _dry_plan(sb, ["--arg", "skip_bigbed=true",
                              "--arg", "protocol=cDNA"])
        check(_status(st, "bedtools_bamtobed") == "skip"
              and _status(st, "ucsc_bed12tobigbed") == "skip",
              "skip_bigbed should skip bigBed track")
        st, _ = _dry_plan(sb, ["--arg", "skip_demultiplexing=true"])
        check(_status(st, "qcat") == "skip",
              "skip_demultiplexing should skip qcat")
        st, _ = _dry_plan(sb, ["--arg", "gtf=test/fixtures/refs/mini.gtf",
                              "--arg", "gtf_base=mini"])
        check(_status(st, "gtf2bed") == "run",
              "gtf set should run gtf2bed")
    finally:
        sb.cleanup()


def main():
    for name, fn in [
        ("default DNA path (all default-on rules)", test_default_path),
        ("SV bcftools sort compression + tabix rerun", test_sv_sort_tabix),
        ("bam_rename per-sample links + rerun", test_bam_rename),
        ("nanolyse per-sample log + warning + stale", test_nanolyse),
        ("jaffal_ref scratch/lock/extraction/output mapping", test_jaffal_ref),
        ("graphmap2 + genomic BigBed branches", test_graphmap2_and_bigbed),
        ("medaka + DeepVariant + PEPPER branches", test_variant_callers),
        ("cuteSV branch (scratch isolation + sort/tabix)", test_cutesv_branch),
        ("quantification + differential branches", test_quantification_branches),
        ("RNA modification branches", test_modification_branches),
        ("engine plan gating across all branches", test_plan_gating),
    ]:
        run_test(name, fn)
    scope = set(json.load(open(os.path.join(ROOT, "metadata.json")))["scope"])
    missing = sorted(scope - EXECUTED_RULES)
    check(not missing, "rules never executed by shell tests: %r" % missing)
    if FAILURES:
        print("branch tests FAILED (%d):" % len(FAILURES))
        for f in FAILURES:
            print("  - " + f)
        sys.exit(1)
    print("branch tests PASS (%d/%d rules executed + plan gates)"
          % (len(EXECUTED_RULES & scope), len(scope)))


if __name__ == "__main__":
    main()
