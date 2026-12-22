#!/usr/bin/env python3
"""Optional real-tool integration checks (not invoked by test/run.sh/CI).

Run on any host with the pinned envs present, with the same OXO engine and
PATH setup used by test/run.sh. Each check uses a real tool from an existing
conda env and a deterministic tiny fixture; when a tool/env is absent the
check is reported SKIP rather than silently passed. Coverage is limited to:
real bcftools/tabix on Sniffles/cuteSV sort+tabix and medaka bgzip/tabix,
real NanoLyse on the checked-in lambda fixture, real bpipe + tar extraction
for the JAFFAL shell with a fake Groovy, and a PEPPER wrapper --help smoke.
It does NOT execute the full medaka, Sniffles/cuteSV, quantification/DE,
modification or JAFFAL algorithms. No environments are built or rebuilt here.
"""
import gzip
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile

from branch_harness import Sandbox, find_oxo


def which_candidate(paths):
    for p in paths:
        if not p:
            continue
        p = os.path.expanduser(p)
        if os.path.isfile(p) and os.access(p, os.X_OK):
            return p
    return None


def find_dir(paths):
    for p in paths:
        if not p:
            continue
        p = os.path.expanduser(p)
        if os.path.isdir(p):
            return p
    return None


def find_bin(subpath, env_var=None):
    cands = []
    if env_var:
        cands.append(os.environ.get(env_var, ""))
    cands.append(os.path.join("~/.conda/envs", subpath))
    return which_candidate(cands)


def base_path():
    # Keep system tools but drop the harness stub dir if inherited.
    return os.environ.get("PATH", "/usr/bin:/bin")


def real_path(*bins):
    parts = [b for b in bins if b]
    return os.pathsep.join(parts + [base_path()])


def make_vcf(path, unsorted=False):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        if unsorted:
            fh.write("chr1\t30\t.\tA\tT\t.\t.\t.\nchr1\t10\t.\tC\tG\t.\t.\t.\n")
        else:
            fh.write("chr1\t10\t.\tC\tG\t.\t.\t.\nchr1\t30\t.\tA\tT\t.\t.\t.\n")


def check_real_bcftools_tabix(executed):
    bcftools = find_bin("bcftools-4a25fe95/bin/bcftools", "REAL_BCFTOOLS")
    tabix = find_bin("tabix-4801bf4e/bin/tabix", "REAL_TABIX")
    bgzip = find_bin("tabix-4801bf4e/bin/bgzip", "REAL_BGZIP")
    if not bcftools or not tabix:
        print("SKIP real bcftools/tabix sort (envs not found)")
        return
    bc_bin = os.path.dirname(bcftools)
    tb_bin = os.path.dirname(tabix)
    print("==> real bcftools/tabix sort+index (%s, %s)" % (bcftools, tabix))
    for kind, rule_sort, rule_tabix, raw_suffix in (
        ("sniffles", "sniffles_sort_vcf", "sniffles_tabix_vcf", "_sniffles.vcf"),
        ("cutesv", "cutesv_sort_vcf", "cutesv_tabix_vcf", "_cuteSV.vcf"),
    ):
        sb = Sandbox()
        try:
            env = {"PATH": real_path(bc_bin, tb_bin)}
            for b in ("barcode01", "barcode02"):
                make_vcf(os.path.join(
                    sb.root, "results/variant_calling/%s/%s%s" % (kind, b, raw_suffix)),
                    unsorted=True)
            sb.run_rule(rule_sort, env_extra=env)
            for b in ("barcode01", "barcode02"):
                p = os.path.join(sb.root, "results/variant_calling/%s/%s.vcf.gz" % (kind, b))
                raw = open(p, "rb").read()
                assert raw[:2] == b"\x1f\x8b", "%s %s not compressed" % (kind, b)
                with gzip.open(p, "rt") as fh:
                    txt = fh.read()
                recs = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
                pos = [int(ln.split("\t")[1]) for ln in recs]
                assert pos == sorted(pos) == [10, 30], "%s positions %r" % (kind, pos)
                assert "##fileformat=VCFv4.2" in txt
            # Stale-index rerun with real tabix (-f contract).
            tbi = os.path.join(sb.root, "results/variant_calling/%s/barcode01.vcf.gz.tbi" % kind)
            open(tbi, "w").write("stale")
            sb.run_rule(rule_tabix, env_extra=env)
            assert os.path.getsize(tbi) > 0
            q = subprocess.run([tabix, "-l", tbi[:-4]], stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, universal_newlines=True)
            assert q.returncode == 0 and "chr1" in q.stdout, (
                "real tabix query failed: %s" % q.stderr)
            print("  PASS %s sort/tabix (BGZF, numeric POS sorted, tabix -f rerun)" % kind)
            executed.append("bcftools/tabix " + kind)
        finally:
            sb.cleanup()
    # Real medaka_bgzip_vcf + medaka_tabix_vcf on a tiny VCF.
    if bgzip:
        sb = Sandbox()
        try:
            env = {"PATH": real_path(os.path.dirname(bgzip), tb_bin)}
            for b in ("barcode01", "barcode02"):
                p = os.path.join(sb.root, "results/variant_calling/medaka_variant/%s/round_1.vcf" % b)
                os.makedirs(os.path.dirname(p), exist_ok=True)
                make_vcf(p)
            sb.run_rule("medaka_bgzip_vcf", env_extra=env)
            sb.run_rule("medaka_tabix_vcf", env_extra=env)
            print("  PASS medaka bgzip/tabix")
            executed.append("bgzip/tabix medaka")
        finally:
            sb.cleanup()


def check_real_nanolyse(executed):
    nl = find_bin("nanolyse-1cd6e195/bin/NanoLyse", "REAL_NANOLYSE")
    if not nl:
        print("SKIP real NanoLyse (env not found)")
        return
    print("==> real NanoLyse output-only branch (%s)" % nl)
    sb = Sandbox(overrides={"run_nanolyse": True})
    try:
        env = {"PATH": real_path(os.path.dirname(nl))}
        for b in ("barcode01", "barcode02"):
            dst = os.path.join(sb.root, "results/qcat/fastq/%s.fastq.gz" % b)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy(os.path.join(sb.root, "test/fixtures/raw/sample.fastq.gz"), dst)
        res = sb.run_rule("nanolyse", env_extra=env)
        assert all("output-only" in r.stderr for r in res), "warning missing"
        assert not os.path.exists(os.path.join(sb.root, "NanoLyse.log")), \
            "real NanoLyse left shared NanoLyse.log"
        for b in ("barcode01", "barcode02"):
            p = os.path.join(sb.root, "results/nanolyse/%s.fastq.gz" % b)
            with gzip.open(p, "rt") as fh:
                text = fh.read()
            assert text.startswith("@"), "empty/invalid cleaned fastq for " + b
            log = open(os.path.join(
                sb.root, "results/nanolyse/%s.nanolyse.log" % b)).read()
            assert "NanoLyse" in log
        print("  PASS real NanoLyse cleaned fastqs + per-sample logs + no shared log")
        executed.append("NanoLyse")
    finally:
        sb.cleanup()


def make_jaffal_groovy(path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(
            'write_results = {\n'
            '    produce("jaffa_results.fasta") {\n'
            '        exec "echo \'>barcode_fusion\' > jaffa_results.fasta; '
            'echo \'ACGT\' >> jaffa_results.fasta; '
            'echo \'sample,fusion\' > jaffa_results.csv; '
            'echo \'barcode01,barcode_fusion\' >> jaffa_results.csv"\n'
            '    }\n'
            '}\n'
            'run { write_results }\n'
        )


def make_tar_gz(path, members):
    with tarfile.open(path, "w:gz") as tf:
        for name, data in members:
            raw = data.encode("utf-8")
            info = tarfile.TarInfo(name)
            info.size = len(raw)
            info.mode = 0o644
            tf.addfile(info, __import__("io").BytesIO(raw))


def check_real_bpipe_jaffal(executed):
    jaffa_bin = find_dir([os.environ.get("REAL_JAFFA_BIN", ""),
                          "~/.conda/envs/jaffa-c1eb9d65/bin"])
    if not jaffa_bin or not os.path.isfile(os.path.join(jaffa_bin, "bpipe")):
        print("SKIP real bpipe/JAFFAL (env not found)")
        return
    # bpipe needs Java 11 from the env bin ahead of system Java 8.
    print("==> real bpipe JAFFAL shell execution (%s)" % jaffa_bin)
    sb = Sandbox(overrides={
        "protocol": "cDNA", "skip_fusion_analysis": False,
        "jaffal_ref_dir": "ref.tar.gz",
    })
    try:
        arch = os.path.join(sb.root, "ref.tar.gz")
        with tempfile.TemporaryDirectory() as td:
            groovy = os.path.join(td, "JAFFAL.groovy")
            make_jaffal_groovy(groovy)
            make_tar_gz(arch, [("for_jaffal/JAFFAL.groovy", open(groovy).read())])
        # Real qcat fastq inputs need only be valid gzip FASTQ for bpipe.
        for b in ("barcode01", "barcode02"):
            dst = os.path.join(sb.root, "results/qcat/fastq/%s.fastq.gz" % b)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy(os.path.join(sb.root, "test/fixtures/raw/sample.fastq.gz"), dst)
        env = {"PATH": real_path(jaffa_bin)}
        res = sb.run_rule("jaffal_ref", env_extra=env, instances=[0], timeout=180)
        assert os.path.isfile(os.path.join(
            sb.root, "results/jaffal/for_jaffal/JAFFAL.groovy")), "real tar extraction failed"
        assert os.path.isfile(os.path.join(
            sb.root, "results/jaffal/barcode01.fasta")), "sample-named fasta missing"
        assert "barcode_fusion" in open(os.path.join(
            sb.root, "results/jaffal/barcode01.fasta")).read()
        assert os.path.isfile(os.path.join(
            sb.root, "results/jaffal/barcode01.csv")), "sample-named csv missing"
        assert not os.path.exists(os.path.join(sb.root, "jaffa_results.fasta")), \
            "bpipe wrote outputs into shared repo cwd"
        print("  PASS real bpipe + real tar extraction + per-sample scratch/output mapping")
        executed.append("bpipe/JAFFAL shell")
    finally:
        sb.cleanup()


def check_real_pepper_smoke(executed):
    pep_bin = find_dir([os.environ.get("REAL_PEPPER_BIN", ""),
                        "~/.conda/envs/pepper-06fa6ecb/bin"])
    wrapper = os.path.join(pep_bin, "run_pepper_margin_deepvariant") if pep_bin else None
    if not wrapper or not os.path.isfile(wrapper):
        print("SKIP PEPPER env smoke (pepper-06fa6ecb not found)")
        return
    print("==> real PEPPER env smoke (%s)" % wrapper)
    env = os.environ.copy()
    env["PATH"] = real_path(pep_bin)
    proc = subprocess.run([wrapper, "--help"], env=env, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True, timeout=120)
    assert proc.returncode == 0, "PEPPER wrapper --help rc=%s: %s" % (
        proc.returncode, proc.stderr[-1000:])
    assert "call_variant" in proc.stdout or "usage" in proc.stdout.lower(), \
        "PEPPER wrapper --help produced no usage"
    print("  PASS PEPPER env wrapper --help")
    executed.append("PEPPER env smoke")
    print("NOTE: full PEPPER call_variant ran only with boundary stubs in "
          "test_branch_rules.py (heavy model/tool run not repeated here).")


def main():
    executed = []
    failures = []
    for name, fn in [
        ("real bcftools/tabix", check_real_bcftools_tabix),
        ("real NanoLyse", check_real_nanolyse),
        ("real bpipe/JAFFAL", check_real_bpipe_jaffal),
        ("PEPPER env smoke", check_real_pepper_smoke),
    ]:
        try:
            fn(executed)
        except Exception as exc:
            failures.append("%s: %r" % (name, exc))
            print("  FAIL %s: %r" % (name, exc))
    if failures:
        print("real-tool tests FAILED:")
        for f in failures:
            print("  - " + f)
        return 1
    if not executed:
        print("real-tool tests: SKIP (no pinned envs found on this host)")
    else:
        print("real-tool tests PASS (%d executed: %s)" % (len(executed), ", ".join(executed)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
