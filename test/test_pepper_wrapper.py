#!/usr/bin/env python3
"""Offline failure-injection tests for the PEPPER wrapper.

Runs the wrapper with fake stage tools; no real alignments/models/tools are
used. Verifies strict failure propagation, stale-output cleanup under rerun
and shell-metacharacter rejection.
"""
import gzip
import importlib.util
import json
import os
import shutil
import stat
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WRAPPER = os.path.join(
    ROOT, "envs", "_tools", "pepper_r0_8", "pepper_r0_8",
    "run_pepper_margin_deepvariant.py",
)

FAKE_PEPPER_VARIANT = r'''#!/usr/bin/env python3
import gzip, json, os, sys
log = os.environ.get("FAKE_CALL_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["pepper_variant"] + sys.argv[1:]) + "\n")
absent = os.environ.get("FAKE_EXPECT_ABSENT")
if absent and os.path.exists(absent):
    sys.exit(42)
if os.environ.get("FAKE_PEPPER_FAIL"):
    sys.exit(3)
args = sys.argv[1:]
if args and args[0] == "call_variant":
    pdir = args[args.index("-o") + 1]
    os.makedirs(pdir, exist_ok=True)
    names = [
        "PEPPER_VARIANT_FULL.vcf.gz",
        "PEPPER_VARIANT_FULL.vcf.gz.tbi",
        "PEPPER_VARIANT_OUTPUT_PEPPER.vcf.gz",
        "PEPPER_VARIANT_OUTPUT_PEPPER.vcf.gz.tbi",
        "PEPPER_VARIANT_OUTPUT_VARIANT_CALLING.vcf.gz",
        "PEPPER_VARIANT_OUTPUT_VARIANT_CALLING.vcf.gz.tbi",
        "PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_SNPs.vcf.gz",
        "PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_SNPs.vcf.gz.tbi",
        "PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_INDEL.vcf.gz",
        "PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_INDEL.vcf.gz.tbi",
    ]
    for name in names:
        path = os.path.join(pdir, name)
        if name.endswith(".vcf.gz"):
            with gzip.open(path, "wt") as fh:
                fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\nchr1\t10\t.\nchr2\t20\t.\n")
        else:
            open(path, "wb").write(b"idx")
elif args and args[0] == "merge_variants":
    out = args[args.index("-o") + 1]
    os.makedirs(out, exist_ok=True)
    with gzip.open(os.path.join(out, "PEPPER_MARGIN_DEEPVARIANT_OUTPUT.vcf.gz"), "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\nchr1\t10\t.\n")
    open(os.path.join(out, "PEPPER_MARGIN_DEEPVARIANT_OUTPUT.vcf.gz.tbi"), "wb").write(b"idx")
else:
    sys.exit(4)
'''

FAKE_MARGIN = r'''#!/usr/bin/env python3
import json, os, sys
log = os.environ.get("FAKE_CALL_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["margin"] + sys.argv[1:]) + "\n")
absent = os.environ.get("FAKE_EXPECT_ABSENT")
if absent and os.path.exists(absent):
    sys.exit(42)
args = sys.argv[1:]
out = args[args.index("-o") + 1]
if "-V" in args:
    open(out + ".haplotagged.bam", "wb").write(b"bam")
else:
    open(out + ".phased.vcf", "wt").write("##fileformat=VCFv4.2\n")
'''

FAKE_SAMTOOLS = r'''#!/usr/bin/env python3
import json, os, sys
log = os.environ.get("FAKE_CALL_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["samtools"] + sys.argv[1:]) + "\n")
bam = sys.argv[-1]
open(bam + ".bai", "wb").write(b"bai")
'''

FAKE_DEEPVARIANT = r'''#!/usr/bin/env python3
import gzip, json, os, sys
log = os.environ.get("FAKE_CALL_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["run_deepvariant"] + sys.argv[1:]) + "\n")
for arg in sys.argv[1:]:
    if arg.startswith("--output_vcf="):
        path = arg.split("=", 1)[1]
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with gzip.open(path, "wt") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\n")
    if arg.startswith("--output_gvcf="):
        path = arg.split("=", 1)[1]
        with gzip.open(path, "wt") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\n")
    if arg.startswith("--intermediate_results_dir="):
        path = arg.split("=", 1)[1]
        absent = os.environ.get("FAKE_EXPECT_ABSENT_DV")
        if absent and os.path.exists(absent):
            sys.exit(43)
        os.makedirs(path, exist_ok=True)
        open(os.path.join(path, "fake.tmp"), "w").write("x")
'''

FAKE_REPORT = r'''#!/usr/bin/env python3
import json, os, sys
log = os.environ.get("FAKE_CALL_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["vcf_stats_report"] + sys.argv[1:]) + "\n")
args = sys.argv[1:]
base = args[args.index("--outfile_base") + 1]
open(base + ".visual_report.html", "w").write("<html></html>")
'''

FAKE_BGZIP = r'''#!/usr/bin/env python3
import gzip, os, sys
src = sys.argv[-1]
with open(src, "rb") as fh:
    data = fh.read()
with gzip.open(src + ".gz", "wb") as fh:
    fh.write(data)
os.remove(src)
'''

FAKE_TABIX = r'''#!/usr/bin/env python3
import sys
open(sys.argv[-1] + ".tbi", "wb").write(b"tbi")
'''

FAKES = {
    "pepper_variant": FAKE_PEPPER_VARIANT,
    "margin": FAKE_MARGIN,
    "samtools": FAKE_SAMTOOLS,
    "run_deepvariant": FAKE_DEEPVARIANT,
    "vcf_stats_report": FAKE_REPORT,
    "bgzip": FAKE_BGZIP,
    "tabix": FAKE_TABIX,
}


def write_fakes(bin_dir):
    os.makedirs(bin_dir, exist_ok=True)
    for name, body in FAKES.items():
        path = os.path.join(bin_dir, name)
        with open(path, "w") as fh:
            fh.write(body)
        os.chmod(path, 0o755)


def load_wrapper():
    spec = importlib.util.spec_from_file_location("pepper_wrapper_under_test", WRAPPER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def create_models(base):
    data = os.path.join(base, "data")
    os.makedirs(os.path.join(data, "pepper_models"), exist_ok=True)
    os.makedirs(os.path.join(data, "margin", "params", "phase"), exist_ok=True)
    os.makedirs(os.path.join(data, "dv_models", "ont_deepvariant_vc"), exist_ok=True)
    paths = {
        "pepper": os.path.join(data, "pepper_models", "r9.pkl"),
        "hap": os.path.join(data, "margin", "params", "phase", "hap.json"),
        "phase": os.path.join(data, "margin", "params", "phase", "phase.json"),
        "snp": os.path.join(data, "dv_models", "ont_deepvariant_vc", "snp"),
        "indel": os.path.join(data, "dv_models", "ont_deepvariant_vc", "indel"),
    }
    for key in ("pepper", "hap", "phase"):
        open(paths[key], "w").write("model")
    for key in ("snp", "indel"):
        for suffix in (".data-00000-of-00001", ".index", ".meta"):
            open(paths[key] + suffix, "w").write("ckpt")
    return paths


def make_inputs(base):
    bam = os.path.join(base, "input.bam")
    fasta = os.path.join(base, "ref.fa")
    open(bam, "wb").write(b"bam")
    open(fasta, "w").write(">chr1\nA\n")
    return bam, fasta


def run_wrapper(mod, argv):
    old = sys.argv
    sys.argv = [WRAPPER] + argv
    try:
        mod.main()
        return 0
    except SystemExit as exc:
        return exc.code if isinstance(exc.code, int) else 1
    finally:
        sys.argv = old


def main():
    with tempfile.TemporaryDirectory(prefix="oxo-pepper-wrapper-test-") as tmp:
        fake_bin = os.path.join(tmp, "bin")
        write_fakes(fake_bin)
        models = create_models(tmp)
        bam, fasta = make_inputs(tmp)
        call_log = os.path.join(tmp, "calls.jsonl")
        os.environ["FAKE_CALL_LOG"] = call_log

        mod = load_wrapper()
        mod._BIN_DIR = fake_bin
        mod.ModelPaths.PEPPER_MODEL_VARIANT_CALL_ONT_R9_GUPPY5_SUP = models["pepper"]
        mod.ModelPaths.MARGIN_HAPLOTAG_ONT = models["hap"]
        mod.ModelPaths.MARGIN_PHASE_MODEL_ONT = models["phase"]
        mod.ModelPaths.DEEPVARIANT_MODEL_VARIANT_CALL_ONT_R9_GUPPY5_SUP_SNP = models["snp"]
        mod.ModelPaths.DEEPVARIANT_MODEL_VARIANT_CALL_ONT_R9_GUPPY5_SUP_INDEL = models["indel"]

        out = os.path.join(tmp, "out")
        stale = os.path.join(out, "intermediate_files", "STALE.txt")
        stale_dv = os.path.join(out, "dv_intermediate_outputs", "STALE_DV")
        os.makedirs(os.path.dirname(stale), exist_ok=True)
        open(stale, "w").write("stale")
        os.makedirs(os.path.dirname(stale_dv), exist_ok=True)
        open(stale_dv, "w").write("stale")
        os.makedirs(os.path.join(out, "pepper"), exist_ok=True)
        open(os.path.join(out, "pepper", "STALE"), "w").write("stale")
        open(os.path.join(out, "Sample.vcf.gz"), "w").write("stale final")
        os.environ["FAKE_EXPECT_ABSENT"] = stale
        os.environ["FAKE_EXPECT_ABSENT_DV"] = stale_dv
        argv = [
            "call_variant", "-b", bam, "-f", fasta, "-o", out, "-t", "2",
            "-p", "Sample", "-s", "Sample", "--ont_r9_guppy5_sup", "--phased_output",
        ]
        rc = run_wrapper(mod, argv)
        assert rc == 0, "expected successful wrapper run, got %r" % rc
        for rel in (
            "Sample.vcf.gz", "Sample.vcf.gz.tbi", "Sample.visual_report.html",
            "Sample.phased.vcf.gz", "Sample.phased.vcf.gz.tbi",
            "intermediate_files/PEPPER_VARIANT_FULL.vcf.gz",
        ):
            path = os.path.join(out, rel)
            assert os.path.isfile(path) and os.path.getsize(path) > 0, "missing %s" % rel
        assert not os.path.exists(stale), "stale intermediate marker survived"
        assert not os.path.exists(stale_dv), "stale DeepVariant intermediate marker survived"
        assert not os.path.exists(os.path.join(out, "dv_intermediate_outputs")), \
            "DeepVariant intermediate directory was not cleaned"
        assert not os.path.exists(os.path.join(out, "intermediate_files", "PHASED.PEPPER_MARGIN.haplotagged.bam")), \
            "intermediate margin BAM was not removed"
        calls = [json.loads(line) for line in open(call_log)]
        names = [c[0] for c in calls]
        assert names [:1] == ["pepper_variant"], calls
        assert "margin" in names and "run_deepvariant" in names and "vcf_stats_report" in names, names
        dv_calls = [c for c in calls if c[0] == "run_deepvariant"]
        assert len(dv_calls) == 2, dv_calls
        assert any("alt_aligned_pileup=none" in " ".join(c) for c in dv_calls), dv_calls
        assert any("alt_aligned_pileup=rows" in " ".join(c) for c in dv_calls), dv_calls
        merge_calls = [c for c in calls if c[0] == "pepper_variant" and c[1] == "merge_variants"]
        assert len(merge_calls) == 1 and "-vds" in merge_calls[0] and "-vdi" in merge_calls[0], merge_calls

        # Rerun failure injection: stale outputs exist, the first stage fails.
        open(stale, "w").write("stale")
        open(os.path.join(out, "Sample.vcf.gz"), "w").write("stale final")
        os.environ["FAKE_EXPECT_ABSENT"] = stale
        os.environ["FAKE_PEPPER_FAIL"] = "1"
        open(call_log, "w").close()
        rc = run_wrapper(mod, argv)
        assert rc != 0, "wrapper returned success when PEPPER failed"
        assert not os.path.exists(stale), "stale intermediate was not cleared before failure"
        assert not os.path.exists(os.path.join(out, "Sample.vcf.gz")), \
            "stale final VCF survived a failed rerun"
        calls = [json.loads(line) for line in open(call_log)]
        assert [c[0] for c in calls] == ["pepper_variant"], calls
        del os.environ["FAKE_PEPPER_FAIL"]

        # Shell metacharacters in sample names and unsupported profiles fail closed.
        open(call_log, "w").close()
        bad_argv = list(argv)
        bad_argv[bad_argv.index("-s") + 1] = "bad;touch"
        rc = run_wrapper(mod, bad_argv)
        assert rc != 0 and open(call_log).read() == "", "unsafe sample name was not rejected"
        r10_argv = list(argv)
        r10_argv[r10_argv.index("--ont_r9_guppy5_sup")] = "--ont_r10_q20"
        rc = run_wrapper(mod, r10_argv)
        assert rc != 0, "R10 profile must fail clearly (no staged R10 models)"
        assert open(call_log).read() == "", "R10 request should not launch tools"

        for key in ("FAKE_CALL_LOG", "FAKE_EXPECT_ABSENT", "FAKE_EXPECT_ABSENT_DV"):
            os.environ.pop(key, None)
    print("PEPPER wrapper tests PASS")


if __name__ == "__main__":
    main()
