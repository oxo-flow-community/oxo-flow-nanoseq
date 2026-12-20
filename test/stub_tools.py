#!/usr/bin/env python3
"""Deterministic boundary stubs for the nanoseq rule-shell test harness.

The harness puts symlinks named after each bioinformatics tool on PATH.
Each invocation records argv/cwd in $STUB_LOG, fails when $STUB_FAIL names the
tool (or tool:subcommand), and otherwise writes the minimal outputs the real
tool is contracted to produce.  The stubs model boundary contracts (BGZF
compression for tabix, -f for existing indexes, tabix work dirs, ...), not
the upstream scientific algorithms.
"""
import gzip
import io
import json
import os
import sys

TOOL = os.path.basename(sys.argv[0])
ARGS = sys.argv[1:]


def log_call():
    path = os.environ.get("STUB_LOG")
    if path:
        rec = {"tool": TOOL, "argv": ARGS, "cwd": os.getcwd()}
        with open(path, "a") as fh:
            fh.write(json.dumps(rec) + "\n")


def subcommand():
    if not ARGS:
        return ""
    if TOOL in ("samtools", "bcftools", "bedtools", "nanopolish", "xpore"):
        return ARGS[0]
    return ARGS[0]


def should_fail():
    spec = os.environ.get("STUB_FAIL", "")
    if not spec:
        return False
    sub = subcommand()
    names = {
        TOOL,
        TOOL + ":" + sub,
    }
    if sub and TOOL in ("samtools", "bcftools", "bedtools", "nanopolish", "xpore"):
        names.add(TOOL + ":" + sub)
    if len(ARGS) > 1:
        names.add(TOOL + ":" + ARGS[1])
    for token in spec.split(","):
        if token.strip() in names:
            return True
    return False


def write_file(path, data):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    if isinstance(data, bytes):
        with open(path, "wb") as fh:
            fh.write(data)
    else:
        with open(path, "w") as fh:
            fh.write(data)


def read_file(path):
    with open(path, "rb") as fh:
        return fh.read()


def gzip_bytes(data):
    if isinstance(data, str):
        data = data.encode("utf-8")
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0, filename="") as gz:
        gz.write(data)
    return buf.getvalue()


def ungzip_bytes(data):
    with gzip.GzipFile(fileobj=io.BytesIO(data), mode="rb") as gz:
        return gz.read().decode("utf-8")


def flag_value(flags, names, default=None):
    for i, arg in enumerate(ARGS):
        for name in names:
            if arg == name and i + 1 < len(ARGS):
                return ARGS[i + 1]
            if name.startswith("--") and arg.startswith(name + "="):
                return arg.split("=", 1)[1]
    return default


def flag_present(flags):
    for arg in ARGS:
        for flag in flags:
            if arg == flag or arg.startswith(flag + "="):
                return True
    return False


def vcf_text(records, contig=True):
    lines = ["##fileformat=VCFv4.2"]
    if contig:
        lines.append("##contig=<ID=chr1,length=1000>")
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    for rec in records:
        lines.append(rec)
    return "\n".join(lines) + "\n"


def parse_vcf_data(text):
    return [ln for ln in text.splitlines() if ln and not ln.startswith("#")]


def fasta_lengths(path):
    names, lengths, cur, seq = [], [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    names.append(cur)
                    lengths.append(len("".join(seq)))
                cur = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
    if cur is not None:
        names.append(cur)
        lengths.append(len("".join(seq)))
    return list(zip(names, lengths))


def do_tool():
    if TOOL == "qcat":
        bdir = flag_value(ARGS, ["-b"], ".")
        os.makedirs(bdir, exist_ok=True)
        barcodes = os.environ.get("STUB_QCAT_BARCODES", "barcode01,barcode02").split(",")
        for b in barcodes:
            body = "@%s_read\nACGTACGT\n+\nIIIIIIII\n" % b
            if os.environ.get("STUB_QCAT_GZ") == "1":
                write_file(os.path.join(bdir, b + ".fastq.gz"), gzip_bytes(body))
            else:
                write_file(os.path.join(bdir, b + ".fastq"), body)

    elif TOOL == "NanoPlot":
        odir = flag_value(ARGS, ["-o"], ".")
        os.makedirs(odir, exist_ok=True)
        write_file(os.path.join(odir, "NanoPlot-report.html"),
                   "<html>NanoPlot reads=60</html>\n")
        write_file(os.path.join(odir, "NanoPlot_2026-12-18_00-00-00.log"),
                   "NanoPlot log: mean read length 8, reads 60\n")

    elif TOOL == "fastqc":
        src = ARGS[-1]
        if not os.path.isfile(src):
            sys.stderr.write("fastqc stub: input not found: %s\n" % src)
            return 2
        base = os.path.basename(src)
        for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
            if base.endswith(suffix):
                base = base[:-len(suffix)]
                break
        write_file(base + "_fastqc.html", "<html>Total Sequences\t60</html>\n")
        write_file(base + "_fastqc.zip", b"PK\x03\x04fake-fastqc-zip")

    elif TOOL == "samtools":
        sub = ARGS[0] if ARGS else ""
        if sub == "faidx":
            path = ARGS[-1]
            rows = []
            for name, length in fasta_lengths(path):
                rows.append("%s\t%d\t0\t0\t0\n" % (name, length))
            write_file(path + ".fai", "".join(rows))
        elif sub == "view":
            out = flag_value(ARGS, ["-o"])
            write_file(out, b"FAKEBAM\n#reads=60\n")
        elif sub == "sort":
            out = flag_value(ARGS, ["-o"])
            write_file(out, b"FAKEBAM-SORTED\n#reads=60\n")
        elif sub == "index":
            path = ARGS[-1]
            write_file(path + ".bai", b"BAI\n#reads=60\n")
        elif sub == "stats":
            sys.stdout.write("SN\traw total sequences:\t60\nSN\treads mapped:\t60\n")
        elif sub == "idxstats":
            sys.stdout.write("chr1\t1000\t60\t0\n")
        elif sub == "flagstat":
            sys.stdout.write("60 + 0 in total (QC-passed reads + QC-failed reads)\n")
        else:
            return 3

    elif TOOL == "minimap2":
        idx = flag_value(ARGS, ["-d"])
        if idx:
            junc = flag_value(ARGS, ["--junc-bed"])
            if junc and (not os.path.isfile(junc) or os.path.getsize(junc) == 0):
                sys.stderr.write("minimap2 index stub: missing/empty --junc-bed %s\n" % junc)
                return 8
            write_file(idx, b"MMI\n#ref=genome.fa\n")
        else:
            sys.stdout.write("@HD\tVN:1.6\tSO:unsorted\n")
            sys.stdout.write("r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n")
            sys.stdout.write("r2\t0\tchr1\t11\t60\t4M\t*\t0\t0\tACGT\tIIII\n")

    elif TOOL == "bedtools":
        sub = ARGS[0] if ARGS else ""
        if sub == "sort":
            lines = [ln for ln in sys.stdin.read().splitlines() if ln]
            sys.stdout.write("\n".join(sorted(lines)) + "\n")
        elif sub == "genomecov":
            # Deliberately unsorted to exercise the bedtools sort leg.
            sys.stdout.write("chr1\t10\t20\t2\nchr1\t0\t5\t1\n")
        elif sub == "bamtobed":
            sys.stdout.write("chr1\t0\t4\tchr1\t60\t+\t0\t4\t0,0,0\t1\t4,\t0,\n")
        else:
            return 3

    elif TOOL == "bedGraphToBigWig":
        sizes = ARGS[-2]
        if not os.path.isfile(sizes):
            sys.stderr.write("bedGraphToBigWig stub: sizes missing\n")
            return 2
        write_file(ARGS[-1], b"BIGWIG\nchroms=1\n")

    elif TOOL == "bedToBigBed":
        write_file(ARGS[-1], b"BIGBED\nchroms=1\n")

    elif TOOL == "bcftools":
        sub = ARGS[0] if ARGS else ""
        if sub != "sort":
            return 3
        out = flag_value(ARGS, ["--output", "-o"])
        otype = flag_value(ARGS, ["--output-type", "-O"])
        tempdir = flag_value(ARGS, ["--temp-dir", "-T"])
        if tempdir and not os.path.isdir(tempdir):
            sys.stderr.write("bcftools stub: --temp-dir is not a directory\n")
            return 4
        # support -Oz / -Ov combined forms
        for arg in ARGS:
            if arg.startswith("-O") and len(arg) > 2:
                otype = arg[2:]
        inp = ARGS[-1]
        records = parse_vcf_data(open(inp).read())
        records.sort(key=lambda ln: int(ln.split("\t")[1]))
        text = vcf_text(records)
        if os.environ.get("STUB_BCFTOOLS_FORCE_PLAIN") == "1":
            write_file(out, text)
            return 0
        if otype and "z" in otype:
            write_file(out, gzip_bytes(text))
        else:
            # bcftools sort's documented default is uncompressed VCF (-Ov).
            write_file(out, text)

    elif TOOL == "tabix":
        path = ARGS[-1]
        if not os.path.isfile(path):
            sys.stderr.write("tabix stub: missing input %s\n" % path)
            return 2
        raw = read_file(path)
        if raw[:2] != b"\x1f\x8b":
            sys.stderr.write("tabix stub: input is not gzip/BGZF-compressed\n")
            return 2
        force = flag_present(["-f", "--force"])
        idx = path + ".tbi"
        if os.path.exists(idx) and not force:
            sys.stderr.write("[tabix] the index file exists. Please use '-f' to overwrite.\n")
            return 3
        try:
            data_lines = parse_vcf_data(ungzip_bytes(raw))
            n = len(data_lines)
        except Exception as exc:
            sys.stderr.write("tabix stub: cannot parse gzip VCF: %s\n" % exc)
            return 2
        write_file(idx, "TBI\nrecords=%d\n" % n)

    elif TOOL == "bgzip":
        src = ARGS[-1]
        data = read_file(src)
        sys.stdout.buffer.write(gzip_bytes(data))

    elif TOOL == "graphmap2":
        if ARGS and ARGS[0] == "align" and flag_present(["-I"]):
            ref = flag_value(ARGS, ["-r"])
            if not os.path.exists(ref):
                sys.stderr.write("graphmap2 stub: reference missing\n")
                return 2
            write_file(ref + ".gmidx", b"GMIDX\nref=%s\n" % os.path.basename(ref).encode())
        else:
            out = flag_value(ARGS, ["-o"])
            write_file(out, b"@HD\tVN:1.6\nr1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n")

    elif TOOL == "medaka_variant":
        outdir = flag_value(ARGS, ["-o"])
        inp = flag_value(ARGS, ["-i"])
        ref = flag_value(ARGS, ["-f"])
        for p in (inp, ref):
            if not p or not os.path.exists(p):
                sys.stderr.write("medaka_variant stub: missing input %r\n" % p)
                return 2
        os.makedirs(outdir, exist_ok=True)
        write_file(os.path.join(outdir, "round_0_hap_mixed_unphased.vcf"),
                   vcf_text(["chr1\t20\t.\tA\tT\t.\t.\t.", "chr1\t5\t.\tC\tG\t.\t.\t."]))
        write_file(os.path.join(outdir, "round_0_hap_mixed_unphased.hdf"), b"HDF\n")

    elif TOOL == "run_deepvariant":
        vcf = flag_value(ARGS, ["--output_vcf"])
        gvcf = flag_value(ARGS, ["--output_gvcf"])
        intdir = flag_value(ARGS, ["--intermediate_results_dir"])
        ref = flag_value(ARGS, ["--ref"])
        reads = flag_value(ARGS, ["--reads"])
        for p in (ref, reads):
            if not p or not os.path.exists(p):
                sys.stderr.write("run_deepvariant stub: missing input %r\n" % p)
                return 2
        os.makedirs(intdir, exist_ok=True)
        write_file(os.path.join(intdir, "shard.tmp"), b"intermediate\n")
        write_file(vcf, gzip_bytes(vcf_text(["chr1\t10\t.\tA\tT\t.\t.\t."])))
        write_file(gvcf, gzip_bytes(vcf_text(["chr1\t10\t.\tA\t<T>\t.\t.\t."])))

    elif TOOL == "run_pepper_margin_deepvariant":
        outdir = flag_value(ARGS, ["-o"])
        sample = flag_value(ARGS, ["-p"])
        bam = flag_value(ARGS, ["-b"])
        ref = flag_value(ARGS, ["-f"])
        for p in (bam, ref):
            if not p or not os.path.exists(p):
                sys.stderr.write("pepper wrapper stub: missing input %r\n" % p)
                return 2
        os.makedirs(outdir, exist_ok=True)
        write_file(os.path.join(outdir, sample + ".vcf.gz"),
                   gzip_bytes(vcf_text(["chr1\t10\t.\tA\tT\t.\t.\t."])))
        write_file(os.path.join(outdir, sample + ".vcf.gz.tbi"), b"TBI\n")

    elif TOOL == "sniffles":
        bam = flag_value(ARGS, ["-m"])
        vcf = flag_value(ARGS, ["-v"])
        if not bam or not os.path.exists(bam):
            sys.stderr.write("sniffles stub: missing BAM\n")
            return 2
        write_file(os.path.join(os.getcwd(), "sniffles_scratch.tmp"), b"tmp\n")
        write_file(vcf, vcf_text(["chr1\t30\t.\tA\t<DEL>\t.\t.\tSVLEN=-50", "chr1\t10\t.\tC\t<INS>\t.\t.\tSVLEN=20"]))

    elif TOOL == "cuteSV":
        positional = []
        skip_next = False
        value_opts = {"--threads", "-t", "--sample", "-S", "--genotype"}
        for i, arg in enumerate(ARGS):
            if skip_next:
                skip_next = False
                continue
            if arg in ("--threads", "-t", "--sample", "-S"):
                skip_next = True
                continue
            if arg.startswith("-"):
                continue
            positional.append(arg)
        if len(positional) < 4:
            sys.stderr.write("cuteSV stub: expected bam ref out workdir\n")
            return 2
        bam, ref, out, work_dir = positional[0], positional[1], positional[2], positional[3]
        for p in (bam, ref):
            if not os.path.exists(p):
                sys.stderr.write("cuteSV stub: missing input %s\n" % p)
                return 2
        if not os.path.isdir(work_dir):
            sys.stderr.write("cuteSV stub: work_dir is not a directory: %s\n" % work_dir)
            return 2
        write_file(os.path.join(work_dir, "INS.sigs"), b"INS signatures\n")
        write_file(out, vcf_text(["chr1\t40\t.\tA\t<INS>\t.\t.\tSVLEN=5", "chr1\t8\t.\tC\t<DEL>\t.\t.\tSVLEN=-4"]))

    elif TOOL == "NanoLyse":
        logfile = flag_value(ARGS, ["--logfile", "--logfile="])
        ref = flag_value(ARGS, ["-r", "--reference"])
        if not ref or not os.path.exists(ref):
            sys.stderr.write("NanoLyse stub: missing reference\n")
            return 2
        data = sys.stdin.read()
        lines = data.splitlines()
        out_lines = []
        removed = 0
        for i in range(0, len(lines), 4):
            block = lines[i:i + 4]
            if len(block) < 4:
                break
            if "contaminant" in block[0]:
                removed += 1
                continue
            out_lines.extend(block)
        sys.stdout.write("\n".join(out_lines) + ("\n" if out_lines else ""))
        if logfile:
            write_file(logfile, "NanoLyse: removed %d reads.\n" % removed)
        else:
            write_file("NanoLyse.log", "NanoLyse: removed %d reads.\n" % removed)
        sys.stderr.write("NanoLyse: removed %d reads.\n" % removed)

    elif TOOL == "bpipe":
        # bpipe run -p refBase=<ref> <ref>/JAFFAL.groovy <fastq>
        script = None
        fastq = None
        for arg in ARGS:
            if arg.endswith("JAFFAL.groovy"):
                script = arg
            if arg.endswith(".fastq.gz") or arg.endswith(".fq.gz"):
                fastq = arg
        if not script or not os.path.isfile(script):
            sys.stderr.write("bpipe stub: JAFFAL.groovy missing\n")
            return 2
        if not fastq or not os.path.isfile(fastq):
            sys.stderr.write("bpipe stub: fastq missing\n")
            return 2
        sample = os.path.basename(fastq)
        for suffix in (".fastq.gz", ".fq.gz"):
            if sample.endswith(suffix):
                sample = sample[:-len(suffix)]
                break
        write_file("jaffa_results.fasta", ">%s_fusion\nACGTACGT\n" % sample)
        write_file("jaffa_results.csv", "sample,fusion\n%s,%s_fusion\n" % (sample, sample))
        # Real JAFFAL also leaves intermediate fasta/csv files in subdirs;
        # old shared-cwd `mv *.fasta *.csv` logic would mishandle extras.
        write_file(os.path.join("intermediate", sample + ".fasta"), ">intermediate\nA\n")
        if os.environ.get("STUB_BPIPE_NO_OUT") == "1":
            os.remove("jaffa_results.fasta")
            os.remove("jaffa_results.csv")

    elif TOOL == "multiqc":
        title = flag_value(ARGS, ["--title"])
        cfg = flag_value(ARGS, ["--config"])
        write_file("multiqc_report.html",
                   "<html>MultiQC title=%r config=%r</html>\n" % (title, cfg))
        write_file(os.path.join("multiqc_data", "multiqc_data.json"),
                   json.dumps({"title": title, "config": cfg, "inputs": sorted(os.listdir("."))}) + "\n")
        write_file(os.path.join("multiqc_plots", "plot.png"), b"PNG\n")

    elif TOOL == "Rscript":
        script = ARGS[0] if ARGS else ""
        def bam_sample_names():
            names = []
            for arg in ARGS:
                base = os.path.basename(arg)
                for suffix in (".sorted.bam", ".bam"):
                    if base.endswith(suffix):
                        names.append(base[:-len(suffix)])
                        break
            return names or ["barcode01"]
        if script.endswith("run_bambu.r"):
            samples = bam_sample_names()
            header = "\t".join(samples)
            write_file("counts_gene.txt", "gene\t%s\nG1\t%s\n" % (header, "\t".join(["10"] * len(samples))))
            write_file("counts_transcript.txt", "tx\t%s\nT1\t%s\n" % (header, "\t".join(["10"] * len(samples))))
            write_file("extended_annotations.gtf", "chr1\tsrc\ttranscript\t1\t10\t.\t+\t.\tgene_id \"G1\";\n")
        elif script.endswith("run_deseq2.r") or script.endswith("run_dexseq.r"):
            if os.environ.get("STUB_REQUIRE_CONDITIONS") == "1":
                if len(ARGS) < 4 or not os.path.isfile(ARGS[3]):
                    sys.stderr.write("%s stub: missing condition map argument\n" % script)
                    return 4
            seen_name = "deseq2.conditions.seen" if script.endswith("run_deseq2.r") else "dexseq.conditions.seen"
            if len(ARGS) >= 4 and os.path.isfile(ARGS[3]):
                with open(ARGS[3], "r") as fh:
                    write_file(seen_name, fh.read())
            if script.endswith("run_deseq2.r"):
                write_file("deseq2.results.txt", "gene\tlog2FoldChange\nG1\t1.5\n")
            else:
                write_file("dexseq.results.txt", "tx\tpadj\nT1\t0.01\n")
        else:
            return 3

    elif TOOL == "stringtie":
        out = flag_value(ARGS, ["-o"])
        write_file(out, "chr1\tsrc\ttranscript\t1\t10\t.\t+\t.\tgene_id \"G1\";\n")

    elif TOOL == "featureCounts":
        out = flag_value(ARGS, ["-o"])
        if not out:
            sys.stderr.write("featureCounts stub: missing -o output\n")
            return 2
        extra = flag_value(ARGS, ["--extraAttributes"], "")
        value_flags = {
            "-a", "-o", "-t", "-g", "-T", "-F", "-s",
            "--extraAttributes", "-Q", "--minOverlap", "--fracOverlap",
        }
        bam_args = []
        i = 0
        while i < len(ARGS):
            arg = ARGS[i]
            if arg in value_flags:
                i += 2
                continue
            if arg.startswith("-") and arg != "-":
                i += 1
                continue
            bam_args.append(arg)
            i += 1
        if not bam_args:
            sys.stderr.write("featureCounts stub: expected at least one BAM input\n")
            return 2
        # Real featureCounts writes the BAM argv strings verbatim as the
        # count-column headers (e.g. results/minimap2/barcode01.sorted.bam);
        # model that instead of a hard-coded barcode column.
        extra_cols = ["gene_id"] if "gene_id" in [e.strip() for e in extra.split(",")] else []
        annotation = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
        header = annotation + extra_cols + bam_args
        gene_mode = flag_value(ARGS, ["-g"], "gene_id") != "transcript_id"
        if gene_mode:
            rows = [
                ("G1", "chr1", "1", "100", "+", "100"),
                ("G2", "chr1", "200", "300", "+", "100"),
            ]
        else:
            rows = [
                ("T1", "chr1", "1", "100", "+", "100", "G1"),
                ("T2", "chr1", "101", "150", "+", "50", "G1"),
                ("T3", "chr1", "200", "300", "+", "100", "G2"),
            ]
        lines = ["# Program:featureCounts v2.0.6; Command:featureCounts " + " ".join(ARGS)]
        lines.append("\t".join(header))
        for r_i, row in enumerate(rows):
            values = list(row[:6])
            if extra_cols and len(row) > 6:
                values.append(row[6])
            counts = [str(10 + r_i + 4 * j) for j in range(len(bam_args))]
            lines.append("\t".join(values + counts))
        write_file(out, "\n".join(lines) + "\n")
        summary_lines = [
            "\t".join(["Status"] + bam_args),
            "\t".join(["Assigned"] + ["10"] * len(bam_args)),
            "\t".join(["Unassigned_NoFeatures"] + ["0"] * len(bam_args)),
        ]
        write_file(out + ".summary", "\n".join(summary_lines) + "\n")

    elif TOOL == "nanopolish":
        sub = ARGS[0] if ARGS else ""
        if sub == "index":
            fastq = ARGS[-1]
            if not os.path.exists(fastq):
                sys.stderr.write("nanopolish index stub: missing fastq\n")
                return 2
        elif sub == "eventalign":
            summary = flag_value(ARGS, ["--summary"])
            reads = flag_value(ARGS, ["--reads"])
            bam = flag_value(ARGS, ["--bam"])
            genome = flag_value(ARGS, ["--genome"])
            for p in (reads, bam, genome):
                if not p or not os.path.exists(p):
                    sys.stderr.write("nanopolish eventalign stub: missing input %r\n" % p)
                    return 2
            write_file(summary, "read_id\tlog_lik_ratio\nr1\t1.0\n")
            sys.stdout.write("eventalign\tchr1\t1\t1\tA\t0\t1.0\n")
        else:
            return 3

    elif TOOL == "xpore":
        sub = ARGS[0] if ARGS else ""
        if sub == "dataprep":
            out = flag_value(ARGS, ["--out_dir"])
            ev = flag_value(ARGS, ["--eventalign"])
            gtf = flag_value(ARGS, ["--gtf_or_gff"])
            fasta = flag_value(ARGS, ["--transcript_fasta"])
            for p in (ev, gtf, fasta):
                if not p or not os.path.exists(p):
                    sys.stderr.write("xpore dataprep stub: missing input %r\n" % p)
                    return 2
            os.makedirs(out, exist_ok=True)
            write_file(os.path.join(out, "dataprep.json"), '{"ok": true}\n')
        elif sub == "diffmod":
            cfg = flag_value(ARGS, ["--config"])
            if not cfg or not os.path.isfile(cfg):
                sys.stderr.write("xpore diffmod stub: config missing\n")
                return 2
            text = open(cfg).read()
            os.makedirs("diffmod_outputs", exist_ok=True)
            write_file(os.path.join("diffmod_outputs", "diffmod.tsv"),
                       "position\tpvalue\n1\t0.01\n")
            write_file("diffmod_config.seen", text)
        else:
            return 3

    elif TOOL == "m6anet-dataprep":
        out = flag_value(ARGS, ["--out_dir"])
        ev = flag_value(ARGS, ["--eventalign"])
        if not ev or not os.path.exists(ev):
            sys.stderr.write("m6anet-dataprep stub: missing eventalign\n")
            return 2
        os.makedirs(out, exist_ok=True)
        write_file(os.path.join(out, "data.json"), '{"events": 1}\n')

    elif TOOL == "m6anet-run_inference":
        inp = flag_value(ARGS, ["--input_dir"])
        out = flag_value(ARGS, ["--out_dir"])
        if not inp or not os.path.isdir(inp):
            sys.stderr.write("m6anet-run_inference stub: missing input dir\n")
            return 2
        os.makedirs(out, exist_ok=True)
        write_file(os.path.join(out, "results.json"), '{"m6a": 1}\n')

    elif TOOL == "curl":
        out = flag_value(ARGS, ["--output", "-o"])
        payload = os.environ.get("STUB_CURL_PAYLOAD")
        if payload and os.path.exists(payload):
            write_file(out, read_file(payload))
        else:
            write_file(out, b"fake-tar-gz-bytes")
        if os.environ.get("STUB_CURL_NO_OUT") == "1":
            os.remove(out)

    else:
        sys.stderr.write("stub_tools: unknown tool name %s\n" % TOOL)
        return 4


def main():
    log_call()
    if should_fail():
        code = int(os.environ.get("STUB_FAIL_CODE", "7"))
        sys.stderr.write("stub failure injected for %s %s\n" % (TOOL, " ".join(ARGS)))
        return code
    try:
        rc = do_tool()
        return rc if rc is not None else 0
    except Exception as exc:
        sys.stderr.write("stub_tools %s crashed: %r\n" % (TOOL, exc))
        return 9


if __name__ == "__main__":
    sys.exit(main())
