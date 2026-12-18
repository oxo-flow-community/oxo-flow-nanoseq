import argparse
import gzip
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from datetime import datetime

__version__ = "0.8.0"

# --- oxo-flow conda patch: resolve model/binary paths from the env prefix ---
_HERE = os.path.dirname(os.path.abspath(__file__))
_DATA_DIR = os.path.join(_HERE, "data")
_BIN_DIR = os.path.dirname(os.path.abspath(sys.executable))

_SAFE_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_DV_UNSAFE_RE = re.compile(r'["\'`$\\\x00-\x1f\x7f]')


class ModelPaths(object):
    # PEPPER SNP
    PEPPER_MODEL_VARIANT_CALL_ONT_R9_GUPPY5_SUP = _DATA_DIR + "/pepper_models/PEPPER_VARIANT_ONT_R941_GUPPY5_SUP_V8.pkl"
    PEPPER_MODEL_VARIANT_CALL_ONT_R9_GUPPY4_HAC = _DATA_DIR + "/pepper_models/PEPPER_VARIANT_ONT_R941_GUPPY4_HAC_V8.pkl"
    PEPPER_MODEL_VARIANT_CALL_ONT_R10_Q20 = _DATA_DIR + "/pepper_models/PEPPER_VARIANT_ONT_R10_Q20_V8.pkl"
    PEPPER_MODEL_VARIANT_CALL_HIFI = _DATA_DIR + "/pepper_models/PEPPER_VARIANT_HIFI_V8.pkl"

    # DEEPVARIANT
    DEEPVARIANT_MODEL_VARIANT_CALL_ONT_R9_GUPPY5_SUP_SNP = _DATA_DIR + "/dv_models/ont_deepvariant_vc/dv_ont_r9_guppy5_sup_vc_model_snp"
    DEEPVARIANT_MODEL_VARIANT_CALL_ONT_R9_GUPPY5_SUP_INDEL = _DATA_DIR + "/dv_models/ont_deepvariant_vc/dv_ont_r9_guppy5_sup_vc_model_indel"
    DEEPVARIANT_MODEL_VARIANT_CALL_ONT_R10_q20_SNP = _DATA_DIR + "/dv_models/ont_deepvariant_vc/dv_ont_r10_q20_vc_model_snp"
    DEEPVARIANT_MODEL_VARIANT_CALL_ONT_R10_q20_INDEL = _DATA_DIR + "/dv_models/ont_deepvariant_vc/dv_ont_r10_q20_vc_model_indel"
    DEEPVARIANT_MODEL_HIFI = _DATA_DIR + "/dv_models/ont_deepvariant_vc/dv_hifi_model"

    # MARGIN
    MARGIN_HAPLOTAG_ONT = _DATA_DIR + "/margin/params/phase/allParams.haplotag.ont-r94g507.snp.json"
    MARGIN_HAPLOTAG_HIFI = _DATA_DIR + "/margin/params/phase/allParams.haplotag.pb-hifi.snp.json"
    MARGIN_PHASE_MODEL_ONT = _DATA_DIR + "/margin/params/phase/allParams.phase_vcf.ont.json"
    MARGIN_PHASE_MODEL_HIFI = _DATA_DIR + "/margin/params/phase/allParams.phase_vcf.pb-hifi.json"


class PipelineError(RuntimeError):
    pass


def _log(message):
    sys.stderr.write("[" + datetime.now().strftime('%m-%d-%Y %H:%M:%S') + "] " + message + "\n")
    sys.stderr.flush()


def _display(args):
    return " ".join(shlex.quote(str(a)) for a in args)


def _tool(name):
    local = os.path.join(_BIN_DIR, name)
    if os.path.isfile(local) and os.access(local, os.X_OK):
        return local
    found = shutil.which(name)
    if found:
        return found
    raise PipelineError("required tool not found on PATH or in %s: %s" % (_BIN_DIR, name))


def _require_file(path, label):
    if not path or not os.path.isfile(path) or os.path.getsize(path) <= 0:
        raise PipelineError("missing or empty %s: %s" % (label, path))


def _require_dv_model(prefix, label):
    suffixes = (".data-00000-of-00001", ".index", ".meta")
    missing = [prefix + s for s in suffixes if not os.path.isfile(prefix + s) or os.path.getsize(prefix + s) <= 0]
    if missing:
        raise PipelineError("missing %s checkpoint files: %s" % (label, ", ".join(missing)))


def _ensure_outputs(paths, stage):
    missing = [p for p in paths if not os.path.isfile(p) or os.path.getsize(p) <= 0]
    if missing:
        raise PipelineError("%s did not produce expected output(s): %s" % (stage, ", ".join(missing)))


def _validate_safe_name(value, label):
    if not isinstance(value, str) or not _SAFE_NAME_RE.match(value):
        raise PipelineError("%s must match %s (got %r)" % (label, _SAFE_NAME_RE.pattern, value))
    return value


def _validate_dv_arg(value, label):
    text = str(value)
    if _DV_UNSAFE_RE.search(text):
        raise PipelineError("%s contains characters unsafe inside the DeepVariant wrapper: %r" % (label, text))
    return text


def _validate_region(region):
    if region is None:
        return None
    region = str(region)
    if _DV_UNSAFE_RE.search(region):
        raise PipelineError("region contains unsafe characters: %r" % region)
    if not region.strip():
        raise PipelineError("region must not be empty")
    return region


def _validate_threads(threads):
    if not isinstance(threads, int) or threads < 1:
        raise PipelineError("threads must be a positive integer (got %r)" % (threads,))
    return threads


def _remove_path(path, root):
    root_abs = os.path.abspath(root)
    target = os.path.abspath(path)
    if target == root_abs or not target.startswith(root_abs + os.sep):
        raise PipelineError("refusing to remove path outside %s: %s" % (root_abs, target))
    if os.path.islink(target) or os.path.isfile(target):
        os.remove(target)
    elif os.path.isdir(target):
        shutil.rmtree(target)


def _prepare_workdirs(options):
    out = options.output_dir
    if options.dry:
        return
    os.makedirs(out, exist_ok=True)
    os.makedirs(os.path.join(out, "logs"), exist_ok=True)
    # Clear rule-owned intermediates and stale outputs so a failed/retried run
    # can never pass on files left behind by an earlier --rerun invocation.
    for rel in ("intermediate_files", "dv_intermediate_outputs", "pepper"):
        _remove_path(os.path.join(out, rel), out)
    base = options.output_prefix
    stale = [
        base + ".vcf.gz", base + ".vcf.gz.tbi",
        base + ".g.vcf.gz", base + ".g.vcf.gz.tbi",
        base + ".visual_report.html",
        base + ".phased.vcf", base + ".phased.vcf.gz", base + ".phased.vcf.gz.tbi",
        "PEPPER_MARGIN_DEEPVARIANT_OUTPUT.vcf.gz",
        "PEPPER_MARGIN_DEEPVARIANT_OUTPUT.vcf.gz.tbi",
    ]
    for rel in stale:
        _remove_path(os.path.join(out, rel), out)
    os.makedirs(os.path.join(out, "intermediate_files"), exist_ok=True)
    os.makedirs(os.path.join(out, "dv_intermediate_outputs"), exist_ok=True)


def _copy_verified_source(src, dst):
    _require_file(src, "PEPPER model")
    shutil.copy2(src, dst)
    _require_file(dst, "copied PEPPER model")


def _move_output(src, dst, stage, options):
    if options.dry:
        _log("DRY-RUN: mv %s %s" % (_display([src]), _display([dst])))
        return
    _require_file(src, stage)
    if os.path.exists(dst):
        os.remove(dst)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    os.replace(src, dst)
    _require_file(dst, stage)


def _run_stage(step_label, args, log_path, options):
    args = [str(a) for a in args]
    _log("[" + step_label + "] RUNNING: " + _display(args))
    if options.dry:
        return
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    try:
        proc = subprocess.Popen(
            args,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            universal_newlines=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1,
        )
    except OSError as exc:
        raise PipelineError("%s: cannot start %s: %s" % (step_label, args[0], exc))
    with open(log_path, "w", encoding="utf-8") as log:
        log.write("$ " + _display(args) + "\n")
        log.flush()
        for line in proc.stdout:
            log.write(line)
            log.flush()
            sys.stdout.write(line)
            sys.stdout.flush()
    rc = proc.wait()
    if rc != 0:
        raise PipelineError("%s failed with exit code %d (see %s): %s"
                            % (step_label, rc, log_path, _display(args)))


# STEP 1: PEPPER SNP
def get_pepper_command(options):
    options.output_dir_intermediate = options.output_dir + "/intermediate_files"
    pepper_dir = options.output_dir + "/pepper"
    log_path = options.output_dir + "/logs/1_pepper.log"

    model_dst = options.output_dir_intermediate + "/" + os.path.basename(options.pepper_model)
    args = [
        _tool("pepper_variant"), "call_variant",
        "-b", options.bam,
        "-f", options.fasta,
        "-t", str(options.threads),
    ]
    if not options.dry:
        _copy_verified_source(options.pepper_model, model_dst)
    options.pepper_model = model_dst
    args += ["-m", str(options.pepper_model), "-o", pepper_dir + "/"]

    if options.pepper_downsample_rate is not None:
        args += ["--downsample_rate", str(options.pepper_downsample_rate)]
    if options.pepper_region_size is not None:
        args += ["--region_size", str(options.pepper_region_size)]
    if options.pepper_include_supplementary:
        args += ["--include_supplementary"]
    if options.pepper_min_mapq is not None:
        args += ["--min_mapq", str(options.pepper_min_mapq)]
    if options.pepper_min_snp_baseq is not None:
        args += ["--min_snp_baseq", str(options.pepper_min_snp_baseq)]
    if options.pepper_min_indel_baseq is not None:
        args += ["--min_indel_baseq", str(options.pepper_min_indel_baseq)]
    if options.pepper_snp_frequency is not None:
        args += ["--snp_frequency", str(options.pepper_snp_frequency)]
    if options.pepper_insert_frequency is not None:
        args += ["--insert_frequency", str(options.pepper_insert_frequency)]
    if options.pepper_delete_frequency is not None:
        args += ["--delete_frequency", str(options.pepper_delete_frequency)]
    if options.pepper_min_coverage_threshold is not None:
        args += ["--min_coverage_threshold", str(options.pepper_min_coverage_threshold)]
    if options.pepper_candidate_support_threshold is not None:
        args += ["--candidate_support_threshold", str(options.pepper_candidate_support_threshold)]
    if options.pepper_snp_candidate_frequency_threshold is not None:
        args += ["--snp_candidate_frequency_threshold", str(options.pepper_snp_candidate_frequency_threshold)]
    if options.pepper_indel_candidate_frequency_threshold is not None:
        args += ["--indel_candidate_frequency_threshold", str(options.pepper_indel_candidate_frequency_threshold)]
    if options.pepper_skip_indels:
        args += ["--skip_indels"]
    if options.pepper_allowed_multiallelics is not None:
        args += ["--allowed_multiallelics", str(options.pepper_allowed_multiallelics)]
    if options.pepper_snp_p_value is not None:
        args += ["--snp_p_value", str(options.pepper_snp_p_value)]
    if options.pepper_insert_p_value is not None:
        args += ["--insert_p_value", str(options.pepper_insert_p_value)]
    if options.pepper_delete_p_value is not None:
        args += ["--delete_p_value", str(options.pepper_delete_p_value)]
    if options.pepper_snp_p_value_in_lc is not None:
        args += ["--snp_p_value_in_lc", str(options.pepper_snp_p_value_in_lc)]
    if options.pepper_insert_p_value_in_lc is not None:
        args += ["--insert_p_value_in_lc", str(options.pepper_insert_p_value_in_lc)]
    if options.pepper_delete_p_value_in_lc is not None:
        args += ["--delete_p_value_in_lc", str(options.pepper_delete_p_value_in_lc)]
    if options.pepper_snp_q_cutoff is not None:
        args += ["--snp_q_cutoff", str(options.pepper_snp_q_cutoff)]
    if options.pepper_indel_q_cutoff is not None:
        args += ["--indel_q_cutoff", str(options.pepper_indel_q_cutoff)]
    if options.pepper_snp_q_cutoff_in_lc is not None:
        args += ["--snp_q_cutoff_in_lc", str(options.pepper_snp_q_cutoff_in_lc)]
    if options.pepper_indel_q_cutoff_in_lc is not None:
        args += ["--indel_q_cutoff_in_lc", str(options.pepper_indel_q_cutoff_in_lc)]
    if options.pepper_report_snp_above_freq is not None:
        args += ["--report_snp_above_freq", str(options.pepper_report_snp_above_freq)]
    if options.pepper_report_indel_above_freq is not None:
        args += ["--report_indel_above_freq", str(options.pepper_report_indel_above_freq)]
    if options.pepper_quantized is False:
        args += ["--no_quantized"]
    if options.pepper_quantized is True:
        args += ["--quantized"]
    if options.region is not None:
        args += ["-r", options.region]
    if options.sample_name is not None:
        args += ["-s", options.sample_name]
    if options.gpu:
        args += ["-g"]
    if options.ont_r9_guppy5_sup:
        args += ["--ont_r9_guppy5_sup"]
    elif options.ont_r10_q20:
        args += ["--ont_r10_q20"]
    elif options.hifi:
        args += ["--hifi"]
    return args, log_path


def postprocess_pepper(options):
    intermediate = options.output_dir_intermediate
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
    pepper_dir = options.output_dir + "/pepper"
    if not options.dry:
        _ensure_outputs([os.path.join(pepper_dir, n) for n in names], "PEPPER")
    for name in names:
        _move_output(os.path.join(pepper_dir, name), os.path.join(intermediate, name), "PEPPER", options)
    if options.dry:
        _log("DRY-RUN: rm -rf " + _display([pepper_dir]))
    else:
        _remove_path(pepper_dir, options.output_dir)
    full_vcf = os.path.join(intermediate, "PEPPER_VARIANT_FULL.vcf.gz")
    if not options.dry:
        _log("CONTIGS FOUND IN PEPPER VCF:")
        contigs = []
        seen = set()
        try:
            with gzip.open(full_vcf, "rt", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    contig = line.split("\t", 1)[0]
                    if contig not in seen:
                        seen.add(contig)
                        contigs.append(contig)
        except (OSError, EOFError) as exc:
            raise PipelineError("cannot read PEPPER VCF %s: %s" % (full_vcf, exc))
        for contig in contigs:
            sys.stdout.write(contig + "\n")
        sys.stdout.flush()
    return {
        "variant_calling": os.path.join(intermediate, "PEPPER_VARIANT_OUTPUT_VARIANT_CALLING.vcf.gz"),
        "snp": os.path.join(intermediate, "PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_SNPs.vcf.gz"),
        "indel": os.path.join(intermediate, "PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_INDEL.vcf.gz"),
        "full": full_vcf,
        "pepper": os.path.join(intermediate, "PEPPER_VARIANT_OUTPUT_PEPPER.vcf.gz"),
    }


# STEP 2: MARGIN HAP
def get_margin_haplotag_command(options):
    log_path = options.output_dir + "/logs/2_margin_haplotag.log"
    margin_output_bam = options.output_dir_intermediate + "/PHASED.PEPPER_MARGIN.haplotagged.bam"
    args = [
        _tool("margin"), "phase",
        options.bam,
        options.fasta,
        options.pepper_full_vcf,
        options.margin_haplotag_model,
        "-t", str(options.threads),
    ]
    if options.region:
        args += ["-r", options.region]
    args += ["-V", "-o", options.output_dir_intermediate + "/PHASED.PEPPER_MARGIN"]
    index_args = [_tool("samtools"), "index", "-@" + str(options.threads), margin_output_bam]
    return [("margin_haplotag", args, log_path), ("samtools_index", index_args, log_path + ".index")], margin_output_bam


def get_make_example_args(options):
    extra_args = []
    if options.dv_alt_aligned_pileup:
        extra_args.append("alt_aligned_pileup=" + _validate_dv_arg(options.dv_alt_aligned_pileup, "dv_alt_aligned_pileup"))
    if options.dv_realign_reads:
        extra_args.append("realign_reads=" + _validate_dv_arg(options.dv_realign_reads, "dv_realign_reads"))
    if options.dv_partition_size:
        extra_args.append("partition_size=" + str(options.dv_partition_size))
    if options.dv_min_mapping_quality:
        extra_args.append("min_mapping_quality=" + str(options.dv_min_mapping_quality))
    if options.dv_min_base_quality:
        extra_args.append("min_base_quality=" + str(options.dv_min_base_quality))
    if options.dv_vsc_min_fraction_snps:
        extra_args.append("vsc_min_fraction_snps=" + str(options.dv_vsc_min_fraction_snps))
    if options.dv_vsc_min_fraction_indels:
        extra_args.append("vsc_min_fraction_indels=" + str(options.dv_vsc_min_fraction_indels))
    if options.dv_pileup_image_width:
        extra_args.append("pileup_image_width=" + str(options.dv_pileup_image_width))
    if options.dv_sort_by_haplotypes:
        extra_args.append("sort_by_haplotypes=" + _validate_dv_arg(options.dv_sort_by_haplotypes, "dv_sort_by_haplotypes"))
    if options.dv_parse_sam_aux_fields:
        extra_args.append("parse_sam_aux_fields=" + _validate_dv_arg(options.dv_parse_sam_aux_fields, "dv_parse_sam_aux_fields"))
    if options.dv_add_hp_channel:
        extra_args.append("add_hp_channel=" + _validate_dv_arg(options.dv_add_hp_channel, "dv_add_hp_channel"))
    if options.variant_caller:
        extra_args.append("variant_caller=" + _validate_dv_arg(options.variant_caller, "variant_caller"))
    if options.proposed_variants:
        extra_args.append("proposed_variants=" + _validate_dv_arg(options.proposed_variants, "proposed_variants"))
    return ','.join(extra_args)


# STEP 3: DeepVariant
def get_deepvariant_command(options, deepvariant_output_filename, log_name):
    if not options.dv_model:
        raise PipelineError("No DeepVariant model provided")
    if not options.dry:
        _require_dv_model(options.dv_model, "DeepVariant model")
    make_examples_extra_args = get_make_example_args(options)
    _validate_dv_arg(make_examples_extra_args, "make_examples_extra_args")
    model_type = "PACBIO" if options.hifi else "WGS"
    output_vcf = options.output_dir_intermediate + "/" + deepvariant_output_filename + ".vcf.gz"
    args = [
        _tool("run_deepvariant"),
        "--model_type=" + model_type,
        "--customized_model=" + _validate_dv_arg(options.dv_model, "dv_model"),
        "--ref=" + _validate_dv_arg(options.fasta, "fasta"),
        "--reads=" + _validate_dv_arg(options.margin_output, "margin_output"),
        "--output_vcf=" + _validate_dv_arg(output_vcf, "output_vcf"),
    ]
    if options.gvcf:
        output_gvcf = options.output_dir + "/" + deepvariant_output_filename + ".g.vcf.gz"
        args += ["--output_gvcf=" + _validate_dv_arg(output_gvcf, "output_gvcf")]
    if options.region:
        args += ["--regions=" + _validate_dv_arg(options.region, "region")]
    if options.sample_name:
        args += ["--sample_name=" + _validate_dv_arg(options.sample_name, "sample_name")]
    if options.dv_use_hp_information:
        args += ["--use_hp_information"]
    args += ["--intermediate_results_dir=" + _validate_dv_arg(options.output_dir + "/dv_intermediate_outputs", "intermediate_results_dir")]
    args += ["--num_shards=" + str(options.threads)]
    args += ["--make_examples_extra_args=" + make_examples_extra_args]
    if options.dv_use_multiallelic_mode:
        args += ["--postprocess_variants_extra_args=use_multiallelic_model=True"]
        log_path = options.output_dir + "/logs/" + str(log_name) + ".log"
    else:
        log_path = options.output_dir + "/logs/4_DeepVariant.log"
    return args, log_path


# STEP 4: Merge VCF command
def get_merge_vcf_command(options, snp_indel_separate):
    merge_log = options.output_dir + "/logs/6_merge_vcf.log"
    args = [_tool("pepper_variant"), "merge_variants", "-vp", options.pepper_full_vcf]
    if not snp_indel_separate:
        args += ["-vd", options.deepvariant_output]
    else:
        args += ["-vds", options.deepvariant_output_snp, "-vdi", options.deepvariant_output_indel]
    args += ["-o", str(options.output_dir)]
    raw_vcf = os.path.join(options.output_dir, "PEPPER_MARGIN_DEEPVARIANT_OUTPUT.vcf.gz")
    raw_tbi = raw_vcf + ".tbi"
    output_vcf = os.path.join(options.output_dir, options.final_vcf_name + ".vcf.gz")
    report_args = [
        _tool("vcf_stats_report"),
        "--input_vcf", output_vcf,
        "--outfile_base", os.path.join(options.output_dir, options.final_vcf_name),
    ]
    report_log = options.output_dir + "/logs/8_vcf_stats_report.log"
    return args, merge_log, raw_vcf, raw_tbi, output_vcf, report_args, report_log


# STEP 5: Margin Phase
def get_margin_phase_command(options):
    phased_base = os.path.join(options.output_dir, options.final_output_vcf_phased)
    args = [
        _tool("margin"), "phase",
        options.bam,
        options.fasta,
        options.final_output_vcf,
        options.margin_phase_model,
        "-t", str(options.threads),
    ]
    if options.region:
        args += ["-r", options.region]
    if options.skip_final_phased_bam:
        args += ["-M"]
    args += ["-o", phased_base]
    phased_vcf = phased_base + ".phased.vcf"
    bgzip_args = [_tool("bgzip"), phased_vcf]
    tabix_args = [_tool("tabix"), "-p", "vcf", phased_vcf + ".gz"]
    return args, phased_vcf, bgzip_args, tabix_args


# STEP 6: Post-process variant call
def postprocess_variant_call(options):
    dv_int = os.path.join(options.output_dir, "dv_intermediate_outputs")
    if options.dry:
        _log("DRY-RUN: rm -rf " + _display([dv_int]))
    else:
        _remove_path(dv_int, options.output_dir)

    if not options.only_haplotag:
        margin_bam = getattr(options, "margin_output", None)
        if margin_bam and not options.keep_intermediate_bam_files:
            for path in (margin_bam, margin_bam + ".bai"):
                if options.dry:
                    _log("DRY-RUN: rm -f " + _display([path]))
                else:
                    if os.path.lexists(path):
                        _remove_path(path, options.output_dir)

        if options.gvcf and getattr(options, "deepvariant_output_filename", None) and getattr(options, "final_vcf_name", None):
            src_base = os.path.join(options.output_dir, options.deepvariant_output_filename + ".g.vcf.gz")
            dst_base = os.path.join(options.output_dir, options.final_vcf_name + ".g.vcf.gz")
            _move_output(src_base, dst_base, "DeepVariant gVCF", options)
            _move_output(src_base + ".tbi", dst_base + ".tbi", "DeepVariant gVCF index", options)


def _run_merge(options, snp_indel_separate):
    args, log, raw_vcf, raw_tbi, output_vcf, report_args, report_log = get_merge_vcf_command(options, snp_indel_separate)
    _run_stage("6_merge_vcf", args, log, options)
    if not options.dry:
        _ensure_outputs([raw_vcf, raw_tbi], "pepper_variant merge_variants")
    _move_output(raw_vcf, output_vcf, "merge VCF", options)
    _move_output(raw_tbi, output_vcf + ".tbi", "merge VCF index", options)
    _run_stage("8_vcf_stats_report", report_args, report_log, options)
    report_html = os.path.join(options.output_dir, options.final_vcf_name + ".visual_report.html")
    if not options.dry:
        _ensure_outputs([output_vcf, output_vcf + ".tbi", report_html], "vcf_stats_report")
    return output_vcf


def _run_margin_haplotag(options):
    stages, margin_output = get_margin_haplotag_command(options)
    for label, args, log_path in stages:
        _run_stage(label, args, log_path, options)
    if not options.dry:
        _ensure_outputs([margin_output, margin_output + ".bai"], "Margin haplotag/samtools index")
    return margin_output


def _run_deepvariant(options, output_filename, log_name):
    args, log_path = get_deepvariant_command(options, output_filename, log_name)
    _run_stage("deepvariant_" + output_filename, args, log_path, options)
    output_vcf = options.output_dir_intermediate + "/" + output_filename + ".vcf.gz"
    if not options.dry:
        _ensure_outputs([output_vcf], "DeepVariant " + output_filename)
        if options.gvcf:
            _ensure_outputs([options.output_dir + "/" + output_filename + ".g.vcf.gz"], "DeepVariant gVCF")
    return output_vcf


def _run_variant_calling(options):
    start_time = time.time()
    options.output_dir = os.path.abspath(options.output_dir)
    _validate_safe_name(options.output_prefix, "output_prefix")
    if options.sample_name is not None:
        _validate_safe_name(options.sample_name, "sample_name")
    _validate_region(options.region)
    _validate_threads(options.threads)

    # Only the ONT R9.4.1 Guppy5 sup models are staged by this conda bundle.
    if options.ont_r10_q20 or options.hifi:
        raise PipelineError("this conda PEPPER bundle stages only ONT R9.4.1 Guppy5 sup models; "
                            "--ont_r10_q20 and --hifi require model data that is not distributed in the pinned layers")
    if not options.ont_r9_guppy5_sup:
        raise PipelineError("one of --ont_r9_guppy5_sup, --ont_r10_q20 or --hifi is required")

    options.final_vcf_name = options.output_prefix
    options.output_dir_intermediate = options.output_dir + "/intermediate_files"

    # SETUP MODELS AND PARAMETERS
    if not options.dv_partition_size:
        options.dv_partition_size = 10000
    if not options.pepper_model:
        options.pepper_model = ModelPaths.PEPPER_MODEL_VARIANT_CALL_ONT_R9_GUPPY5_SUP
    if not options.margin_haplotag_model:
        options.margin_haplotag_model = ModelPaths.MARGIN_HAPLOTAG_ONT
    if not options.dv_model:
        if not options.dv_model_snp:
            options.dv_model_snp = ModelPaths.DEEPVARIANT_MODEL_VARIANT_CALL_ONT_R9_GUPPY5_SUP_SNP
        if not options.dv_model_indel:
            options.dv_model_indel = ModelPaths.DEEPVARIANT_MODEL_VARIANT_CALL_ONT_R9_GUPPY5_SUP_INDEL
    if not options.margin_phase_model:
        options.margin_phase_model = ModelPaths.MARGIN_PHASE_MODEL_ONT
    if not options.dv_alt_aligned_pileup:
        if not options.dv_alt_aligned_pileup_snp:
            options.dv_alt_aligned_pileup_snp = "none"
        if not options.dv_alt_aligned_pileup_indel:
            options.dv_alt_aligned_pileup_indel = "rows"
    if not options.dv_realign_reads:
        options.dv_realign_reads = "false"
    if options.dv_min_mapping_quality is None:
        options.dv_min_mapping_quality = 5
    if options.dv_min_base_quality is None:
        options.dv_min_base_quality = 1
    if options.dv_sort_by_haplotypes is None:
        options.dv_sort_by_haplotypes = "true"
    if options.dv_parse_sam_aux_fields is None:
        options.dv_parse_sam_aux_fields = "true"
    if options.dv_add_hp_channel is None:
        options.dv_add_hp_channel = "true"
    if options.dv_use_multiallelic_mode is None:
        options.dv_use_multiallelic_mode = "true"
    options.variant_caller = "vcf_candidate_importer"

    _prepare_workdirs(options)

    # STEP 1: RUN PEPPER SNP
    pepper_args, pepper_log = get_pepper_command(options)
    _run_stage("1_pepper", pepper_args, pepper_log, options)
    pepper_outputs = postprocess_pepper(options)
    options.pepper_variant_calling = pepper_outputs["variant_calling"]
    options.pepper_variant_calling_snp = pepper_outputs["snp"]
    options.pepper_variant_calling_indel = pepper_outputs["indel"]
    options.pepper_full_vcf = pepper_outputs["full"]
    options.pepper_vcf_only_pepper = pepper_outputs["pepper"]

    options.deepvariant_output = None
    options.deepvariant_output_snp = None
    options.deepvariant_output_indel = None
    options.margin_output = None

    if not options.only_pepper:
        if not options.dry:
            _require_file(options.margin_haplotag_model, "Margin haplotag model")
        options.margin_output = _run_margin_haplotag(options)

    if not options.only_pepper and not options.gvcf:
        options.proposed_variants = options.pepper_variant_calling
    else:
        _log("INFO: GVCF OPTION IS ON, FULL RE-GENOTYPING WILL BE PERFORMED.")
        options.proposed_variants = options.pepper_full_vcf

    if not options.only_pepper and not options.only_haplotag:
        if options.dv_model:
            options.deepvariant_output_filename = "DEEPVARIANT_OUTPUT"
            options.deepvariant_output = _run_deepvariant(options, "DEEPVARIANT_OUTPUT", "5_DeepVariant")
            options.final_output_vcf = _run_merge(options, snp_indel_separate=False)
        elif not options.gvcf:
            options.proposed_variants = options.pepper_variant_calling_snp
            options.dv_model = options.dv_model_snp
            options.dv_alt_aligned_pileup = options.dv_alt_aligned_pileup_snp
            options.deepvariant_output_filename_snp = "DEEPVARIANT_OUTPUT_SNP"
            options.deepvariant_output_snp = _run_deepvariant(options, "DEEPVARIANT_OUTPUT_SNP", "5.1_DeepVariant_SNP")

            options.proposed_variants = options.pepper_variant_calling_indel
            options.dv_model = options.dv_model_indel
            options.dv_alt_aligned_pileup = options.dv_alt_aligned_pileup_indel
            options.deepvariant_output_filename_indel = "DEEPVARIANT_OUTPUT_INDEL"
            options.deepvariant_output_indel = _run_deepvariant(options, "DEEPVARIANT_OUTPUT_INDEL", "5.2_DeepVariant_INDEL")
            options.final_output_vcf = _run_merge(options, snp_indel_separate=True)
        else:
            options.proposed_variants = options.pepper_full_vcf
            options.dv_model = options.dv_model_snp
            options.dv_alt_aligned_pileup = options.dv_alt_aligned_pileup_indel
            options.deepvariant_output_filename = "DEEPVARIANT_OUTPUT"
            options.deepvariant_output = _run_deepvariant(options, "DEEPVARIANT_OUTPUT", "5_DeepVariant")
            options.final_output_vcf = _run_merge(options, snp_indel_separate=False)

        if options.phased_output:
            if not options.dry:
                _require_file(options.margin_phase_model, "Margin phase model")
            options.final_output_vcf_phased = options.final_vcf_name
            phase_args, phased_vcf, bgzip_args, tabix_args = get_margin_phase_command(options)
            _run_stage("7_margin_phase", phase_args, options.output_dir + "/logs/7_margin_phase.log", options)
            if not options.dry:
                _ensure_outputs([phased_vcf], "Margin phase")
            _run_stage("7_margin_phase_bgzip", bgzip_args, options.output_dir + "/logs/7_margin_phase.bgzip.log", options)
            if not options.dry:
                _ensure_outputs([phased_vcf + ".gz"], "bgzip phased VCF")
            _run_stage("7_margin_phase_tabix", tabix_args, options.output_dir + "/logs/7_margin_phase.tabix.log", options)
            if not options.dry:
                _ensure_outputs([phased_vcf + ".gz.tbi"], "tabix phased VCF")

    postprocess_variant_call(options)

    end_time = time.time()
    mins = int((end_time - start_time) / 60)
    secs = int((end_time - start_time)) % 60
    _log("INFO: TOTAL ELAPSED TIME FOR VARIANT CALLING: %d Min %d Sec" % (mins, secs))


def run_variant_calling(options):
    try:
        _run_variant_calling(options)
    except PipelineError as exc:
        _log("ERROR: " + str(exc))
        raise SystemExit(1)


def add_variant_call_arguments(parser):
    """
    Add arguments to a parser for sub-command "variant call"
    :param parser: argparse object
    :return:
    """
    required = parser.add_argument_group('Required Arguments')
    required.add_argument(
        "-b",
        "--bam",
        type=str,
        required=True,
        help="Alignment containing mapping between reads and a reference."
    )
    required.add_argument(
        "-f",
        "--fasta",
        type=str,
        required=True,
        help="A reference file in FASTA format."
    )
    required.add_argument(
        "-o",
        "--output_dir",
        type=str,
        required=True,
        help="Path to output directory."
    )
    required.add_argument(
        "-t",
        "--threads",
        required=True,
        type=int,
        help="Number of threads to use."
    )

    optional = parser.add_argument_group('Optional arguments')
    optional.add_argument(
        "-r",
        "--region",
        type=str,
        default=None,
        help="Region in [contig_name:start-end] format. Default is None."
    )
    optional.add_argument(
        "-g",
        "--gpu",
        default=False,
        action='store_true',
        required=False,
        help="If set then will use GPUs for inference. CUDA required."
    )
    optional.add_argument(
        "--gvcf",
        default=False,
        dest='gvcf',
        action='store_true',
        required=False,
        help="If set then a gVCF output will be generated."
    )
    optional.add_argument(
        "-s",
        "--sample_name",
        type=str,
        required=False,
        default="Sample",
        help="Name of the sample to put in the output VCF."
    )
    optional.add_argument(
        "--only_pepper",
        default=False,
        action='store_true',
        required=False,
        help="If set then pipeline will stop after PEPPER."
    )
    optional.add_argument(
        "--only_haplotag",
        default=False,
        action='store_true',
        required=False,
        help="If set then pipeline will stop after Margin haplotag stage."
    )
    optional.add_argument(
        "--phased_output",
        default=False,
        action='store_true',
        required=False,
        help="If set then Margin phase will generate a phased VCF and BAM at the end when --phased_output is set."
    )
    optional.add_argument(
        "--skip_final_phased_bam",
        default=False,
        action='store_true',
        required=False,
        help="If true with phased output then the final output will not have a bam file when --phased_output is set."
    )
    optional.add_argument(
        "-p",
        "--output_prefix",
        type=str,
        required=False,
        default="PEPPER_MARGIN_DEEPVARIANT_FINAL_OUTPUT",
        help="Prefix for output filename. Do not include extension in prefix."
    )
    optional.add_argument(
        "-k",
        "--keep_intermediate_bam_files",
        default=False,
        action='store_true',
        required=False,
        help="If true then intermediate haplotagged bam files will be kept in the intermediate files directory. Default: False"
    )

    optional.add_argument(
        "--dry",
        default=False,
        action='store_true',
        required=False,
        help="If true then only the commands will be printed. [Debugging]"
    )

    pepper = parser.add_argument_group('Arguments for PEPPER')
    pepper.add_argument(
        "--pepper_model",
        type=str,
        help="Use a custom PEPPER model."
    )
    pepper.add_argument(
        "--pepper_quantized",
        default=False,
        action='store_true',
        help="PEPPER: Use quantization for inference while on CPU inference mode. Speeds up inference. Default is True."
    )
    pepper.add_argument(
        "--no_pepper_quantized",
        dest='pepper_quantized',
        default=False,
        action='store_false',
        help="Do not use quantization for inference while on CPU inference mode. Speeds up inference."
    )
    pepper.add_argument(
        "--pepper_downsample_rate",
        type=float,
        default=None,
        help="Downsample rate of reads while generating images. Default is 1.0"
    )
    pepper.add_argument(
        "--pepper_region_size",
        type=int,
        required=False,
        default=None,
        help="Region size in bp used to chunk the genome. Default is 100000."
    )
    pepper.add_argument(
        "--pepper_include_supplementary",
        default=False,
        action='store_true',
        help="If true then supplementary reads will be used. Default is False."
    )
    pepper.add_argument(
        "--pepper_min_mapq",
        type=int,
        required=False,
        default=None,
        help="Minimum mapping quality for read to be considered valid. Default is 5"
    )
    pepper.add_argument(
        "--pepper_min_snp_baseq",
        type=int,
        required=False,
        default=None,
        help="Minimum base quality for base to be considered valid for SNP. Default is 1"
    )
    pepper.add_argument(
        "--pepper_min_indel_baseq",
        type=int,
        required=False,
        default=None,
        help="Minimum base quality for base to be considered valid for INDELs."
    )
    pepper.add_argument(
        "--pepper_snp_frequency",
        type=float,
        required=False,
        default=None,
        help="Minimum SNP frequency for a site to be considered to have a variant."
    )
    pepper.add_argument(
        "--pepper_insert_frequency",
        type=float,
        required=False,
        default=None,
        help="Minimum insert frequency for a site to be considered to have a variant."
    )
    pepper.add_argument(
        "--pepper_delete_frequency",
        type=float,
        required=False,
        default=None,
        help="Minimum delete frequency for a site to be considered to have a variant."
    )
    pepper.add_argument(
        "--pepper_min_coverage_threshold",
        type=int,
        required=False,
        default=None,
        help="Minimum delete frequency for a site to be considered to have a variant."
    )
    pepper.add_argument(
        "--pepper_candidate_support_threshold",
        type=int,
        required=False,
        default=None,
        help="Minimum number of reads supporting a variant to be considered as a candidate."
    )
    pepper.add_argument(
        "--pepper_snp_candidate_frequency_threshold",
        type=float,
        required=False,
        default=None,
        help="Minimum frequency for a SNP candidate to be considered to be a variant."
    )
    pepper.add_argument(
        "--pepper_indel_candidate_frequency_threshold",
        type=float,
        required=False,
        default=None,
        help="Minimum frequency for an INDEL candidate to be considered to be a variant."
    )
    pepper.add_argument(
        "--pepper_skip_indels",
        default=False,
        action='store_true',
        help="If set then INDEL calling will be skipped."
    )
    pepper.add_argument(
        "--pepper_allowed_multiallelics",
        required=False,
        type=int,
        default=None,
        help="Max allowed multiallelic variants per site."
    )
    pepper.add_argument(
        "--pepper_snp_p_value",
        required=False,
        type=float,
        default=None,
        help="Predicted value used for a SNP to be considered a candidate."
    )
    pepper.add_argument(
        "--pepper_insert_p_value",
        required=False,
        type=float,
        default=None,
        help="Predicted value used for a insert to be considered a candidate."
    )
    pepper.add_argument(
        "--pepper_delete_p_value",
        required=False,
        type=float,
        default=None,
        help="Predicted value used for a delete to be considered a candidate."
    )
    pepper.add_argument(
        "--pepper_snp_p_value_in_lc",
        required=False,
        type=float,
        default=None,
        help="Predicted value used for a SNP to be considered a candidate in low complexity regions."
    )
    pepper.add_argument(
        "--pepper_insert_p_value_in_lc",
        required=False,
        type=float,
        default=None,
        help="Predicted value used for an insert to be considered a candidate in low complexity regions."
    )
    pepper.add_argument(
        "--pepper_delete_p_value_in_lc",
        required=False,
        type=float,
        default=None,
        help="Predicted value used for a delete to be considered a candidate in low complexity regions."
    )
    pepper.add_argument(
        "--pepper_snp_q_cutoff",
        required=False,
        type=float,
        default=None,
        help="GQ cutoff for a SNP variant to be re-genotyped with DeepVariant. Variants with GQ below this will be re-genotyped."
    )
    pepper.add_argument(
        "--pepper_indel_q_cutoff",
        required=False,
        type=float,
        default=None,
        help="GQ cutoff for an INDEL variant to be re-genotyped with DeepVariant. Variants with GQ below this will be re-genotyped."
    )
    pepper.add_argument(
        "--pepper_snp_q_cutoff_in_lc",
        required=False,
        type=float,
        default=None,
        help="GQ cutoff for a SNP variant in low complexity region to be re-genotyped with DeepVariant. Variants with GQ below this will be re-genotyped."
    )
    pepper.add_argument(
        "--pepper_indel_q_cutoff_in_lc",
        required=False,
        type=float,
        default=None,
        help="GQ cutoff for an INDEL variant in low complexity region to be re-genotyped with DeepVariant. Variants with GQ below this will be re-genotyped."
    )
    pepper.add_argument(
        "--pepper_report_snp_above_freq",
        required=False,
        type=float,
        default=None,
        help="Report all SNPs above frequency for re-genotyping even if the predicted value is low. Set 0 to disable this."
    )
    pepper.add_argument(
        "--pepper_report_indel_above_freq",
        required=False,
        type=float,
        default=None,
        help="Report all INDELs above frequency for re-genotyping even if the predicted value is low. Set 0 to disable this."
    )

    margin = parser.add_argument_group('Arguments for Margin')
    margin.add_argument(
        "--margin_haplotag_model",
        type=str,
        help="Custom margin model."
    )
    margin.add_argument(
        "--margin_phase_model",
        type=str,
        help="Custom margin model."
    )

    deepvariant = parser.add_argument_group('Arguments for DeepVariant')
    deepvariant.add_argument(
        "--dv_model",
        default=None,
        type=str,
        help="Custom DeepVariant model. If this parameter is set, then one model will be used for both SNP and INDEL calling."
    )
    deepvariant.add_argument(
        "--dv_model_snp",
        default=None,
        type=str,
        help="Custom DeepVariant model for calling SNP calling."
    )
    deepvariant.add_argument(
        "--dv_model_indel",
        default=None,
        type=str,
        help="Custom DeepVariant model for calling INDEL calling."
    )
    deepvariant.add_argument(
        "--dv_alt_aligned_pileup",
        type=str,
        default=None,
        required=False,
        help="DeepVariant alt_align_pileup used for make_examples associated model: dv_model."
    )
    deepvariant.add_argument(
        "--dv_alt_aligned_pileup_snp",
        type=str,
        default=None,
        required=False,
        help="DeepVariant alt_align_pileup used for make_examples for snp calling associated model: dv_model_snp."
    )
    deepvariant.add_argument(
        "--dv_alt_aligned_pileup_indel",
        type=str,
        default=None,
        required=False,
        help="DeepVariant alt_align_pileup used for make_examples for indel calling associated model: dv_model_indel."
    )
    deepvariant.add_argument(
        "--dv_pileup_image_width",
        type=int,
        default=None,
        required=False,
        help="DeepVariant image width."
    )
    deepvariant.add_argument(
        "--dv_realign_reads",
        type=str,
        default=None,
        required=False,
        help="If true then local read alingment will be performed. [set: true/false]"
    )
    deepvariant.add_argument(
        "--dv_partition_size",
        type=int,
        default=None,
        required=False,
        help="DeepVariant partition_size used for make_examples."
    )
    deepvariant.add_argument(
        "--dv_min_mapping_quality",
        type=int,
        default=None,
        required=False,
        help="DeepVariant minimum mapping quality."
    )
    deepvariant.add_argument(
        "--dv_min_base_quality",
        type=int,
        default=None,
        required=False,
        help="DeepVariant minimum base quality."
    )
    deepvariant.add_argument(
        "--dv_vsc_min_fraction_indels",
        type=float,
        default=None,
        required=False,
        help="DeepVariant minimum vsc fraction for indels."
    )
    deepvariant.add_argument(
        "--dv_vsc_min_fraction_snps",
        type=float,
        default=None,
        required=False,
        help="DeepVariant minimum vsc fraction for snps."
    )
    deepvariant.add_argument(
        "--dv_sort_by_haplotypes",
        type=str,
        default=None,
        required=False,
        help="If true then haplotype sorting will be used. [set: true/false]"
    )
    deepvariant.add_argument(
        "--dv_parse_sam_aux_fields",
        type=str,
        default=None,
        required=False,
        help="If true then auxiliary field parsing is enabled. [set: true/false]"
    )
    deepvariant.add_argument(
        "--dv_add_hp_channel",
        type=str,
        default=None,
        required=False,
        help="If true then hp channel will be added. [set: true/false]"
    )
    deepvariant.add_argument(
        "--dv_use_hp_information",
        type=str,
        default=None,
        required=False,
        help="If true then hp information will be properly used. [set: true/false]"
    )
    deepvariant.add_argument(
        "--dv_use_multiallelic_mode",
        type=str,
        default=None,
        required=False,
        help="If true multiallelic model will be used during post-processing. [set: true/false]"
    )

    profile_group = required.add_mutually_exclusive_group(required=True)
    profile_group.add_argument("--ont_r9_guppy5_sup",
                               default=False,
                               action='store_true',
                               help="Set to call variants on R9.4.1 Guppy 5+/6+ sup/hac Oxford Nanopore reads.")
    profile_group.add_argument("--ont_r10_q20",
                               default=False,
                               action='store_true',
                               help="Set to call variants on R10.4 Q20 Oxford Nanopore reads. "
                                    "(Not staged by this conda bundle; fails clearly.)")
    profile_group.add_argument("--hifi",
                               default=False,
                               action='store_true',
                               help="Set to call variants on PacBio HiFi reads. "
                                    "(Not staged by this conda bundle; fails clearly.)")

    optional.add_argument(
        '-h',
        '--help',
        action='help',
        default=argparse.SUPPRESS,
        help='Show this text and exit.'
    )

    return parser


def boolean_string(s):
    """
    https://stackoverflow.com/questions/44561722/why-in-argparse-a-true-is-always-true
    :param s: string holding boolean value
    :return:
    """
    if s.lower() not in {'false', 'true', '1', 't', '0', 'f'}:
        raise ValueError('Not a valid boolean string')
    return s.lower() == 'true' or s.lower() == 't' or s.lower() == '1'


def main():
    """
    Main interface for PEPPER-MARGIN-DeepVariant. The submodules supported as of now are these:
    1) Variant call
    2) Phase
    3) Polish
    """
    parser = argparse.ArgumentParser(description='Run PEPPER-Margin-DeepVariant for variant calling.\n'
                                                 'Example run: run_pepper_margin_deepvariant -b <BAM> -f <FASTA> -o <OUTPUT_DIR> -t <THREADS> <--ont_r9_guppy5_sup/--ont_r10_q20/--hifi>'
                                                 'OUTPUT FILE DESCRIPTION:\n'
                                                 '1) OUTPUT_DIR/PEPPER_MARGIN_DEEPVARIANT_FINAL_OUTPUT.vcf.gz: Final output file. Filename can be changed with -p option.\n'
                                                 '2) OUTPUT_DIR/PEPPER_MARGIN_DEEPVARIANT_FINAL_OUTPUT.visual_report.html: Basic variant statistics of the output file.\n'
                                                 'Intermediate output files:\n'
                                                 '1) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_FULL.vcf.gz: Full set of variants from PEPPER.\n'
                                                 '2) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_OUTPUT_PEPPER.vcf.gz: Variants from PEPPER that will NOT be re-genotyped with DeepVariant.\n'
                                                 '3) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_OUTPUT_VARIANT_CALLING.vcf.gz: All variants from PEPPER that will be re-genotyped with DeepVariant.\n'
                                                 '4) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_SNPs.vcf.gz: SNP variants from PEPPER that will be re-genotyped with DeepVariant.\n'
                                                 '5) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_INDEL.vcf.gz: INDEL variants from PEPPER that will be re-genotyped with DeepVariant.\n'
                                                 '6) OUTPUT_DIR/intermediate_files/DEEPVARIANT_OUTPUT_SNP.vcf.gz: SNP variants reported by PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_SNPs re-genotyped with DeepVariant\n'
                                                 '7) OUTPUT_DIR/intermediate_files/DEEPVARIANT_OUTPUT_INDEL.vcf.gz: INDEL variants reported by PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_SNPs re-genotyped with DeepVariant\n'
                                                 '8) OUTPUT_DIR/intermediate_files/DEEPVARIANT_OUTPUT.vcf.gz: Variants reported by PEPPER_VARIANT_OUTPUT_VARIANT_CALLING re-genotyped with DeepVariant\n'
                                                 'Note 1: DEEPVARIANT_OUTPUT_SNP.vcf.gz and DEEPVARIANT_OUTPUT_INDEL.vcf.gz is subset of PEPPER_VARIANT_OUTPUT_VARIANT_CALLING.vcf.gz.\n'
                                                 'Note 2: DEEPVARIANT_OUTPUT.vcf.gz only exists if we use PEPPER_VARIANT_OUTPUT_VARIANT_CALLING.vcf.gz as candidates and do not do SNP and INDEL calling separately.\n'
                                                 'Note 3: The final PEPPER_MARGIN_DEEPVARIANT_FINAL_OUTPUT.vcf.gz file is generated by merging PEPPER_VARIANT_OUTPUT_PEPPER.vcf.gz and DEEPVARIANT_OUTPUT* files.\n',
                                     formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument(
        "--version",
        default=False,
        action='store_true',
        help="Show version."
    )

    subparsers = parser.add_subparsers(dest='sub_command')
    subparsers.required = False

    parser_call_variant = subparsers.add_parser('call_variant', description='Run PEPPER-Margin-DeepVariant for variant calling.\n'
                                                                            'Example run: run_pepper_margin_deepvariant -b <BAM> -f <FASTA> -o <OUTPUT_DIR> -t <THREADS> <--ont_r9_guppy5_sup/--ont_r10_q20/--hifi>\n'
                                                                            'Output file description:\n'
                                                                            '1) OUTPUT_DIR/PEPPER_MARGIN_DEEPVARIANT_FINAL_OUTPUT.vcf.gz: Final output file. Filename can be changed with -p option.\n'
                                                                            '2) OUTPUT_DIR/PEPPER_MARGIN_DEEPVARIANT_FINAL_OUTPUT.visual_report.html: Basic variant statistics of the output file.\n'
                                                                            'Intermediate output files:\n'
                                                                            '1) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_FULL.vcf.gz: Full set of variants from PEPPER.\n'
                                                                            '2) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_OUTPUT_PEPPER.vcf.gz: Variants from PEPPER that will NOT be re-genotyped with DeepVariant.\n'
                                                                            '3) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_OUTPUT_VARIANT_CALLING.vcf.gz: All variants from PEPPER that will be re-genotyped with DeepVariant.\n'
                                                                            '4) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_SNPs.vcf.gz: SNP variants from PEPPER that will be re-genotyped with DeepVariant.\n'
                                                                            '5) OUTPUT_DIR/intermediate_files/PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_INDEL.vcf.gz: INDEL variants from PEPPER that will be re-genotyped with DeepVariant.\n'
                                                                            '6) OUTPUT_DIR/intermediate_files/DEEPVARIANT_OUTPUT_SNP.vcf.gz: SNP variants reported by PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_SNPs re-genotyped with DeepVariant\n'
                                                                            '7) OUTPUT_DIR/intermediate_files/DEEPVARIANT_OUTPUT_INDEL.vcf.gz: INDEL variants reported by PEPPER_VARIANT_OUTPUT_VARIANT_CALLING_SNPs re-genotyped with DeepVariant\n'
                                                                            '8) OUTPUT_DIR/intermediate_files/DEEPVARIANT_OUTPUT.vcf.gz: Variants reported by PEPPER_VARIANT_OUTPUT_VARIANT_CALLING re-genotyped with DeepVariant\n'
                                                                            'Note 1: DEEPVARIANT_OUTPUT_SNP.vcf.gz and DEEPVARIANT_OUTPUT_INDEL.vcf.gz is subset of PEPPER_VARIANT_OUTPUT_VARIANT_CALLING.vcf.gz.\n'
                                                                            'Note 2: DEEPVARIANT_OUTPUT.vcf.gz only exists if we use PEPPER_VARIANT_OUTPUT_VARIANT_CALLING.vcf.gz as candidates and do not do SNP and INDEL calling separately.\n'
                                                                            'Note 3: The final PEPPER_MARGIN_DEEPVARIANT_FINAL_OUTPUT.vcf.gz file is generated by merging PEPPER_VARIANT_OUTPUT_PEPPER.vcf.gz and DEEPVARIANT_OUTPUT* files.\n'

                                                , add_help=False, formatter_class=argparse.RawTextHelpFormatter)
    add_variant_call_arguments(parser_call_variant)

    options, unparsed = parser.parse_known_args()

    if options.sub_command == 'call_variant':
        sys.stderr.write("[" + str(datetime.now().strftime('%m-%d-%Y %H:%M:%S')) + "] INFO: VARIANT CALLING MODULE SELECTED\n")
        sys.stderr.flush()
        run_variant_calling(options)
    elif options.version is True:
        print("VERSION: ", __version__)
    else:
        sys.stderr.write("ERROR: NO SUBCOMMAND SELECTED. PLEASE SELECT ONE OF THE AVAILABLE SUB-COMMANDS.\n")
        parser.print_help()
        print("Example run: run_pepper_margin_deepvariant -b <BAM> -f <FASTA> -o <OUTPUT_DIR> -t <THREADS> <--ont_r9_guppy5_sup/--ont_r10_q20/--hifi>\n")


if __name__ == '__main__':
    main()
