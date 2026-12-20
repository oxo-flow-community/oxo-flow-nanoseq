#!/usr/bin/env python3
"""Stage a pre-split FASTQ for one barcode at its canonical qcat path.

Used by the fastq_stage rule when skip_demultiplexing=true. The per-sample
source path comes from the validated samplesheet input_file column (the
upstream nf-core/nanoseq contract), with an optional pre_split_fastq_dir
fallback for {barcode}.fastq[.gz] files. Output is written atomically as a
valid gzip FASTQ; missing/duplicate rows, empty inputs, and non-FASTQ
inputs fail closed without publishing a stale or partial output.
"""
import argparse
import csv
import gzip
import os
import shutil
import sys
import tempfile

FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")


def fail(message):
    sys.stderr.write("stage_presplit_fastq: %s\n" % message)
    return 1


def load_rows(path):
    with open(path, "r", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        missing = [name for name in ("barcode", "input_file") if name not in fields]
        if missing:
            raise ValueError(
                "validated samplesheet %s lacks column(s): %s" % (path, ", ".join(missing))
            )
        rows = []
        for row in reader:
            barcode = (row.get("barcode") or "").strip()
            input_file = (row.get("input_file") or "").strip()
            if not barcode:
                continue
            rows.append({"barcode": barcode, "input_file": input_file})
        if not rows:
            raise ValueError("validated samplesheet %s contains no sample rows" % path)
        return rows


def find_source(rows, barcode, fallback_dir):
    matches = [row for row in rows if row["barcode"] == barcode]
    if not matches:
        raise ValueError("barcode %s is not present in the samplesheet" % barcode)
    if len(matches) > 1:
        raise ValueError("barcode %s occurs more than once in the samplesheet" % barcode)
    raw = matches[0]["input_file"]
    if raw:
        return raw, "samplesheet input_file"
    if fallback_dir:
        for suffix in FASTQ_SUFFIXES:
            candidate = os.path.join(fallback_dir, barcode + suffix)
            if os.path.isfile(candidate):
                return candidate, "pre_split_fastq_dir"
        raise ValueError(
            "input_file is empty for barcode %s and no %s.fastq[.gz] exists in %s"
            % (barcode, barcode, fallback_dir)
        )
    raise ValueError(
        "input_file is empty for barcode %s and pre_split_fastq_dir is unset" % barcode
    )


def validate_fastq_stream(handle, label):
    """Validate the first FASTQ record (4-line layout, header, +, quality)."""
    lines = []
    for _ in range(4):
        raw = handle.readline()
        if not raw:
            break
        lines.append(raw.rstrip(b"\r\n"))
    if not lines or (len(lines) == 1 and not lines[0]):
        raise ValueError("input %s is empty" % label)
    if len(lines) < 4:
        raise ValueError("input %s is not a complete 4-line FASTQ record" % label)
    header, seq, plus, qual = lines
    if not header.startswith(b"@"):
        raise ValueError("input %s does not look like FASTQ (missing @ header)" % label)
    if not seq:
        raise ValueError("input %s has an empty FASTQ sequence line" % label)
    if not plus.startswith(b"+"):
        raise ValueError("input %s is not FASTQ (missing + separator)" % label)
    if not qual:
        raise ValueError("input %s has an empty FASTQ quality line" % label)
    if len(seq) != len(qual):
        raise ValueError(
            "input %s is not FASTQ (sequence/quality length mismatch)" % label
        )


def stage_fastq(source, output):
    lower = source.lower()
    if lower.endswith(".bam") or not lower.endswith(FASTQ_SUFFIXES):
        raise ValueError(
            "pre-split staging requires a FASTQ input (.fastq/.fq[.gz]); got %s" % source
        )
    if not os.path.isfile(source):
        raise ValueError("input FASTQ does not exist: %s" % source)
    if os.path.getsize(source) == 0:
        raise ValueError("input FASTQ is empty: %s" % source)
    out_dir = os.path.dirname(os.path.abspath(output))
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(prefix=".stage-fastq-", dir=out_dir)
    os.close(fd)
    try:
        if lower.endswith(".gz"):
            with gzip.open(source, "rb") as reader:
                validate_fastq_stream(reader, source)
            shutil.copyfile(source, tmp_path)
        else:
            with open(source, "rb") as reader:
                validate_fastq_stream(reader, source)
                reader.seek(0)
                with gzip.open(tmp_path, "wb") as writer:
                    shutil.copyfileobj(reader, writer)
        if os.path.getsize(tmp_path) == 0:
            raise ValueError("staged output is empty for %s" % output)
        os.replace(tmp_path, output)
    finally:
        if os.path.exists(tmp_path):
            os.unlink(tmp_path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samplesheet", required=True)
    parser.add_argument("--barcode", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--fallback-dir", default="")
    args = parser.parse_args(argv)
    try:
        if not os.path.isfile(args.samplesheet) or os.path.getsize(args.samplesheet) == 0:
            raise ValueError("validated samplesheet is missing/empty: %s" % args.samplesheet)
        rows = load_rows(args.samplesheet)
        source, origin = find_source(rows, args.barcode, args.fallback_dir)
        stage_fastq(source, args.output)
        sys.stderr.write(
            "fastq_stage: staged %s -> %s (%s)\n" % (source, args.output, origin)
        )
    except (OSError, ValueError, EOFError) as exc:
        return fail(str(exc))
    return 0


if __name__ == "__main__":
    sys.exit(main())
