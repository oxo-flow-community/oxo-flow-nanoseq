#!/usr/bin/env bash
# Build the barcode -> condition/replicate map from a validated samplesheet.
#
# The validated samplesheet written by check_samplesheet.py has columns
# sample,barcode,input_file,fasta,gtf,is_transcripts,nanopolish_fast5 where
# sample is "<condition>_R<replicate>". Differential/modification analyses
# must key samples by that condition (not by barcode) so biological
# replicates are grouped correctly.
set -euo pipefail

if [ "$#" -ne 2 ]; then
    echo "usage: sample_conditions.sh VALIDATED_SAMPLESHEET OUT_TSV" >&2
    exit 2
fi
sheet=$1
out=$2
if [ ! -f "$sheet" ] || [ ! -s "$sheet" ]; then
    echo "sample_conditions: validated samplesheet is missing/empty: $sheet" >&2
    exit 1
fi
out_dir=$(dirname "$out")
mkdir -p "$out_dir"
tmp="${out}.tmp.$$"
cleanup_tmp() { rm -f -- "$tmp"; }
trap cleanup_tmp EXIT

awk -F',' '
BEGIN { OFS="\t" }
NR == 1 {
    si = 0; bi = 0
    for (i = 1; i <= NF; i++) {
        h = $i
        sub(/\r$/, "", h)
        gsub(/^[ \t]+|[ \t]+$/, "", h)
        if (h == "sample") si = i
        if (h == "barcode") bi = i
    }
    if (si == 0 || bi == 0) {
        print "sample_conditions: validated samplesheet lacks sample/barcode header" > "/dev/stderr"
        exit 2
    }
    print "sample_id", "barcode", "condition", "replicate"
    next
}
{
    sub(/\r$/, "", $0)
    if (NF < 2) next
    s = $si; b = $bi
    gsub(/^[ \t]+|[ \t]+$/, "", s)
    gsub(/^[ \t]+|[ \t]+$/, "", b)
    if (s == "" || b == "") {
        print "sample_conditions: empty sample or barcode in row " NR > "/dev/stderr"
        exit 3
    }
    if (s !~ /_R[0-9]+$/) {
        print "sample_conditions: sample id lacks _R<replicate> suffix: " s > "/dev/stderr"
        exit 3
    }
    cond = s
    sub(/_R[0-9]+$/, "", cond)
    rep = s
    sub(/^.*_R/, "", rep)
    if (b in seen) {
        print "sample_conditions: duplicate barcode " b " (rows " seen[b] " and " NR ")" > "/dev/stderr"
        exit 3
    }
    seen[b] = NR
    rows++
    print s, b, cond, rep
}
END {
    if (rows == 0) {
        print "sample_conditions: validated samplesheet has no data rows" > "/dev/stderr"
        exit 3
    }
}
' "$sheet" > "$tmp"

[ "$(wc -l < "$tmp")" -ge 2 ] || {
    echo "sample_conditions: no sample rows emitted" >&2
    exit 1
}
mv -f "$tmp" "$out"
trap - EXIT
