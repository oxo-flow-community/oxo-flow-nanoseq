#!/usr/bin/env python
"""Write the xPore diffmod config from dataprep dirs and condition metadata.

Each dataprep directory is named by barcode in this port. Conditions must
come from the validated samplesheet mapping (sample_conditions.sh), not
from the barcode basename: treating every barcode as its own condition
leaves xPore with no biological replicates.
"""
import argparse
import csv
import os
import sys


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Create an xPore diffmod YAML config."
    )
    parser.add_argument(
        "--conditions",
        required=True,
        metavar="TSV",
        help="Condition map TSV emitted by scripts/sample_conditions.sh",
    )
    parser.add_argument("outfile_name", help="Output YAML path")
    parser.add_argument(
        "samples",
        nargs="+",
        metavar="PATH,BARCODE",
        help="Dataprep directory path and its barcode",
    )
    return parser.parse_args(argv)


def load_conditions(path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        raise ValueError("condition map is missing/empty: %s" % path)
    with open(path, "r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        missing = [name for name in ("barcode", "condition", "replicate")
                   if name not in fields]
        if missing:
            raise ValueError(
                "condition map lacks column(s): %s" % ", ".join(missing)
            )
        mapping = {}
        for row in reader:
            barcode = (row.get("barcode") or "").strip()
            condition = (row.get("condition") or "").strip()
            if not barcode or not condition:
                continue
            if barcode in mapping:
                raise ValueError("duplicate barcode in condition map: %s" % barcode)
            mapping[barcode] = condition
    if not mapping:
        raise ValueError("condition map contains no rows: %s" % path)
    if len(set(mapping.values())) < 2:
        raise ValueError(
            "xPore diffmod requires at least two conditions in the samplesheet mapping"
        )
    return mapping


def main(argv=None):
    args = parse_args(argv)
    try:
        conditions = load_conditions(args.conditions)
        grouped = {}
        order = []
        for item in args.samples:
            parts = item.strip("[]").split(",")
            if len(parts) != 2:
                raise ValueError("sample argument must be PATH,BARCODE: %r" % item)
            path_to_sample, barcode = parts[0], parts[1].strip()
            if barcode not in conditions:
                raise ValueError(
                    "barcode %s is not present in the condition map" % barcode
                )
            condition = conditions[barcode]
            if condition not in grouped:
                grouped[condition] = []
                order.append(condition)
            grouped[condition].append(path_to_sample)

        if len(grouped) < 2:
            raise ValueError(
                "xPore diffmod requires samples from at least two conditions"
            )
        counts = [len(grouped[condition]) for condition in order]
        with_replicates = all(count >= 2 for count in counts)
        note = (
            "Pairwise comparison with replicates with default parameter setting."
            if with_replicates
            else "Pairwise comparison without replicates with default parameter setting."
        )
        with open(args.outfile_name, "w") as outfile:
            outfile.write("notes: " + note + "\n\n" + "data:\n")
            for condition in order:
                outfile.write("    " + condition + ":\n")
                for index, sample in enumerate(grouped[condition], start=1):
                    outfile.write(
                        "        rep%d: %s\n" % (index, sample)
                    )
            outfile.write(
                "\nout: ./diffmod_outputs\n\nmethod:"
                "\n    prefiltering:"
                "\n        method: t-test"
                "\n        threshold: 0.1\n\n"
            )
    except (OSError, ValueError) as exc:
        sys.stderr.write("create_yml.py: %s\n" % exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
