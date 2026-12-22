#!/usr/bin/env bash
# Acceptance test for oxo-flow-nanoseq port (nf-core/nanoseq 3.1.0).
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
FIXTURE_ARGS=$(cat test/fixtures/fixture.args)
TMPD=$(mktemp -d)
trap 'rm -rf "$TMPD"' EXIT

echo "==> guard: no container directives in tracked *.oxoflow (all rules run on conda/pixi)"
# Scope to tracked workflow files: CI clones the engine under oxo-flow-src/
# inside the repo root and its templates legitimately contain container
# directives; untracked files must not trip this guard.
workflow_files=$(git ls-files '*.oxoflow')
if [ -z "$workflow_files" ]; then
  echo "guard: no tracked *.oxoflow files found (run from the repository checkout)"
  exit 1
fi
container_hits=$(git ls-files -z '*.oxoflow' | xargs -0 grep -nHE '\b(docker|singularity)[[:space:]]*=' || true)
if [ -n "$container_hits" ]; then
  echo "container directives remain in workflow files:"
  echo "$container_hits"
  exit 1
fi

echo "==> offline assertions (defaults, fixture overrides, README, strict shells, metadata)"
python3 test/check_port.py

echo "==> engine-floor and documented-feature probes"
OXO="$OXO" python3 test/engine_floor_probe.py

echo "==> PEPPER wrapper failure-injection tests"
python3 test/test_pepper_wrapper.py

echo "==> PEPPER installer pin/cache/extraction helper tests"
python3 test/test_pepper_setup.py

echo "==> executable branch tests (all 55 rules, stubbed boundaries + engine plan gates)"
OXO="$OXO" python3 test/test_branch_rules.py

echo "==> G2 scientific-audit regression tests (condition metadata, skip_demux staging, barcodes, MultiQC, RNA fixture)"
OXO="$OXO" python3 -B test/test_audit_g2.py

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
# oxo-flow v0.11.0 prints the plan to stderr; capture both streams
"$OXO" dry-run main.oxoflow --samples first:1 > "$TMPD/dryrun.txt" 2>&1
grep -Eq "would execute|To execute:" "$TMPD/dryrun.txt"

echo "==> dry-run with fixture overrides (test/fixtures/fixture.args)"
# The shipped barcode-only fixture needs RBK001 + qcat --simple; the
# workflow defaults stay upstream-faithful (Auto + EPI2ME).
# shellcheck disable=SC2086
"$OXO" dry-run main.oxoflow --samples first:1 $FIXTURE_ARGS > "$TMPD/dryrun-fixture.txt" 2>&1
grep -Eq "would execute|To execute:" "$TMPD/dryrun-fixture.txt"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow 2>&1 | grep -q '{sample}' && { echo "unexpanded wildcards in debug output"; exit 1; } || true

echo "==> debug: default qcat command uses the upstream-faithful Auto kit"
"$OXO" debug main.oxoflow --rule qcat > "$TMPD/debug-qcat.txt" 2>&1
grep -q -- "--kit Auto" "$TMPD/debug-qcat.txt"

echo "PASS"
