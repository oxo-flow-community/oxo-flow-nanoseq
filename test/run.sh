#!/usr/bin/env bash
# Acceptance test for oxo-flow-nanoseq port (nf-core/nanoseq 3.1.0).
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
FIXTURE_ARGS=$(cat test/fixtures/fixture.args)
TMPD=$(mktemp -d)
trap 'rm -rf "$TMPD"' EXIT

echo "==> guard: no container directives in *.oxoflow (all rules run on conda/pixi)"
container_hits=$(grep -rnE '\b(docker|singularity)[[:space:]]*=' --include='*.oxoflow' . || true)
if [ -n "$container_hits" ]; then
  echo "container directives remain in workflow files:"
  echo "$container_hits"
  exit 1
fi

echo "==> offline assertions (defaults, fixture overrides, README, strict shells, metadata)"
python3 test/check_port.py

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
