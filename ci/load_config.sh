#!/usr/bin/env bash
# Load ci/common.cfg (or $PREMERGE_CONFIG). In GitHub Actions every key is exported to the
# following steps through $GITHUB_ENV, so a workflow can use ${{ env.PYTHON_VERSION }} etc.
# Also writes PYTHON_MATRIX_JSON (e.g. ["3.10","3.11","3.12"]) for a job matrix via $GITHUB_OUTPUT.
set -euo pipefail
cfg="${PREMERGE_CONFIG:-$(git rev-parse --show-toplevel 2>/dev/null || pwd)/ci/common.cfg}"
[ -f "$cfg" ] || { echo "load_config: $cfg not found"; exit 1; }
# shellcheck disable=SC1090
. "$cfg"
keys=$(grep -oE '^[A-Z_][A-Z0-9_]*=' "$cfg" | tr -d '=')
json="[$(for v in ${PYTHON_MATRIX:-}; do printf '"%s",' "$v"; done | sed 's/,$//')]"
echo "config: $cfg"
for k in $keys; do
  printf '  %-18s %s\n' "$k" "${!k}"
  [ -n "${GITHUB_ENV:-}" ] && echo "$k=${!k}" >> "$GITHUB_ENV"
done
printf '  %-18s %s\n' PYTHON_MATRIX_JSON "$json"
[ -n "${GITHUB_ENV:-}" ] && echo "PYTHON_MATRIX_JSON=$json" >> "$GITHUB_ENV"
[ -n "${GITHUB_OUTPUT:-}" ] && { echo "python_matrix=$json" >> "$GITHUB_OUTPUT"; echo "python_version=$PYTHON_VERSION" >> "$GITHUB_OUTPUT"; }
exit 0
