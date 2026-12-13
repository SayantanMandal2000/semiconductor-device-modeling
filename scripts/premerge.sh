#!/usr/bin/env bash
# Pre-merge check: run locally what CI runs on GitHub, before you push or merge.
#
#   bash scripts/premerge.sh               # same as CI on a push (~25 min): lint, all pytest (slow included),
#                                          #   testbench smoke + workflow + compact (R_SD, virtual-source fit) + ac
#   bash scripts/premerge.sh --quick       # fast check (~6 min): lint, pytest without slow tests, smoke testbench
#   bash scripts/premerge.sh --full        # like a release tag / weekly run (~35 min): lint, all pytest, all testbench
#   bash scripts/premerge.sh --install-hook   # run --quick automatically before every `git push`
#
# Options: --keep-going (run every step even after a failure), --verbose (stream each step's
# output), -j N (testbench cases in parallel; default: CPU count, at most 4).
#
# Every step's output goes to test-results/premerge_<time>/; report.md there has the table of
# steps, the git state and the testbench workflow outputs (CSV tables). Exit code 0 = ready to push.
#
# In GitHub Actions (.github/workflows/premerge.yml) the same script runs unchanged; it detects
# CI (GITHUB_ACTIONS=true), compares against PREMERGE_BASE (the PR base or the previous commit),
# turns failures and warnings into annotations and writes report.md to the job summary.
set -uo pipefail

LEVEL=ci; KEEP_GOING=0; VERBOSE=0; JOBS=""
while [ $# -gt 0 ]; do
  case "$1" in
    --quick) LEVEL=quick ;;
    --ci) LEVEL=ci ;;
    --full) LEVEL=full ;;
    --keep-going) KEEP_GOING=1 ;;
    --verbose|-v) VERBOSE=1 ;;
    -j) JOBS="$2"; shift ;;
    --install-hook) INSTALL_HOOK=1 ;;
    -h|--help) sed -n '2,14p' "$0"; exit 0 ;;
    *) echo "premerge: unknown option $1 (see --help)"; exit 2 ;;
  esac
  shift
done

ROOT="$(git rev-parse --show-toplevel 2>/dev/null)" || { echo "premerge: run inside the repository"; exit 2; }
cd "$ROOT"

if [ "${INSTALL_HOOK:-0}" = 1 ]; then
  hook="$(git rev-parse --git-path hooks)/pre-push"
  cat > "$hook" <<'HOOK'
#!/usr/bin/env bash
# Installed by scripts/premerge.sh --install-hook. Skip once with: git push --no-verify
exec bash "$(git rev-parse --show-toplevel)/scripts/premerge.sh" --quick
HOOK
  chmod +x "$hook"
  echo "Installed $hook: every 'git push' now runs 'scripts/premerge.sh --quick' first."
  echo "Skip it once with 'git push --no-verify'; remove it with 'rm $hook'."
  exit 0
fi

# ------------------------------------------------------------------ setup
if command -v python >/dev/null 2>&1 && python -c 'import sys; sys.exit(sys.version_info < (3, 10))' 2>/dev/null; then
  PY=python
else
  PY=python3
fi
if [ -z "$JOBS" ]; then
  JOBS=$( (nproc || sysctl -n hw.ncpu || echo 2) 2>/dev/null | head -1 )
  [ "$JOBS" -gt 4 ] && JOBS=4
fi
case $LEVEL in
  quick) PYTEST_ARGS=(-m "not slow"); TB_TAG=smoke ;;
  ci)    PYTEST_ARGS=();              TB_TAG=smoke,workflow,compact,ac ;;
  full)  PYTEST_ARGS=();              TB_TAG=all ;;
esac
STAMP=$(date +%Y%m%d_%H%M%S)
OUT="test-results/premerge_$STAMP"
mkdir -p "$OUT"
CI=0; [ "${GITHUB_ACTIONS:-}" = true ] && CI=1
if [ -t 1 ] || [ $CI = 1 ]; then G=$'\e[32m'; R=$'\e[31m'; Y=$'\e[33m'; B=$'\e[1m'; N=$'\e[0m'; else G=; R=; Y=; B=; N=; fi
# annotate <error|warning> <message>: a GitHub annotation in CI, nothing locally
annotate() { [ $CI = 1 ] && echo "::$1 title=premerge::$2"; return 0; }

declare -a NAMES STATUS TIMES
FAILED=0; WARNED=0
record() { NAMES+=("$1"); STATUS+=("$2"); TIMES+=("$3"); }
warn() { echo "  ${Y}warning:${N} $*"; WARNED=$((WARNED + 1)); echo "- warning: $*" >> "$OUT/warnings.md"; annotate warning "$*"; }

# run_step <name> <log file> <command...>
run_step() {
  local name="$1" log="$OUT/$2"; shift 2
  if [ $FAILED -gt 0 ] && [ $KEEP_GOING = 0 ]; then record "$name" skipped 0; return; fi
  printf "%s▶ %s%s\n" "$B" "$name" "$N"
  local t0=$SECONDS rc
  if [ $VERBOSE = 1 ]; then "$@" 2>&1 | tee "$log"; rc=${PIPESTATUS[0]}
  else "$@" > "$log" 2>&1; rc=$?; fi
  local dt=$((SECONDS - t0))
  if [ $rc -eq 0 ]; then
    printf "  %sPASS%s  %ss  (%s)\n" "$G" "$N" "$dt" "$log"; record "$name" pass "$dt"
  else
    printf "  %sFAIL%s  %ss  exit %s  (%s)\n" "$R" "$N" "$dt" "$rc" "$log"
    [ $VERBOSE = 0 ] && { echo "  ---- last lines ----"; tail -n 25 "$log" | sed 's/^/  /'; echo "  --------------------"; }
    record "$name" FAIL "$dt"; FAILED=$((FAILED + 1)); annotate error "$name failed (exit $rc); see the job log"
  fi
}

echo "${B}premerge ($LEVEL)${N}  pytest ${PYTEST_ARGS[*]:-all}, testbench $TB_TAG, -j $JOBS  ->  $OUT"
echo

# ------------------------------------------------------------------ 1. repository checks
printf "%s▶ repository checks%s\n" "$B" "$N"
t0=$SECONDS; bad=0
BRANCH="${GITHUB_HEAD_REF:-${GITHUB_REF_NAME:-$(git rev-parse --abbrev-ref HEAD)}}"
[ "$BRANCH" = main ] && warn "you are on 'main', which is the frozen course repository; MOSFET work goes on 'mosfet'"
tracked=$(git ls-files logs sim-results tb-results test-results | head -5)
if [ -n "$tracked" ]; then
  echo "  ${R}generated files are tracked by git${N} (remove with 'git rm -r --cached <dir>'):"; echo "$tracked" | sed 's/^/    /'
  bad=1
fi
for d in logs/ sim-results/ tb-results/ test-results/; do
  git check-ignore -q "$d" 2>/dev/null || git check-ignore -q "${d}x" 2>/dev/null || warn "$d is not in .gitignore"
done
markers=$(git grep -nE '^(<<<<<<<|>>>>>>>)( |$)' 2>/dev/null | head -5)
if [ -n "$markers" ]; then echo "  ${R}merge-conflict markers:${N}"; echo "$markers" | sed 's/^/    /'; bad=1; fi
if ! git diff --check HEAD > "$OUT/whitespace.log" 2>&1; then
  warn "trailing whitespace or space errors in your changes (see $OUT/whitespace.log)"
fi
dirty=$(git status --porcelain --untracked-files=no | wc -l | tr -d ' ')
[ "$dirty" != 0 ] && [ $CI = 0 ] && warn "$dirty file(s) with uncommitted changes: the checks run on your working copy, not on the last commit"
pmmd_path=$($PY -c 'import pmmd, os; print(os.path.realpath(pmmd.__file__))' 2>/dev/null)
case "$pmmd_path" in
  "$(cd "$ROOT" && pwd -P)"/src/*) ;;
  "") echo "  ${R}pmmd is not installed${N}: run  pip install -e \".[dev]\""; bad=1 ;;
  *) warn "pmmd is imported from $pmmd_path, not from this checkout: run  pip install -e \".[dev]\"" ;;
esac
$PY -c 'import sys; sys.exit(sys.version_info < (3, 10))' || { echo "  ${R}Python 3.10 or newer is needed${N}"; bad=1; }
BASE="${PREMERGE_BASE:-}"
[ -z "$BASE" ] && [ $CI = 0 ] && BASE="origin/$BRANCH"
if [ -n "$BASE" ] && git rev-parse --verify -q "$BASE^{commit}" >/dev/null; then
  changed=$(git diff --name-only "$BASE"...HEAD; git diff --name-only HEAD)
  if echo "$changed" | grep -q '^src/' && ! echo "$changed" | grep -q '^CHANGELOG.md$'; then
    warn "src/ changed since $(git rev-parse --short "$BASE" 2>/dev/null || echo "$BASE") but CHANGELOG.md did not"
  fi
  if [ $CI = 0 ]; then
    behind=$(git rev-list --count "HEAD..$BASE" 2>/dev/null || echo 0)
    [ "$behind" -gt 0 ] && warn "$BASE has $behind commit(s) you do not have: run 'git pull --rebase' first"
  fi
fi
dt=$((SECONDS - t0))
if [ $bad = 0 ]; then printf "  %sPASS%s  %ss\n" "$G" "$N" "$dt"; record "repository checks" pass "$dt"
else printf "  %sFAIL%s\n" "$R" "$N"; record "repository checks" FAIL "$dt"; FAILED=$((FAILED + 1)); fi

# ------------------------------------------------------------------ 2-4. the CI steps
if command -v ruff >/dev/null 2>&1; then RUFF=(ruff); else RUFF=("$PY" -m ruff); fi
run_step "lint (ruff src tests tb)" ruff.log "${RUFF[@]}" check src tests tb
run_step "pytest (${PYTEST_ARGS[*]:-all tests})" pytest.log $PY -m pytest "${PYTEST_ARGS[@]}" -p no:cacheprovider
run_step "testbench ($TB_TAG)" testbench.log $PY tb/run_tb.py --tag "$TB_TAG" -j "$JOBS"

TB_RUN=$(grep -oE 'tb-results/[^ ]+' "$OUT/testbench.log" 2>/dev/null | tail -1)
if [ -n "$TB_RUN" ] && [ -d "$TB_RUN" ] && [[ "$TB_TAG" == *workflow* || "$TB_TAG" == all ]]; then
  $PY tb/outputs_summary.py --run "$TB_RUN" --tag workflow,compact,ac --plots "$OUT/plots" > "$OUT/outputs.md" 2>&1 || true
fi

# ------------------------------------------------------------------ report
{
  echo "# premerge report ($LEVEL)"
  echo
  echo "- time: $(date '+%Y-%m-%d %H:%M:%S %z')"
  echo "- branch: $BRANCH @ $(git rev-parse --short HEAD)$( [ "$dirty" != 0 ] && [ $CI = 0 ] && echo " + $dirty uncommitted file(s)")$( [ $CI = 1 ] && echo " (GitHub Actions, compared with $( [ -n "$BASE" ] && git rev-parse --short "$BASE" 2>/dev/null || echo nothing))")"
  echo "- python: $($PY --version 2>&1); CI also runs 3.10, 3.11 and 3.12"
  echo
  echo "| step | result | time (s) |"
  echo "|---|---|---|"
  for i in "${!NAMES[@]}"; do echo "| ${NAMES[$i]} | ${STATUS[$i]} | ${TIMES[$i]} |"; done
  echo
  [ -f "$OUT/warnings.md" ] && { echo "## Warnings"; echo; cat "$OUT/warnings.md"; echo; }
  [ -n "$TB_RUN" ] && [ -f "$TB_RUN/report.md" ] && { cat "$TB_RUN/report.md"; echo; }
  [ -f "$OUT/outputs.md" ] && cat "$OUT/outputs.md"
} > "$OUT/report.md"

echo
echo "${B}step                                         result    time${N}"
for i in "${!NAMES[@]}"; do
  case "${STATUS[$i]}" in pass) c=$G ;; FAIL) c=$R ;; *) c=$Y ;; esac
  printf "%-44s %s%-8s%s %5ss\n" "${NAMES[$i]}" "$c" "${STATUS[$i]}" "$N" "${TIMES[$i]}"
done
[ $CI = 1 ] && [ -n "${GITHUB_STEP_SUMMARY:-}" ] && cat "$OUT/report.md" >> "$GITHUB_STEP_SUMMARY"
[ $CI = 1 ] && [ -n "${GITHUB_OUTPUT:-}" ] && echo "report_dir=$OUT" >> "$GITHUB_OUTPUT"

echo
echo "report:  $OUT/report.md"
[ -d "$OUT/plots" ] && echo "plots:   $OUT/plots/"
if [ $FAILED -gt 0 ]; then
  echo "${R}${B}NOT READY${N}: $FAILED step(s) failed. Fix them before pushing."
  exit 1
fi
[ $WARNED -gt 0 ] && echo "${Y}$WARNED warning(s)${N} (see above); they do not block the push."
if [ $CI = 1 ]; then echo "${G}${B}READY TO MERGE${N}: all premerge checks passed ($LEVEL level)."
else echo "${G}${B}READY TO PUSH${N}: everything CI runs on a push passed locally$( [ $LEVEL = quick ] && echo ' (quick level: slow tests and workflow cases not run)')."; fi
