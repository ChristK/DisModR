#!/usr/bin/env bash
#
# fetch-action-logs.sh - download and tail GitHub Actions logs for this repo.
#
# Resolves the latest workflow run on a given branch (or a run id), prints
# a per-job conclusion summary, and dumps the failed step logs to stdout so
# you can paste them into a chat / issue without clicking through the GitHub
# UI.
#
# Auth: reads GITHUB_TOKEN from the environment, or falls back to `gh auth
# token` if the gh CLI is logged in.
#
# Usage:
#   scripts/fetch-action-logs.sh [-w WORKFLOW] [-b BRANCH] [-r RUN_ID]
#                                [-s STATUS] [-j JOB_FILTER] [-n LINES]
#                                [-o OUT_DIR] [-a]
#
#   -w  Workflow file name or display name (default: R-CMD-check.yaml)
#   -b  Branch (default: current git branch)
#   -r  Run id (skips workflow/branch resolution)
#   -s  Status filter for "latest run": failure | success | completed | any
#       (default: completed - i.e. the most recent finished run)
#   -j  Only print jobs whose name matches this regex (default: failed jobs)
#   -n  Tail this many lines per failed step (default: 200, use 0 for full)
#   -o  Output dir for the unzipped logs (default: a temp dir, auto-removed)
#   -a  Print all jobs, not only failed ones
#
# Examples:
#   scripts/fetch-action-logs.sh                # latest finished R-CMD-check
#   scripts/fetch-action-logs.sh -s failure     # latest failed run
#   scripts/fetch-action-logs.sh -r 123456789   # specific run id
#   scripts/fetch-action-logs.sh -w test-coverage.yaml -n 500
#
set -euo pipefail

WORKFLOW="R-CMD-check.yaml"
BRANCH=""
RUN_ID=""
STATUS_FILTER="completed"
JOB_FILTER=""
TAIL_LINES="200"
OUT_DIR=""
PRINT_ALL_JOBS=0

while getopts ":w:b:r:s:j:n:o:ah" opt; do
  case "$opt" in
    w) WORKFLOW="$OPTARG" ;;
    b) BRANCH="$OPTARG" ;;
    r) RUN_ID="$OPTARG" ;;
    s) STATUS_FILTER="$OPTARG" ;;
    j) JOB_FILTER="$OPTARG" ;;
    n) TAIL_LINES="$OPTARG" ;;
    o) OUT_DIR="$OPTARG" ;;
    a) PRINT_ALL_JOBS=1 ;;
    h) sed -n '2,30p' "$0"; exit 0 ;;
    \?) echo "Unknown option: -$OPTARG" >&2; exit 2 ;;
  esac
done

die() { echo "error: $*" >&2; exit 1; }

for cmd in curl jq unzip git; do
  command -v "$cmd" >/dev/null 2>&1 || die "missing dependency: $cmd"
done

TOKEN="${GITHUB_TOKEN:-}"
if [[ -z "$TOKEN" ]] && command -v gh >/dev/null 2>&1; then
  TOKEN="$(gh auth token 2>/dev/null || true)"
fi
[[ -n "$TOKEN" ]] || die "set GITHUB_TOKEN or run 'gh auth login' first"

REPO_URL="$(git config --get remote.origin.url)"
case "$REPO_URL" in
  *github.com[:/]*)
    REPO="${REPO_URL#*github.com[:/]}"
    REPO="${REPO%.git}"
    ;;
  *)
    REPO="${REPO_URL##*/git/}"
    REPO="${REPO%.git}"
    ;;
esac
[[ "$REPO" == */* ]] || die "could not parse owner/repo from origin: $REPO_URL"

if [[ -z "$BRANCH" ]]; then
  BRANCH="$(git rev-parse --abbrev-ref HEAD)"
fi

API="https://api.github.com"
api() {
  curl -sS -H "Authorization: Bearer $TOKEN" \
       -H "Accept: application/vnd.github+json" \
       -H "X-GitHub-Api-Version: 2022-11-28" \
       "$@"
}

if [[ -z "$RUN_ID" ]]; then
  echo ">>> repo=$REPO branch=$BRANCH workflow=$WORKFLOW status=$STATUS_FILTER" >&2
  query="branch=$BRANCH&per_page=20"
  if [[ "$STATUS_FILTER" != "any" ]]; then
    query="$query&status=$STATUS_FILTER"
  fi
  runs_json="$(api "$API/repos/$REPO/actions/workflows/$WORKFLOW/runs?$query")"
  if echo "$runs_json" | jq -e '.message' >/dev/null 2>&1; then
    echo "$runs_json" | jq . >&2
    die "GitHub API error (see above)"
  fi
  RUN_ID="$(echo "$runs_json" | jq -r '.workflow_runs[0].id // empty')"
  [[ -n "$RUN_ID" ]] || die "no runs found for workflow=$WORKFLOW branch=$BRANCH status=$STATUS_FILTER"
fi

run_json="$(api "$API/repos/$REPO/actions/runs/$RUN_ID")"
echo "=== run $RUN_ID ===" >&2
echo "$run_json" | jq -r '"  workflow:   \(.name)\n  branch:     \(.head_branch)\n  sha:        \(.head_sha[0:7])\n  event:      \(.event)\n  status:     \(.status)\n  conclusion: \(.conclusion // "n/a")\n  url:        \(.html_url)"' >&2

jobs_json="$(api "$API/repos/$REPO/actions/runs/$RUN_ID/jobs?per_page=100")"
echo "=== jobs ===" >&2
echo "$jobs_json" | jq -r '.jobs[] | "  [\(.conclusion // .status)] \(.name)  (\(.html_url))"' >&2

if [[ -z "$OUT_DIR" ]]; then
  OUT_DIR="$(mktemp -d -t gh-action-logs.XXXXXX)"
  trap 'rm -rf "$OUT_DIR"' EXIT
else
  mkdir -p "$OUT_DIR"
fi

zip_path="$OUT_DIR/logs.zip"
echo ">>> downloading logs to $zip_path" >&2
api -L -o "$zip_path" -w "HTTP %{http_code}\n" \
    "$API/repos/$REPO/actions/runs/$RUN_ID/logs" >&2 || true
if ! unzip -tq "$zip_path" >/dev/null 2>&1; then
  die "logs zip not readable - run may still be in progress, or token lacks 'actions:read' scope"
fi
unzip -q -o "$zip_path" -d "$OUT_DIR/extracted"

if [[ "$PRINT_ALL_JOBS" -eq 1 ]]; then
  jobs_to_print="$(echo "$jobs_json" | jq -r '.jobs[].name')"
elif [[ -n "$JOB_FILTER" ]]; then
  jobs_to_print="$(echo "$jobs_json" | jq -r --arg re "$JOB_FILTER" '.jobs[] | select(.name | test($re)) | .name')"
else
  jobs_to_print="$(echo "$jobs_json" | jq -r '.jobs[] | select(.conclusion == "failure" or .conclusion == "cancelled" or .conclusion == "timed_out") | .name')"
fi

if [[ -z "$jobs_to_print" ]]; then
  echo ">>> no jobs to print (use -a for all, or -j REGEX to filter)" >&2
  exit 0
fi

while IFS= read -r job; do
  [[ -z "$job" ]] && continue
  echo
  echo "============================================================"
  echo "JOB: $job"
  echo "============================================================"

  job_dir="$OUT_DIR/extracted/$job"
  if [[ ! -d "$job_dir" ]]; then
    job_dir_match="$(find "$OUT_DIR/extracted" -maxdepth 1 -type d -name "*$job*" | head -n1)"
    [[ -n "$job_dir_match" ]] && job_dir="$job_dir_match"
  fi
  if [[ ! -d "$job_dir" ]]; then
    echo "(no log directory found for this job; check $OUT_DIR/extracted/)"
    continue
  fi

  failed_steps="$(echo "$jobs_json" | jq -r --arg j "$job" '.jobs[] | select(.name == $j) | .steps[] | select(.conclusion == "failure" or .conclusion == "cancelled" or .conclusion == "timed_out") | "\(.number)_\(.name)"')"
  if [[ -z "$failed_steps" && "$PRINT_ALL_JOBS" -eq 1 ]]; then
    failed_steps="$(echo "$jobs_json" | jq -r --arg j "$job" '.jobs[] | select(.name == $j) | .steps[] | "\(.number)_\(.name)"')"
  fi

  if [[ -z "$failed_steps" ]]; then
    echo "(no failed steps; entire job log follows)"
    for f in "$job_dir"/*.txt; do
      [[ -f "$f" ]] || continue
      echo "--- ${f##*/} ---"
      if [[ "$TAIL_LINES" -eq 0 ]]; then cat "$f"; else tail -n "$TAIL_LINES" "$f"; fi
    done
    continue
  fi

  while IFS= read -r step; do
    [[ -z "$step" ]] && continue
    safe="$(echo "$step" | tr '/:' '__')"
    matches="$(find "$job_dir" -maxdepth 1 -type f -name "${safe%_*}_*" 2>/dev/null || true)"
    [[ -z "$matches" ]] && matches="$(find "$job_dir" -maxdepth 1 -type f -iname "*${safe#*_}*" 2>/dev/null || true)"
    if [[ -z "$matches" ]]; then
      echo "--- (could not locate log file for step: $step) ---"
      continue
    fi
    while IFS= read -r f; do
      echo "--- step: ${f##*/} ---"
      if [[ "$TAIL_LINES" -eq 0 ]]; then cat "$f"; else tail -n "$TAIL_LINES" "$f"; fi
    done <<<"$matches"
  done <<<"$failed_steps"
done <<<"$jobs_to_print"
