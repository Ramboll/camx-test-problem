#!/bin/bash
# ===========================================================================
# Clean up failed Google Cloud Batch jobs
#
# Finds all Batch jobs in $GCP_PROJECT / us-west1 with a status of
# FAILED and deletes them.
#
# By default, jobs are deleted immediately. Use --dry-run to list the jobs
# that would be deleted without making any changes.
#
# Usage:
#   ./02-remove_failed_jobs.sh --dry-run
#   ./02-remove_failed_jobs.sh --job-prefix=camx
#   ./02-remove_failed_jobs.sh --all
# ===========================================================================
set -euo pipefail

LOCATION="us-west1"
PROJECT="camxcloud-feasibility-test-dev"
DRY_RUN=false
JOB_PREFIX="camx"  # set to "" (or pass --all) to match all jobs

# Parse arguments
for arg in "$@"; do
    case "$arg" in
        --dry-run)
            DRY_RUN=true
            ;;
        --all)
            JOB_PREFIX=""
            ;;
        --job-prefix=*)
            JOB_PREFIX="${arg#*=}"
            ;;
        *)
            echo "Unknown option: $arg"
            echo "Usage: $0 [--dry-run] [--all] [--job-prefix=PREFIX]"
            exit 1
            ;;
    esac
done

echo "Project:     $PROJECT"
echo "Location:    $LOCATION"
echo "Job prefix:  ${JOB_PREFIX:-<all>}"
echo "Dry run:     $DRY_RUN"
echo

gcloud batch jobs list \
    --location="$LOCATION" \
    --project="$PROJECT" \
    --filter="status.state=FAILED" \
    --format="value(name)" |
while read -r job; do

    [[ -z "$job" ]] && continue

    job_prefix="${JOB_PREFIX:-}"
    job_name="${job##*/}"
    if [[ -n "$job_prefix" && "$job_name" != "${job_prefix}"* ]]; then
        continue
    fi

    if [[ "$DRY_RUN" == true ]]; then
        echo "[DRY RUN] Would delete: $job"
    else
        echo "Deleting: $job"
        gcloud batch jobs delete \
            "$job" \
            --location="$LOCATION" \
            --project="$PROJECT" \
            --quiet
    fi

done
