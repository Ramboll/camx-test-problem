#!/bin/bash
# ===========================================================================
# Submit a CAMx run to Google Cloud Batch (container runnable)
#
# Because CAMx days chain restart files, this submits ONE Batch job per
# period with a SINGLE task. camx_batch_task.sh (running inside the CAMx
# container on the Batch VM) iterates BEGDATE..ENDDATE and runs each
# pre-staged CAMx.in sequentially. The CAMx/ bucket prefix is mounted at
# /mnt/gcs via Batch's GCS FUSE volume.
#
# Prerequisites:
#   - 00-setup-run.sh <run>            (stages CAMx.in files)
#   - 01a-create-camx-template.sh <run> (one-time, per machine type)
#
# A run may be segmented into periods (templates/run.env.Q1.<run>,
# run.env.Q2.<run>, ...) or have a single unsegmented period conventionally
# named "full" (templates/run.env.full.<run>). Each period is submitted as
# its own independent Batch job.
#
# Usage: ./01b-submit-camx-batch.sh <run> [period]
#   <run>            e.g. run1
#   [period]         e.g. Q1; omit to process every templates/run.env.*.<run>
# ===========================================================================
set -euo pipefail

if [ $# -lt 1 ]; then
   echo "Usage: $(basename "$0") <run> [period]   (e.g. run1 Q1; omit period to process all)"
   exit 1
fi
RUN=$1
PERIOD_ARG=${2:-}

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/../../config.sh"
source "$SCRIPT_DIR/templates/run_env_lib.sh"
resolve_periods "$SCRIPT_DIR" "$RUN" "$PERIOD_ARG"

BATCH_REGION="us-west1"

## Billing labels — imported from ../../../config.sh ##
#LABEL_PROJECT / LABEL_MACONOMY_ID / LABEL_COST_CENTER
LABEL_USER="${USER:-unknown}"

## Upload the task script into the bucket so the container can fetch it ##
SCRIPTS_GCS="${CAMx_BUCKET_BASE}/scripts"
echo "Uploading camx_batch_task.sh to ${SCRIPTS_GCS}/"
gcloud storage cp --project="${GCP_PROJECT}" \
   "${SCRIPT_DIR}/camx_batch_task.sh" "${SCRIPTS_GCS}/"

submit_period() {
   local RUN_ENV="$SCRIPT_DIR/templates/run.env.$RUN.$PERIOD"
   [ -f "$RUN_ENV" ] || { echo "ERROR: missing $RUN_ENV"; exit 1; }
   # shellcheck source=/dev/null
   source "$RUN_ENV"

   local TEMPLATE_NAME="camx-${MACHINE_TYPE}-shielded-template"

   # Sanitize job name: lowercase, alphanumeric and hyphens only
   local JOB_NAME="camx-${PROJECT}-${RUN}-${PERIOD}"
   JOB_NAME=$(echo "$JOB_NAME" | tr '[:upper:]' '[:lower:]' | tr -c 'a-z0-9-' '-' | sed 's/--*/-/g; s/^-//; s/-$//')

   echo "Submitting Batch job: $JOB_NAME  (run=$RUN, period=$PERIOD)"

   # GCP resource labels require lowercase alphanumeric/hyphen/underscore values
   local LABEL_RUN LABEL_PERIOD
   LABEL_RUN=$(echo "$RUN" | tr '[:upper:]' '[:lower:]')
   LABEL_PERIOD=$(echo "$PERIOD" | tr '[:upper:]' '[:lower:]')

   local JOB_JSON
   JOB_JSON=$(cat <<EOF
{
  "taskGroups": [
    {
      "taskSpec": {
        "volumes": [
          {
            "gcs": {
              "remotePath": "${GCS_BUCKET}/CAMx"
            },
            "mountPath": "/mnt/gcs"
          }
        ],
        "runnables": [
          {
            "container": {
              "imageUri": "${CAMx_IMAGE_URI}",
              "entrypoint": "/bin/bash",
              "commands": ["-c", "cp /mnt/gcs/scripts/camx_batch_task.sh /tmp/task.sh && chmod +x /tmp/task.sh && /tmp/task.sh"],
              "volumes": ["/mnt/gcs:/mnt/gcs", "/var/outputs:/tmp/outputs"],
              "options": "--shm-size=16g --ulimit stack=-1:-1"
            },
            "environment": {
              "variables": {
                "RUN": "${RUN}",
                "PERIOD": "${PERIOD}",
                "BEGDATE": "${BEGDATE}",
                "ENDDATE": "${ENDDATE}",
                "CAMx_VERSION": "${CAMx_VERSION}",
                "MPI_NUM": "${MPI_NUM}",
                "OMP_NUM_THREADS": "${OMP_NUM_THREADS}"
              }
            }
          }
        ],
        "computeResource": {
          "cpuMilli": ${CPU_MILLI},
          "memoryMib": ${MEMORY_MIB}
        },
        "maxRunDuration": "${MAX_RUN_DURATION}",
        "maxRetryCount": 0
      },
      "taskCount": 1,
      "parallelism": 1
    }
  ],
  "labels": {
    "project": "${LABEL_PROJECT}",
    "maconomy_id": "${LABEL_MACONOMY_ID}",
    "cost_center": "${LABEL_COST_CENTER}",
    "user": "${LABEL_USER}",
    "run": "${LABEL_RUN}",
    "period": "${LABEL_PERIOD}"
  },
  "allocationPolicy": {
    "instances": [
      {
        "instanceTemplate": "projects/${GCP_PROJECT}/global/instanceTemplates/${TEMPLATE_NAME}"
      }
    ],
    "labels": {
      "project": "${LABEL_PROJECT}",
      "maconomy_id": "${LABEL_MACONOMY_ID}",
      "cost_center": "${LABEL_COST_CENTER}",
      "user": "${LABEL_USER}"
    },
    "serviceAccount": {
      "email": "${SERVICE_ACCT_EMAIL}",
      "scopes": [
        "https://www.googleapis.com/auth/cloud-platform"
      ]
    }
  },
  "logsPolicy": {
    "destination": "CLOUD_LOGGING"
  }
}
EOF
)

   echo "$JOB_JSON" | gcloud batch jobs submit "$JOB_NAME" \
      --project="${GCP_PROJECT}" \
      --location="${BATCH_REGION}" \
      --config=-

   echo "=== Submitted $JOB_NAME ==="
}

for PERIOD in "${PERIODS[@]}"; do
   echo "--- Submitting $RUN/$PERIOD ---"
   submit_period
done

echo "Monitor at: https://console.cloud.google.com/batch/jobs?project=${GCP_PROJECT}"
