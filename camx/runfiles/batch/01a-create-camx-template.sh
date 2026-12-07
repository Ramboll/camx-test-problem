#!/bin/bash
# ===========================================================================
# Create a GCE VM instance template for CAMx Batch jobs
#
# Satisfies org requirements: shielded VM, no external IP, custom subnet.
# Run this once per machine type — the template is reused by all Batch
# submissions that use the same MACHINE_TYPE. Script skips creation if
# a template with the same name already exists.
#
# The instance template only depends on MACHINE_TYPE, which is normally the
# same across all of a run's periods, so this reads MACHINE_TYPE from just
# one run.env file (an explicit period, or the first one found).
#
# Usage: ./01a-create-camx-template.sh <run> [period]
#   <run>            e.g. run1
#   [period]         e.g. Q1; omit to use the first templates/run.env.<run>.*
# ===========================================================================
set -euo pipefail

if [ $# -lt 1 ]; then
   echo "Usage: $(basename "$0") <run> [period]   (e.g. run1 Q1; omit to use any period's MACHINE_TYPE)"
   exit 1
fi
RUN=$1
PERIOD_ARG=${2:-}

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/../../config.sh"
source "$SCRIPT_DIR/templates/run_env_lib.sh"
resolve_periods "$SCRIPT_DIR" "$RUN" "$PERIOD_ARG"
PERIOD="${PERIODS[0]}"

DISK_SIZE="100GB"
DISK_TYPE="hyperdisk-balanced"
IMAGE_NAME="debian-12-arm64-batch-v20260702"

## Read from ../../../config.sh: NETWORK, SUBNET, REGION, SERVICE_ACCT_EMAIL, GCP_PROJECT

RUN_ENV="$SCRIPT_DIR/templates/run.env.$RUN.$PERIOD"
[ -f "$RUN_ENV" ] || { echo "ERROR: missing $RUN_ENV"; exit 1; }
# shellcheck source=/dev/null
source "$RUN_ENV"

TEMPLATE_NAME="camx-${MACHINE_TYPE}-shielded-template"

if gcloud compute instance-templates describe "$TEMPLATE_NAME" \
      --project="${GCP_PROJECT}" >/dev/null 2>&1; then
   echo "Instance template already exists, skipping: $TEMPLATE_NAME"
   exit 0
fi

## Use this command if the instance template needs to be deleted first ##
#gcloud compute instance-templates delete -q "$TEMPLATE_NAME"

gcloud compute instance-templates create "$TEMPLATE_NAME" \
   --project="${GCP_PROJECT}" \
   --machine-type="$MACHINE_TYPE" \
   --region="$REGION" \
   --image="$IMAGE_NAME" \
   --image-project="$GCP_PROJECT" \
   --boot-disk-type="$DISK_TYPE" \
   --boot-disk-size="$DISK_SIZE" \
   --metadata=serial-port-logging-enable=true \
   --network="$NETWORK" \
   --subnet="$SUBNET" \
   --no-address \
   --service-account="${SERVICE_ACCT_EMAIL}" \
   --scopes=https://www.googleapis.com/auth/cloud-platform \
   --shielded-secure-boot \
   --shielded-vtpm \
   --shielded-integrity-monitoring

echo "Instance template created: $TEMPLATE_NAME"

## Give the service account permission to use the boot disk image ##
## Without this, the Batch job will silently fail ##
gcloud compute images add-iam-policy-binding "$IMAGE_NAME" \
   --project="${GCP_PROJECT}" \
   --member="serviceAccount:${SERVICE_ACCT_EMAIL}" \
   --role="roles/compute.imageUser"
