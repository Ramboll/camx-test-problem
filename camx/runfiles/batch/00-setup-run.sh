#!/bin/bash
# ===========================================================================
# CAMx Batch setup — stage one CAMx.in per day into the GCS bucket
#
# Creates Batch-ready layout for running CAMx. For each day in
# [BEGDATE, ENDDATE] it renders CAMx.in from templates/CAMx.in.template.<run>
# and uploads it to:
#     gs://<bucket>/CAMx/<run>/<PERIOD>/<YYYYMMDD>/CAMx.in
# The Batch task iterates the same [BEGDATE, ENDDATE] window so the days run
# sequentially (each day restarts from the prior day's inst/finst).
#
# Paths embedded in CAMx.in use the CONTAINER mount point (/mnt/gcs), which is
# where Batch mounts the CAMx/ bucket prefix at run time.
#
# A run may be segmented into periods (templates/run.env.Q1.<run>,
# run.env.Q2.<run>, ...) or have a single unsegmented period conventionally
# named "full" (templates/run.env.full.<run>).
#
# Usage: ./00-setup-run.sh <run> [period]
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

TEMPLATE="$SCRIPT_DIR/templates/CAMx.in.template.$RUN"
[ -f "$TEMPLATE" ] || { echo "ERROR: missing $TEMPLATE"; exit 1; }

# Render $VAR / ${VAR} placeholders in the template against the current env.
render_camx_in() {
   eval "cat <<CAMXEOF
$(cat "$TEMPLATE")
CAMXEOF"
}

setup_period() {
   local RUN_ENV="$SCRIPT_DIR/templates/run.env.$RUN.$PERIOD"
   [ -f "$RUN_ENV" ] || { echo "ERROR: missing $RUN_ENV"; exit 1; }
   # shellcheck source=/dev/null
   source "$RUN_ENV"

   # --- Container-side mount: Batch mounts the CAMx/ prefix here ------------
   GCS_MOUNT="/mnt/gcs"
   INPUT_DIR="$GCS_MOUNT"
   # CAMx writes to container-local scratch; camx_batch_task.sh syncs to
   # $GCS_MOUNT/outputs/$RUN/$PERIOD after each day.
   OUT_DIR="/tmp/outputs/$RUN/$PERIOD"

   # --- Bucket destinations (host-side gcloud paths) ------------------------
   RUN_GCS="${CAMx_BUCKET_BASE}/$RUN/$PERIOD"
   OUT_GCS="${CAMx_BUCKET_BASE}/outputs/$RUN/$PERIOD"

   # Create the nested output directory in the bucket (gcloud needs a placeholder)
   gcloud storage cp --project="${GCP_PROJECT}" /dev/null "${OUT_GCS}/"

   STAGE_ROOT="$SCRIPT_DIR/$RUN/$PERIOD"
   mkdir -p "$STAGE_ROOT"
   NDAYS=0

   GDATE=$BEGDATE
   while [ "$GDATE" -le "$ENDDATE" ]; do
      YYYY=$(date -d "$GDATE" +%Y)
      MM=$(date -d "$GDATE" +%m)
      DD=$(date -d "$GDATE" +%d)
      YY=$(echo "$YYYY" | cut -c3-4)
      TODAY=$GDATE
      YMD=$(date -d "$GDATE" +%y%m%d)
      YESTERDAY=$(date -d "$GDATE - 1 day" +%Y%m%d)
      JDATE=$(date -d "$GDATE" +%Y%j)
      DDD=$(echo "$JDATE" | cut -c5-7)

      ICBC="$INPUT_DIR/icbctc"

      if [ "$GDATE" -eq "$BEGDATE" ]; then
         # Start from ICs
         RESTART="false"
         ICFILE="$ICBC/ic.CAQE_TEMPO.12km.cb7r1.$BEGDATE.nc"
      else
         # Restart from prior day
         RESTART="true"
         ICFILE=" "
      fi

      # --- Inputs path ---
      OZCOL="$INPUT_DIR/$GDATE/o3map"
      RATE="$INPUT_DIR/$GDATE/tuv"
      CHEM="$INPUT_DIR/chemparam"
      MET_12km="$INPUT_DIR/$GDATE/met/output_12km.run1"
      MET_4km="$INPUT_DIR/$GDATE/met/output_4km.run1"
      MET_1km="$INPUT_DIR/$GDATE/met/output_1km.run1"
      SRC_MAP="$INPUT_DIR/srcmap"

      # --- Emissions path ---
      EMIS_DIR="$INPUT_DIR/emiss/area"
      SA_emis_link="$INPUT_DIR/emiss/SA_emis_link"
      PTSRCE_DIR="$INPUT_DIR/emiss/point"

      # Output file roots (baked into CAMx.in). Restart file names must track
      # ROOT_OUTPUT_NAME with TODAY -> YESTERDAY and .inst/.finst suffixes.
      ROOT_OUTPUT_NAME="$OUT_DIR/CAMx${CAMx_VERSION}.cb7r3.${PROJECT}.$RUN.$TODAY"
      MASTER_GRID_RESTART="$OUT_DIR/CAMx${CAMx_VERSION}.cb7r3.${PROJECT}.$RUN.$YESTERDAY.inst"
      NESTED_GRID_RESTART="$OUT_DIR/CAMx${CAMx_VERSION}.cb7r3.${PROJECT}.$RUN.$YESTERDAY.finst"

      STAGE_DIR="$STAGE_ROOT/$TODAY"
      mkdir -p "$STAGE_DIR"
      render_camx_in > "$STAGE_DIR/CAMx.in"

      echo "Staged CAMx.in for $TODAY -> ${RUN_GCS}/$TODAY/CAMx.in"
      gcloud storage cp --project="${GCP_PROJECT}" \
         "$STAGE_DIR/CAMx.in" "${RUN_GCS}/$TODAY/CAMx.in"

      NDAYS=$((NDAYS + 1))
      GDATE=$(date -d "$GDATE + 1 day" +%Y%m%d)
   done

   echo "=== Setup complete for $RUN/$PERIOD ($NDAYS day(s)) ==="
}

for PERIOD in "${PERIODS[@]}"; do
   echo "--- Setting up $RUN/$PERIOD ---"
   setup_period
done

echo "Next: ./01a-create-camx-template.sh $RUN   (one-time)"
echo "      ./01b-submit-camx-batch.sh $RUN"
