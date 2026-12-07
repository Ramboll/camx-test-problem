#!/bin/bash
# ===========================================================================
# CAMx Batch task script — runs INSIDE the CAMx container on a Batch VM
#
# The CAMx/ bucket prefix is mounted at /mnt/gcs via Batch's GCS FUSE volume.
# Runs each pre-staged CAMx.in from BEGDATE to ENDDATE in order. Each day
# restarts from the prior day's inst/finst files, so the days MUST run
# sequentially (this single task provides that ordering).
#
# Expected environment variables (set by 01b-submit-camx-batch.sh):
#   RUN              - run name (e.g. run1)
#   PERIOD           - period label (e.g. "full" or Q1, Q2, etc.)
#   BEGDATE          - first day (YYYYMMDD)
#   ENDDATE          - last day  (YYYYMMDD)
#   CAMx_VERSION     - e.g. 7.40
#   MPI_NUM          - MPICH ranks (mpiexec -np)
#   OMP_NUM_THREADS  - OpenMP threads per rank
# ===========================================================================
set -euo pipefail

ulimit -s unlimited
export MPI_NUM OMP_NUM_THREADS
export MPSTKZ=512M
export OMP_STACKSIZE=512M

GCS_MOUNT="/mnt/gcs"
RUN_DIR="${GCS_MOUNT}/${RUN}/${PERIOD}"

# CAMx writes here (fast local disk); we sync to $OUT_DIR_GCS after each day.
# Path must match OUT_DIR baked into CAMx.in by 00-setup-run.sh.
OUT_DIR_LOCAL="/tmp/outputs/${RUN}/${PERIOD}"
OUT_DIR_GCS="${GCS_MOUNT}/outputs/${RUN}/${PERIOD}"
mkdir -p "$OUT_DIR_LOCAL" "$OUT_DIR_GCS"

CAMx_SRCDIR="/models.camx/src.v${CAMx_VERSION}"
CAMx_EXEC="${CAMx_SRCDIR}/CAMx.v${CAMx_VERSION}.MPICH3.NCF4.gfortranomp"
MPIBIN="/usr/local/mpich-3.3.2/bin"

[ -x "$CAMx_EXEC" ] || { echo "ERROR: CAMx executable not found: $CAMx_EXEC"; exit 1; }

echo "=== CAMx Batch task: ${RUN} / ${PERIOD} ==="
echo "MPI_NUM=${MPI_NUM} OMP_NUM_THREADS=${OMP_NUM_THREADS} host=$(hostname)"
echo "OUT_DIR_LOCAL=${OUT_DIR_LOCAL} -> OUT_DIR_GCS=${OUT_DIR_GCS}"

DAY=$BEGDATE
while [ "$DAY" -le "$ENDDATE" ]; do
   WORKDIR="${RUN_DIR}/${DAY}"
   if [ ! -f "${WORKDIR}/CAMx.in" ]; then
      echo "ERROR: ${WORKDIR}/CAMx.in not found"
      exit 1
   fi
   cd "$WORKDIR"

   # MPICH machinefile for this single VM
   echo "$(hostname):${MPI_NUM}" > nodes

   # Write stdout to local scratch; GCS FUSE has no real append and every
   # flush of `tee -a` rewrites the whole object. Copy once when the day ends.
   STDOUT_FINAL="${WORKDIR}/camx.${RUN}.${DAY}.stdout"
   STDOUT_LOCAL="/tmp/camx.${RUN}.${DAY}.stdout"
   echo "--- Running CAMx for ${DAY} ---"
   DAY_START_EPOCH=$(date +%s)
   date > "$STDOUT_LOCAL"

   # Periodic sync so the log is tailable from GCS while CAMx runs.
   ( while sleep 30; do cp "$STDOUT_LOCAL" "$STDOUT_FINAL" 2>/dev/null || true; done ) &
   SYNC_PID=$!

   # Disable errexit around the pipeline so a non-zero rc doesn't skip the
   # final log flush below; pipefail would otherwise trip on mpiexec failure.
   set +e
   "${MPIBIN}/mpiexec" -machinefile nodes -np "${MPI_NUM}" "${CAMx_EXEC}" \
      < /dev/null 2>&1 | tee -a "$STDOUT_LOCAL"
   RC=${PIPESTATUS[0]}
   set -e

   kill "$SYNC_PID" 2>/dev/null || true
   wait "$SYNC_PID" 2>/dev/null || true

   date >> "$STDOUT_LOCAL"
   echo "MPI_NUM=${MPI_NUM} OMP_NUM_THREADS=${OMP_NUM_THREADS} host=$(hostname)" >> "$STDOUT_LOCAL"

   if [ "$RC" -ne 0 ]; then
      echo "=== CAMx FAILED on ${DAY} (rc=${RC}); stopping ==="
      cp "$STDOUT_LOCAL" "$STDOUT_FINAL" || echo "WARN: failed to copy stdout to $STDOUT_FINAL"
      rm -f "$STDOUT_LOCAL"
      # Best-effort sync of any partial outputs before bailing.
      cp -ru "$OUT_DIR_LOCAL/." "$OUT_DIR_GCS/" 2>/dev/null || true
      exit "$RC"
   fi
   echo "=== CAMx finished ${DAY} (rc=0) ==="

   # Sync this day's outputs to the bucket; -u avoids re-copying restart files
   # (inst/finst) that were already synced on prior days.
   echo "--- Syncing ${OUT_DIR_LOCAL} -> ${OUT_DIR_GCS} ---"
   cp -ru "$OUT_DIR_LOCAL/." "$OUT_DIR_GCS/"

   # Now synced to GCS; delete local outputs except today's restart files
   # (*.${DAY}.inst/.finst), which tomorrow's run reads back in.
   echo "--- Cleaning local scratch, keeping ${DAY} restart files ---"
   find "$OUT_DIR_LOCAL" -maxdepth 1 -type f \
      ! -name "*.${DAY}.inst" ! -name "*.${DAY}.finst" -delete

   # Elapsed wall time for the whole day (run + sync + cleanup), appended last.
   DAY_ELAPSED_SEC=$(( $(date +%s) - DAY_START_EPOCH ))
   DAY_ELAPSED_HMS=$(printf '%02d:%02d:%02d' \
      $((DAY_ELAPSED_SEC/3600)) $((DAY_ELAPSED_SEC%3600/60)) $((DAY_ELAPSED_SEC%60)))
   echo "Elapsed: ${DAY_ELAPSED_SEC}s (${DAY_ELAPSED_HMS})" >> "$STDOUT_LOCAL"

   cp "$STDOUT_LOCAL" "$STDOUT_FINAL" || echo "WARN: failed to copy stdout to $STDOUT_FINAL"
   rm -f "$STDOUT_LOCAL"

   DAY=$(date -d "$DAY + 1 day" +%Y%m%d)
done

echo "--- Removing local scratch ${OUT_DIR_LOCAL} ---"
rm -rf "$OUT_DIR_LOCAL"

echo "=== All days complete for ${RUN} / ${PERIOD} ==="
