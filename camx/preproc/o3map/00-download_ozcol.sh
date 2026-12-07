#!/bin/bash

set -euo pipefail

# Load shared project config
CONFIG_SH="$(dirname "$0")/../../config.sh"
source "$CONFIG_SH" || { echo "ERROR: Unable to source $CONFIG_SH" >&2; exit 1; }

BUCKET_BASE="${CAMx_BUCKET_BASE}"

OUTDIR="ozcol_data"
mkdir -p ./$OUTDIR # Create the output directory if it doesn't exist

## Copy ozone column data for this modeling period to the GCS bucket ##
BUCKET_OUTDIR="${BUCKET_BASE}/$OUTDIR"

SGDATE=20240424
EDATE=20240424

GDATE=$SGDATE
while [ $GDATE -le $EDATE ]; do
   YYYY=$(date -d "$GDATE" +%Y)
   MMDD=$(date -d "$GDATE" +%m%d)
   SRC_PREFIX="OMI-Aura_L3-OMTO3etoz_${YYYY}m${MMDD}_v004-"
   BASE_URL="https://acd-ext.gsfc.nasa.gov/anonftp/toms/omi/data/Level3e/ozone/Y${YYYY}"

   SRC_FILE=$(
      wget -q -O - "${BASE_URL}/" \
         | grep -Eo "${SRC_PREFIX}[0-9]{4}m[0-9]{4}t[0-9]{6}\.txt" \
         | sort -u \
         | tail -n 1 || true
   )

   if [[ -z "${SRC_FILE}" ]]; then
      echo "ERROR: Could not find source file for ${GDATE} under ${BASE_URL}/" >&2
      exit 1
   fi

   DEST_FILE="L3e_ozone_omi_${GDATE}.txt"

   rm -fv "$OUTDIR/$DEST_FILE"
   wget -O "$OUTDIR/$DEST_FILE" \
      "${BASE_URL}/${SRC_FILE}"
   GDATE=$(date -d "$GDATE +1 day" +%Y%m%d)
done #GDATE

## Need to copy /dev/null to directory to create nested output directory structure in the bucket ##
gcloud storage cp --project=${GCP_PROJECT} /dev/null ${BUCKET_OUTDIR}/

## Copy ozone column data to GCS bucket ##
gcloud storage cp --project=${GCP_PROJECT} \
       $OUTDIR/L3e_ozone_omi_*txt \
       ${BUCKET_OUTDIR}

