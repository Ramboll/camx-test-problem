#!/bin/bash

set -euo pipefail

# Load shared project config
CONFIG_SH="$(dirname "$0")/../../config.sh"
source "$CONFIG_SH" || { echo "ERROR: Unable to source $CONFIG_SH" >&2; exit 1; }

## KvPATCH container image repo location and tag ##
REPO_BASE="$CAMx_PREPROC_REPO_BASE/kvpatch"

## Long tag: v6.0-intel-fe-2025.3.1-0-u24.04
REPO_DIGEST="fad2da70e7a0d72e3bf39488326c0b5830a0b54061a04664cb985ec037760d82"

## Try to pull image before running the script ##
podman pull ${REPO_BASE}@sha256:${REPO_DIGEST} || { echo "Failed to pull image"; exit 1; }

## Location of CAMx executable within container ##
KVPATCH_EXEC="/models.kvpatch/src.v6.0/kvpatch"

## Client project name prepended to domain res ##
PROJECT="CAQE_TEMPO"

BUCKET="${GCS_BUCKET}"
GCS_MOUNT="/mnt/gcs"

# Mount the bucket (skip if already mounted)
if ! mountpoint -q "$GCS_MOUNT"; then
   mkdir -p "$GCS_MOUNT"
   gcsfuse --implicit-dirs "$BUCKET" "$GCS_MOUNT"
   if [ $? -ne 0 ]; then
      echo "ERROR: Failed to mount $BUCKET"
      exit 1
   fi
   echo "Mounted $BUCKET at $GCS_MOUNT"
else
   echo "$GCS_MOUNT already mounted"
fi

for RUN in run1; do

km="12km"
OUTPATH="output_$km.$RUN"
inps="./inps"
msg="./msg"

SGDATE=20240424
EDATE=20240424

mkdir -p $OUTPATH
mkdir -p $inps
mkdir -p $msg

GDATE=$SGDATE
while [ $GDATE -le $EDATE ]; do

## GCS fuse mount location for WRFCAMx outputs ##
BUCKET_OUTDIR="${GCS_MOUNT}/CAMx/$GDATE/met/$OUTPATH"
BUCKET_INDIR="${BUCKET_OUTDIR}"

kv_methods=("YSU")
for kv_method in "${kv_methods[@]}"; do

echo "Processing $kv_method for $GDATE -- `date`"

in=$inps/kvpatch.$kv_method.$GDATE.$km.$RUN.in
rm -f $in

rsync -Pav ${BUCKET_INDIR}/camx.kv.${PROJECT}.${km}.$GDATE.nc.${kv_method} \
       ${OUTPATH}/camx.kv100.${kv_method}.${PROJECT}.${km}.$GDATE.nc

cat <<ieof > $in
New KV File        |${OUTPATH}/camx.kv100.${kv_method}.${PROJECT}.${km}.$GDATE.nc
T/F:ob70           |.true.
T/F:cld adjust     |.false.
CAMx 2D sfc file   |${BUCKET_INDIR}/camx.lu.${PROJECT}.${km}.$GDATE.nc
CAMx 3D met file   |${BUCKET_INDIR}/camx.3d.${PROJECT}.${km}.$GDATE.nc
Depth to adjust    |100.
ieof

podman run -i  --rm -v ${PWD}:/work -v ${BUCKET_INDIR}:${BUCKET_INDIR} -w /work ${REPO_BASE}@sha256:${REPO_DIGEST} $KVPATCH_EXEC < $in > $msg/out_kvpatch.$kv_method.$GDATE.$km.$RUN.txt

rsync -Pav ${OUTPATH}/camx.kv100.${kv_method}.${PROJECT}.${km}.$GDATE.nc ${BUCKET_OUTDIR}

## Remove the KvPATCH output copied to the GCS bucket
rm -fv ${OUTPATH}/camx.kv100.${kv_method}.${PROJECT}.${km}.$GDATE.nc

done # kv_method

GDATE=`date -d "$GDATE +1 day" +%Y%m%d` 
done #GDATE

done #RUN
