#!/bin/bash

set -o pipefail

# Load shared project config
CONFIG_SH="$(dirname "$0")/../../config.sh"
source "$CONFIG_SH" || { echo "ERROR: Unable to source $CONFIG_SH" >&2; exit 1; }

## WRFCAMx container image repo location and tag ##
REPO_BASE="$CAMx_PREPROC_REPO_BASE/wrfcamx"

## Long tag: v5.2-intel-fe-2025.3.1-0-u24.04
REPO_DIGEST="4d9d8d87c9713f6a80c05025d08bfdba56f63f2badb350895e541dd2c250a84b"

## Try to pull image before running the script ##
podman pull ${REPO_BASE}@sha256:${REPO_DIGEST} || { echo "Failed to pull image"; exit 1; }

## Mount GCS fuse location for WRF outputs ##
BUCKET_INDIR="/mnt/gcs/WRF"

## Location of CAMx executable within container ##
WRFCAMx_EXEC="/models.wrfcamx/src.v5.2/wrfcamx"

## Client project name prepended to domain res ##
PROJECT="CAQE_TEMPO"

for RUN in run1; do

INPATH="./wrf_links/$RUN"

OUTPATH="output_1km.$RUN"
inps="./inps"
msg="./msg"
domain="d03"
km="1km" #actually 1.333
grid_size="180, 180, 35"
grid_space="1.333333 1.333333"
grid_origin="-756. -84. -97. 40. 33. 45."
vertical_map="1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35"

SGDATE=20240424
EDATE=20240424

mkdir -p $OUTPATH
mkdir -p $inps
mkdir -p $msg

GDATE=$SGDATE
while [ $GDATE -le $EDATE ]; do

YYMMDD=`echo $GDATE | cut -c3-`
YYMMDDm1=`date -d "$GDATE -1 day" +%y%m%d`
YYMMDDp1=`date -d "$GDATE +1 day" +%y%m%d`

wrfdate=`date -d $GDATE +%Y-%m-%d`
wrfdatem1=`date -d "$GDATE -1 day" +%Y-%m-%d`
wrfdatep1=`date -d "$GDATE +1 day" +%Y-%m-%d`
echo "Processing $wrfdate -- `date`"

START=${YYMMDD}00
FIN=${YYMMDDp1}00

in=$inps/wrfcamx.$GDATE.$domain.$RUN.in
rm -f $in

#SNOW
if [ $GDATE -eq $SGDATE ]; then
   snow_f1=""
   snow_f2="$OUTPATH/snow.${PROJECT}.${km}.$YYMMDD"
else
   snow_f1="$OUTPATH/snow.${PROJECT}.${km}.$YYMMDDm1"
   snow_f2="$OUTPATH/snow.${PROJECT}.${km}.$YYMMDD"
fi

cat <<ieof > $in
Run note           |CAQE TEMPO 2024
CAMx nested grid   |T
Diagnostic fields  |T
Seaice adjustment  |F
KV Method          |ALL
Minimum Kv         |0.1
Projection         |LAMBERT
Subgrid Convection |DIAG
Subgrid Stratiform |T
Start/end date     |$START $FIN
WRF output freq    |60
Grid time zone     |0
CAMx grid size     |${grid_size}
CAMx Dx, Dy        |${grid_space}
CAMx orig & params |${grid_origin}
Layer mapping      |${vertical_map}
CAMx LU file       |$OUTPATH/camx.lu.${PROJECT}.${km}.${GDATE}.nc
CAMx 3D file       |$OUTPATH/camx.3d.${PROJECT}.${km}.${GDATE}.nc
CAMx 2D file       |$OUTPATH/camx.2d.${PROJECT}.${km}.${GDATE}.nc
CAMx Kv file       |$OUTPATH/camx.kv.${PROJECT}.${km}.${GDATE}.nc
Input snow age     |${snow_f1}
Initial snow age   |0.
Output snow age    |${snow_f2}
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_00
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_01
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_02
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_03
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_04
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_05
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_06
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_07
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_08
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_09
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_10
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_11
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_12
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_13
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_14
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_15
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_16
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_17
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_18
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_19
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_20
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_21
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_22
WRF filename       |$INPATH/wrfout_${domain}_${wrfdate}_23
WRF filename       |$INPATH/wrfout_${domain}_${wrfdatep1}_00
ieof

rm -f "$msg/out_wrfcamx.$GDATE.$domain.$RUN.txt"
podman run -i --rm -v ${PWD}:/work -v ${BUCKET_INDIR}:${BUCKET_INDIR} -w /work \
       ${REPO_BASE}@sha256:${REPO_DIGEST} $WRFCAMx_EXEC < $in 2>&1 \
       | tee "$msg/out_wrfcamx.$GDATE.$domain.$RUN.txt"

## Copy WRFCAMx outputs for this day to the GCS bucket ##
BUCKET_OUTDIR="${CAMx_BUCKET_BASE}/$GDATE/met/$OUTPATH"

## Need to copy /dev/null to directory to create nested output directory structure in the bucket ##
gcloud storage cp --project=${GCP_PROJECT} /dev/null ${BUCKET_OUTDIR}/

## Copy all WRFCAMx outputs (excl. intermediate snow files) to GCS bucket ##
gcloud storage cp --project=${GCP_PROJECT} \
       $OUTPATH/camx.lu.${PROJECT}.${km}.${GDATE}.nc \
       $OUTPATH/camx.3d.${PROJECT}.${km}.${GDATE}.nc \
       $OUTPATH/camx.2d.${PROJECT}.${km}.${GDATE}.nc \
       $OUTPATH/camx.kv.${PROJECT}.${km}.${GDATE}.nc* \
       ${BUCKET_OUTDIR}

## Remove the WRFCAMx outputs copied to the GCS bucket; keep intemediate snow files ##
rm -fv $OUTPATH/camx.*.${PROJECT}.${km}.${GDATE}.nc*

GDATE=`date -d "$GDATE +1 day" +%Y%m%d`
done #GDATE

done #RUN
