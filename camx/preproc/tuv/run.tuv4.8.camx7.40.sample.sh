#!/bin/bash
#
# Script to run TUV version 4.8 to prepare a clear-sky photolysis rate input
# file for CAMx version 7.40
#
# NOTE: Starting with CAMx v6, "Haze" was replaced with "Terrain" as
# one of the five lookup dimensions. Haze adjustments are performed by the
# in-line photolysis adjustment within CAMx along with cloud adjustments. A
# default aerosol profile by Elterman (1968) is used within TUV.
#
# This version picks the CAMx values for ozone column directly from the header
# of a CAMx O3MAP input file.  Albedo and terrain heights are hardcoded within
# the driver TUV.F.
#
# ===========
# Compilation
# ===========
#
# Ramboll has tested TUV for multiple Unix/Linux platforms and compilers.
# Differences in results tend to be larger and more frequent using the discrete
# ordinates method than the 2-stream method.  However, in all cases results
# agreed within 0.1% which is considered an acceptable level of uncertainty.
#
# A simple utility for comparing 2 output files is included called TUVCOMPR.
#
# For guidance on compiling TUV for your computer see the notes in the Makefile.
#
# ==============
# User Interface
# ==============
#
# The CAMx photolysis rate file is a lookup table of photolysis rates.  The file
# is arranged in multiple panels of data.  Each panel contains data as a
# function of:
#   - solar zenith angle
#   - photolysis reaction
#
# Multiple panels are included to account for dependencies on:
#   - altitude (km) above the surface
#   - ozone column
#   - UV albedo
#   - terrain height (km) above sea level
#
# The number of altitudes, zenith angles, ozone column, UV albedo and terrain
# values must be consistent with the CAMx model configuration.  The typical
# configuration is 11 altitudes, 10 zenith angles, 5 ozone columns, 5 UV albedos
# and 3 terrain heights. This is determined by parameter statements in both
# TUV.F and the CAMx include file "camx.prm".
#
# The values for ozone column are read directly from a CAMx "O3MAP" input file.
# Therefore, the O3MAP file must be prepared prior to running TUV.
#
# The number of vertical levels and their values must be specified in km above
# the surface.  The number of levels must be consistent with the number of
# levels that CAMx expects to read from this file (THIS DOES NOT MEAN THAT THE
# TUV LEVELS MUST MATCH THE CAMx DOMAIN LAYER STRUCTURE). We recommend using
# the default 11 vertical levels specified in the sample script below.
#
# A date is provided to TUV to estimate the sun-earth distance which varies
# through the year.  It would be OK to use the same date for all the days
# through a month long episode.
#
# Two radiative transfer schemes can be used.  The selection is made by number:
#   1 - pseudo-spherical two-stream delta-Eddington (ps2str.f)
#   2 - discrete ordinates method (psndo.f)
# Further details are given in the TUV code.  They are both sound computational
# methods.  1 is faster, 2 is considered more accurate.  Scheme 2 (discrete
# ordinates) is recommended.
#
# The number of photolysis reactions to include in each panel of data is an
# input.  This depends upon the chemical mechanism selected and the way the
# chemistry parameters file is set up.  The chemistry parameters file allows
# CAMx to read photolysis rates for a reaction directly from the lookup table,
# or alternatively to calculate photolysis rates using a ratio to another
# reaction.  Thus, the lookup tables must have at least one reaction, may have
# all the photolysis reactions (N) or may have any number of reactions between
# 1 and N.  This provides a lot of flexibility, which most users will not want to
# deal with.
#
# The reaction numbers listed by mechanism below refer to the numbering of the
# database inside TUV.  The contents of this database are listed in the TUV
# output file, called "tuv_diag.out".
#
# =======
# Run TUV
# =======

set -euo pipefail

# Load shared project config
CONFIG_SH="$(dirname "$0")/../../config.sh"
source "$CONFIG_SH" || { echo "ERROR: Unable to source $CONFIG_SH" >&2; exit 1; }

## TUV container image repo location and tag ##
REPO_BASE="$CAMx_PREPROC_REPO_BASE/tuv"

## Long tag: TUV4.8_CAMx7.40-intel-fe-2025.3.1-0-u24.04
REPO_DIGEST="95d5fe2920f2845c427955c5fd2466dde2879c70a7f13591862925da80e39f5c"

## Try to pull image before running the script ##
podman pull ${REPO_BASE}@sha256:${REPO_DIGEST} || { echo "Failed to pull image"; exit 1; }

## Location of TUV source tree and executable within container ##
TUV_SRCDIR="/models.tuv/src.vTUV4.8_CAMx7.40"
TUV_EXEC="${TUV_SRCDIR}/tuv"

## Mount GCS fuse location ##
BUCKET="${GCS_BUCKET}"
GCS_MOUNT="/mnt/gcs"

# Mount the bucket (skip if already mounted)
if ! mountpoint -q "$GCS_MOUNT"; then
   mkdir -p "$GCS_MOUNT"
   if ! gcsfuse --implicit-dirs "$BUCKET" "$GCS_MOUNT"; then
      echo "ERROR: Failed to mount $BUCKET"
      exit 1
   fi
   echo "Mounted $BUCKET at $GCS_MOUNT"
else
   echo "$GCS_MOUNT already mounted"
fi

## Client project name and resolution ##
PROJECT="CAQE_TEMPO"
DOMAIN="12km"

SGDATE=20240424
EDATE=20240424

# Loop over each date in the range
GDATE=$SGDATE
while [ "$GDATE" -le "$EDATE" ]; do

INPATH="${GCS_MOUNT}/CAMx/${GDATE}/o3map"
OUTPATH="${GCS_MOUNT}/CAMx/${GDATE}/tuv"
INPS="./inps"
MSG="./msg"

## Where to copy input and message files to/from the bucket ##
BUCKET_INPS="${OUTPATH}/${INPS}"
BUCKET_MSG="${OUTPATH}/${MSG}"

mkdir -p $OUTPATH
mkdir -p $INPS $MSG $BUCKET_INPS $BUCKET_MSG

YY=$(echo $GDATE | cut -c3-4)
MM=$(echo $GDATE | cut -c5-6)
DD=$(echo $GDATE | cut -c7-8)
yymmdd="${YY}${MM}${DD}"

####################### TUV User Configuration ####################################
MECH="CB7r3"                        # [CB6r5 | CB6r5h | CB7r3 | SAPRC07 | RACM2 | OSPM]
SCHEME=2                            # 1 = pseudo spherical 2-stream
                                    # 2 = discrete ordinates (recommended)
yymmdd="${YY}${MM}${DD}"            # YYMMDD format
####################### TUV End User Configuration ################################

if [[ "$MECH" == "CB6r5h" ]]; then MECH="CB6r5"; fi  # CB6r5h has the same configuration as CB6r5
if [[ "$SCHEME" -eq 1 ]]; then SCM="ps2str"; fi
if [[ "$SCHEME" -eq 2 ]]; then SCM="do"; fi

TUVINP="${INPS}/tuv.${SCM}_${MECH}.${PROJECT}.${DOMAIN}.${GDATE}.inp"
TUVOUT="${MSG}/tuv.${SCM}_${MECH}.${PROJECT}.${DOMAIN}.${GDATE}.diag"
TUVMSG="${MSG}/tuv.${SCM}_${MECH}.${PROJECT}.${DOMAIN}.${GDATE}.out"
OUTFILE="$OUTPATH/tuv.${SCM}_${MECH}.${PROJECT}.${DOMAIN}.${GDATE}"

if [[ "$MECH" == "CB7r3" ]]; then
  progver="TUV4.8CAMx7.40_CB7r3"
  RXNUM=22
  RXLST="94, 95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105, 106, 253, 179, 176, 252, 180, 181, 116, 112, 111"
elif [[ "$MECH" == "CB6r5" ]]; then
  progver="TUV4.8CAMx7.40_CB6r5"
  RXNUM=23
  RXLST="94, 95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105, 106, 178, 179, 176, 177, 180, 181, 116, 111, 112, 113"
elif [[ "$MECH" == "SAPRC07" ]]; then
  progver="TUV4.8CAMx7.40_SPR07"
  RXNUM=29
  RXLST="168 169 170 172 173 161 158 159 155 175 157 156 149 148 143 165 152 154 153 166 146 147 145 164 167 163 160 144 174"
elif [[ "$MECH" == "RACM2" ]]; then
  progver="TUV4.8CAMx7.40_RACM2"
  RXNUM=34
  RXLST="208 212 211 196 210 209 202 200 201 198 197 190 188 187 218 205 203 199 204 207 194 193 195 206 191 192 189 214 214 215 213 216 217 186"
elif [[ "$MECH" == "OSPM" ]]; then
  progver="TUV4.8CAMx7.40_OSPM"
  RXNUM=1
  RXLST="94"
fi

# Symlink TUV data dirs into CWD; targets resolve inside the container
# (podman mounts $PWD -> /work, so these paths are valid under /work at runtime).
ln -sfn "${TUV_SRCDIR}/DATAE1" ./DATAE1
ln -sfn "${TUV_SRCDIR}/DATAJ1" ./DATAJ1
ln -sfn "${TUV_SRCDIR}/DATAJ2" ./DATAJ2
ln -sfn "${TUV_SRCDIR}/DATAS1" ./DATAS1

####################### Run TUV ####################################

# Prepare the TUV input file (always called tuv.inp)
cat << EOF > ./tuv.inp
program version    |${progver}
output file name   |${OUTFILE}
o3map file name    |${INPATH}/o3map.${PROJECT}.${DOMAIN}.${GDATE}.txt
# of vert levels   | 11
levels, km agl     | 0. 0.15 0.35 0.60 1.00 2.00 3.00 4.00 6.00 8.00 10.0
date (YYMMDD)      | ${yymmdd}
rad transfer scheme| ${SCHEME}
# of phot reactions| ${RXNUM}
TUV reaction #s    | ${RXLST}
EOF

podman run -i  --rm -v ${PWD}:/work -v ${GCS_MOUNT}:${GCS_MOUNT} -w /work ${REPO_BASE}@sha256:${REPO_DIGEST} $TUV_EXEC < tuv.inp 2>&1 | tee "${TUVMSG}"

mv -f tuv.inp "${TUVINP}"
mv -f tuv_diag.out "${TUVOUT}"

## Copy input and message files to the bucket ##
cp -f "${TUVINP}" "${BUCKET_INPS}/"
cp -f "${TUVOUT}" "${BUCKET_MSG}/"
cp -f "${TUVMSG}" "${BUCKET_MSG}/"

####################################################################
GDATE=$(date -d "$GDATE + 1 day" +%Y%m%d)
done
