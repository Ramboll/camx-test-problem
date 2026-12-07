#!/bin/bash

# Load shared project config
CONFIG_SH="$(dirname "$0")/../../config.sh"
source "$CONFIG_SH" || { echo "ERROR: Unable to source $CONFIG_SH" >&2; exit 1; }

BUCKET="${GCS_BUCKET}"
GCS_MOUNT="/mnt/gcs"

RUN="run1"
OUTPATH="./wrf_links/$RUN"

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

INPATH="$GCS_MOUNT/WRF/$RUN"
mkdir -p "$OUTPATH"

dirlist=$(find "$INPATH" -type d -name "20??-??-??" | sort)
for d in $dirlist; do
   flist=$(find "$d" -maxdepth 1 -name "wrfout_d0?_20??-??-??_??:00:??" | sort)
   for f in $flist; do
      fname=$(basename "$f")
      oname=$(echo "$fname" | awk -F: '{print $1}')
      if [ -e "$OUTPATH/$oname" ]; then
         echo "Link exists; creating 'a' link"
         ln -sfv "$f" "$OUTPATH/${oname}a"
      else
         ln -sfv "$f" "$OUTPATH/$oname"
      fi
   done
done

# Optional: unmount when done if nothing else needs it
# fusermount -u "$GCS_MOUNT"
