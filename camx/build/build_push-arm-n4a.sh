#!/bin/bash
set -euo pipefail

REGION="us-west1"
PROJECT_ID="camxcloud-feasibility-test-dev"
GAR_REPO="camx-containers"
PROG="camx"
PROG_VER="7.40"
ARCH="arm64-n4a"
COMP="gcc"
COMP_VER="15.2.0"
OS="u26.04"
PROJECT_TAG="epatest" # Use "standard" or client project name
RUN_TAG="run0" # Use run name (e.g. "run1") if applicable; comment out or make blank if not applicable

MPI="mpich"
MPI_VER="3.3.2"

REGISTRY="${REGION}-docker.pkg.dev"
IMAGE="${REGISTRY}/${PROJECT_ID}/${GAR_REPO}/${PROG}"
VERSION_TAG="v${PROG_VER}-${COMP}-${COMP_VER}-${ARCH}-${OS}-${MPI}-${MPI_VER}"
FULL_IMAGE="${IMAGE}-v${PROG_VER}-${PROJECT_TAG}:${VERSION_TAG}${RUN_TAG:+-${RUN_TAG}}"
LATEST_IMAGE="${IMAGE}-v${PROG_VER}-${PROJECT_TAG}:${ARCH}-latest"

echo "Building:"
echo "  ${FULL_IMAGE}"

echo "Authenticating with GAR..."
gcloud auth print-access-token | \
  podman login "${REGISTRY}" \
    --username oauth2accesstoken \
    --password-stdin

LOG="build.${PROG}.${VERSION_TAG}.log"

podman build  --pull=newer --progress=plain -f Dockerfile.${ARCH} -t "${FULL_IMAGE}" -t "${LATEST_IMAGE}" . 2>&1 | tee -a $LOG
#
podman push "${FULL_IMAGE}"
podman push "${LATEST_IMAGE}"
