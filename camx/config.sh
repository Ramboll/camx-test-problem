#!/bin/bash
# =============================================================
# Project-wide configuration for CAMx 
# All step scripts (geogrid, ungrib, metgrid, etc.) should
# source this file rather than defining these values locally.
# =============================================================

## GCP settings ##
export GCP_PROJECT="camxcloud-feasibility-test-dev"
export GCS_BUCKET="aqpg-project-template"
export WRF_BUCKET_BASE="gs://${GCS_BUCKET}/WRF"
export CAMx_BUCKET_BASE="gs://${GCS_BUCKET}/CAMx"
export SERVICE_ACCT_EMAIL="11465040322-compute@developer.gserviceaccount.com"

## GCP Network/Region ##
export NETWORK="camxcloud-feasibility-test-dev-vpc"
export SUBNET="uw1-camxcloud-feasibility-test-dev-01"
export REGION="us-west1"

## Labels for billing ##
export LABEL_PROJECT="camx-testing"            # PROJECT is for tracking purposes only
export LABEL_MACONOMY_ID="1690011886-007_conv" # IMPORTANT: use Maconomy number for costing purposes (ALL client projects)
export LABEL_COST_CENTER="1948456"             # Air Quality Planning Group (AQPG); used as costing fallback from Maconomy number

## May need this prior to pulling image if not using GCE (WSL, etc.) ##
## gcloud auth configure-docker us-west1-docker.pkg.dev ##
## Use aqpg-modeling-prod GAR repo by default ##
export CAMx_PREPROC_REPO_BASE="us-west1-docker.pkg.dev/aqpg-modeling-prod/camx-preproc"

## CAMx model image GAR repo (per-project, built via build/build_push-arm-n4a.sh) ##
export CAMx_REPO_BASE="${REGION}-docker.pkg.dev/${GCP_PROJECT}/camx-containers"
