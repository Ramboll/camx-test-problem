#!/bin/bash
set -euo pipefail

## Which CAMx version are we using as a starting point? ##
export CAMx_VERSION="7.40"

## Download CAMx tarball release from GitHub
##   Option 1: download from internal repo (pass GH token)
export GH_TOKEN=$(gh auth token)
echo "Authenticated download (private repo)"
curl -fSL \
  -H "Authorization: Bearer ${GH_TOKEN}" \
  "https://api.github.com/repos/Ramboll/camx-model/tarball/v${CAMx_VERSION}" \
  -o camx-v${CAMx_VERSION}.tar.gz

##   Option 2: download from public repo (use when camx-model repo is public)
#curl -fSL \
#  "https://github.com/Ramboll/camx-model/archive/refs/tags/v${CAMx_VERSION}.tar.gz" \
#  -o camx-v${CAMx_VERSION}.tar.gz

##GitHub tag tarballs unpack into a top-level `camx-v7.40/` folder. Copy its
##`src/` into the pristine baseline dir, then clone that into the working copy:
# pristine baseline — never edited
mkdir -p ./src.v${CAMx_VERSION}-release
tar zxf ./camx-v${CAMx_VERSION}.tar.gz -C ./src.v${CAMx_VERSION}-release --strip-components=1
mv -v ./src.v${CAMx_VERSION}-release/src/* ./src.v${CAMx_VERSION}-release
rm -rfv ./src.v${CAMx_VERSION}-release/src
rm -fv ./camx-v${CAMx_VERSION}.tar.gz

# working copy — edit this one
cp -a ./src.v${CAMx_VERSION}-release/. ./src.v${CAMx_VERSION}/

#Make the pristine dir read-only so nobody edits the baseline by accident:
chmod -R a-w ./src.v7.40-release

#Record the baseline and commit **both** directories, so collaborators get the
#baseline and the working copy together:
#
echo "CAMx_BASELINE=v${CAMx_VERSION}" > CAMx_BASELINE
git add src.v${CAMx_VERSION}-release ./src.v${CAMx_VERSION} CAMx_BASELINE
git commit -m "Vendor CAMx v${CAMx_VERSION} source (pristine + working copy)"

# Clean list of which files differ
#diff -rq camx/build/src.v7.40-release camx/build/src.v7.40
#
# full unified patch of your edits (-N handles added/removed files)
#diff -ruN camx/build/src.v7.40-release camx/build/src.v7.40

#diff -ruN src.v7.40-release src.v7.40 > model-changes.patch
#git add model-changes.patch && git commit -m "Snapshot project source delta"

#This patch is a reproducible record of the project's deviations and can be
#applied on top of a fresh release extraction inside the packages/build image
#(see below). Regenerate and re-commit it whenever the delta changes.
