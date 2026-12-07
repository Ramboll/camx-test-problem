#!/bin/bash -f

## Create a new git tag with specific past date stamp ##

###############################
## Update these for this tag ##
###############################
TAG_NAME="XXXX" #"v3.1"
TAG_DATE="XXXX" #"2020-05-31T10:00:00"
RELEASE_MESSAGE="XXXX" #"O3MAP v3.1"
###############################

## Delete tag if it already exists
git tag -d ${TAG_NAME} 2>/dev/null || true

## Get hash from latest commit 
COMMIT_HASH=`git rev-parse --short HEAD`

## Create a new tag with a specific date
GIT_COMMITTER_DATE="${TAG_DATE}" git tag -a "${TAG_NAME}" -m "${RELEASE_MESSAGE}" ${COMMIT_HASH} 

## Push the new tag to the GitHub remote repo
git push origin ${TAG_NAME}

## Go to the GitHub repo and create a new release based on this tag ## 

