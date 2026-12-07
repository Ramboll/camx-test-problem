#!/bin/bash -f

## Create a new git tag with today's date ##

###############################
## Update these for this tag ##
###############################
TAG_NAME="XXXX" #"v3.1"
RELEASE_MESSAGE="XXXX" #"O3MAP v3.1"
###############################

## Delete tag if it already exists
git tag -d ${TAG_NAME} 2>/dev/null || true

## Create a new tag with today's date
git tag -a "${TAG_NAME}" -m "${RELEASE_MESSAGE}"

## Push the new tag to the GitHub remote repo
git push origin ${TAG_NAME}

## Go to the GitHub repo and create a new release based on this tag ## 

