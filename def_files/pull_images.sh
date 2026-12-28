#!/usr/bin/env bash
# Download the pipeline's prebuilt containers from Docker Hub. No root needed.
# Usage: bash pull_images.sh [output_folder]
set -euo pipefail

DOCKERHUB_USER="${DOCKERHUB_USER:-johnlemas}"   # your Docker Hub username
VERSION="1.0"                                   # keep in step with the workflow
DEF_DIR="$(cd "$(dirname "$0")" && pwd)"      # the script sits beside the .def files
REPO_DIR="$(dirname "$DEF_DIR")"
OUT_DIR="${1:-$REPO_DIR/images}"

die() { echo "Error: $*" >&2; exit 1; }

[ "$DOCKERHUB_USER" != "CHANGE_ME" ] || die "set DOCKERHUB_USER in this script"
runtime="$(command -v singularity || command -v apptainer)" \
  || die "neither singularity nor apptainer was found"

mkdir -p "$OUT_DIR"
# Keep the download cache out of the home directory, which is often small
export SINGULARITY_CACHEDIR="${SINGULARITY_CACHEDIR:-$OUT_DIR/.cache}"
export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-$OUT_DIR/.cache}"

found=0
for def in "$DEF_DIR"/*.def; do
  [ -e "$def" ] || continue
  found=1
  name="$(basename "$def" .def | tr '[:upper:]' '[:lower:]')"
  sif="$OUT_DIR/$name.sif"
  if [ -f "$sif" ]; then
    echo "Already have $name, skipping"
    continue
  fi
  echo "Pulling $name:$VERSION"
  "$runtime" pull "$sif.partial" "oras://docker.io/$DOCKERHUB_USER/$name:$VERSION"
  mv "$sif.partial" "$sif"
done

[ "$found" -eq 1 ] || die "no .def files in $DEF_DIR"
echo "Done. Images are in $OUT_DIR"
