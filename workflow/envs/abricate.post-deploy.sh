#!/bin/bash
set -o pipefail

mkdir -p resources/abricate

current_date=$(date +%Y%m%d%H%M%S)

find "$CONDA_PREFIX/db/" -type f -exec sha256sum {} \; >"resources/abricate/abricate_databases_${current_date}.sha256"
chmod a-w "resources/abricate/abricate_databases_${current_date}.sha256"

ln -s -f "$CONDA_PREFIX"/db/* resources/abricate/.

abricate --list >"resources/abricate/abricate_databases_${current_date}.tsv"
chmod a-w "resources/abricate/abricate_databases_${current_date}.tsv"
