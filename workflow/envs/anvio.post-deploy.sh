#!/bin/bash
set -o pipefail

curl -L https://github.com/merenlab/anvio/releases/download/v9/anvio-9.tar.gz \
    --output anvio-9.tar.gz

pip install anvio-9.tar.gz

rm anvio-9.tar.gz
