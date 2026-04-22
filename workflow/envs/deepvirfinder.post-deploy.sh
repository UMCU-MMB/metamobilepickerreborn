#!/bin/bash
set -o pipefail

git clone https://github.com/jessieren/DeepVirFinder "resources/DeepVirFinder"
chmod +x "resources/DeepVirFinder/dvf.py"
