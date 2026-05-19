#!/bin/bash
set -o pipefail

wget https://sourceforge.net/projects/bbmap/files/latest/download -O resources/BBTools.tar.gz
tar -xf resources/BBTools.tar.gz --directory=resources
chmod +x resources/bbmap/*
rm resources/BBTools.tar.gz
