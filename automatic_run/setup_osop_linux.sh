#!/usr/bin/env bash

# ============================================================
# Script Title: osop download and run
#
# 1. Dr. Amal Saber ElSehwagy
#    Email: amal.saber.1192@gmail.com
#
# 2. Dr. Marwa S. Mohamed
#    Email: marwa.samy.ema@outlook.com
#
# Year: 2026
# ============================================================
set -euo pipefail

# Download and extract a tagged OSOP release
TAG=1.0.1

wget -O "${TAG}.zip" \
    "https://github.com/OSFTools/osop/archive/refs/tags/v${TAG}.zip"

unzip "${TAG}.zip"
if [[ -e "$HOME/osop" || -L "$HOME/osop" ]]; then
    echo "Installation destination already exists: $HOME/osop" >&2
    exit 1
fi
mv "osop-${TAG}" "$HOME/osop"
rm "${TAG}.zip"

# Download and install Miniforge
wget -O Miniforge3.sh \
    "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"

bash Miniforge3.sh -b -p "$HOME/miniforge3"
rm Miniforge3.sh
"$HOME/miniforge3/bin/conda" init bash

# Create OSOP environment
cd "$HOME/osop/envs"
"$HOME/miniforge3/bin/conda" create --file osop-linux-spec-file.yml --name osop -y

echo "Install complete. Please close this shell and open a new one before using conda."
