#!/usr/bin/env bash
# Create the Histrader conda environment (protocol steps 3-4 of
# "Before you begin"). Run from the project folder.
set -euo pipefail

if conda env list | awk '{print $1}' | grep -qx Histrader; then
  echo "The Histrader environment exists; updating it."
  mamba env update --name Histrader --file scripts/00_setup/environment.yml --prune
else
  mamba env create --file scripts/00_setup/environment.yml
fi

echo
echo "Installation complete. Activate the environment in every new terminal with:"
echo '  source "$(conda info --base)/etc/profile.d/conda.sh"'
echo "  conda activate Histrader"
