#!/bin/bash
# Run on sim1: checks the D6 files against SHA256SUMS and packs them for the Zenodo upload.
set -euo pipefail
SRC=/home/ubuntu/runs/covloop
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:-$HOME/zenodo_d6}
mkdir -p "$OUT"
cd "$SRC" && sha256sum -c "$HERE/SHA256SUMS"
tar -C "$SRC" -cf "$OUT/D6_covloop.tar" general/pairs.npz general/segments.npz \
  iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz
cp "$HERE/README.md" "$HERE/SHA256SUMS" "$OUT/"
ls -lh "$OUT"
