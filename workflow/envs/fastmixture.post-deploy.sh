#!/usr/bin/env bash
# Run by snakemake after creating the fastmixture env. fastmixture's setup.py compiles
# with -march=native, which can crash (illegal instruction) on a different CPU than the
# one that built the env: Hive mixes zen2-zen4. Build for x86-64-v3 (AVX2) instead.
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
pip download --no-deps --no-binary fastmixture --no-build-isolation fastmixture==1.3.0 -d "$tmp"
tar xzf "$tmp"/fastmixture-1.3.0.tar.gz -C "$tmp"
sed -i 's/-march=native/-march=x86-64-v3/' "$tmp"/fastmixture-1.3.0/setup.py
pip install --no-deps --no-build-isolation "$tmp"/fastmixture-1.3.0
