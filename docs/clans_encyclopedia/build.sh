#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$HERE/../.." && pwd)"
BUILD_DIR="$HERE/_build"
mkdir -p "$BUILD_DIR"

cd "$HERE"
xelatex -interaction=nonstopmode -halt-on-error -output-directory="$BUILD_DIR" main.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory="$BUILD_DIR" main.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory="$BUILD_DIR" main.tex
cp -f "$BUILD_DIR/main.pdf" "$REPO_ROOT/CLANS_Encyclopedia.pdf"
echo "Successfully built $REPO_ROOT/CLANS_Encyclopedia.pdf"
