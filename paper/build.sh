#!/bin/sh
# Build the gamma paper: generate the coefficient tables from the computation, then Markdown -> LaTeX -> PDF.
set -e
cd "$(dirname "$0")"
python3 -B make_tables.py > /dev/null
python3 -B make_figures.py > /dev/null
pandoc gamma-paper_full.md -s -o gamma-paper.tex
tectonic -X compile gamma-paper.tex
