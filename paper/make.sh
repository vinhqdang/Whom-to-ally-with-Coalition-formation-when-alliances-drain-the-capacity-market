#!/bin/sh
# builds manuscript.tex and manuscript.pdf; run from the repository root
set -e
python3 paper/build.py; cd paper; B=$(mktemp -d)
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error -output-directory "$B" manuscript.tex > "$B/out" || { tail -30 "$B/out"; exit 1; }; done
grep -E "Warning|Overfull" "$B/out" || true; cp "$B/manuscript.pdf" manuscript.pdf
