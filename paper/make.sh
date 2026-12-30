#!/bin/sh
# builds warehouse_sharing_stability.tex and warehouse_sharing_stability.pdf; run from the repository root
set -e
python3 paper/build.py; cd paper; B=$(mktemp -d)
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error -output-directory "$B" warehouse_sharing_stability.tex > "$B/out" || { tail -30 "$B/out"; exit 1; }; done
grep -E "Warning|Overfull" "$B/out" || true; cp "$B/warehouse_sharing_stability.pdf" warehouse_sharing_stability.pdf
