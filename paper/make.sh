#!/bin/sh
# builds warehouse_sharing_stability.tex and warehouse_sharing_stability.pdf; run from the repository root
# needs sn-jnl.cls from the Springer Nature LaTeX template (version 3.1, December 2024) in paper/; it is not part of this repository
set -e
[ -f paper/sn-jnl.cls ] || { echo "put sn-jnl.cls into paper/ first"; exit 1; }
python3 paper/build.py; cd paper; B=$(mktemp -d)
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error -output-directory "$B" warehouse_sharing_stability.tex > "$B/out" || { tail -30 "$B/out"; exit 1; }; done
grep -E "Warning|Overfull" "$B/out" || true; cp "$B/warehouse_sharing_stability.pdf" warehouse_sharing_stability.pdf
