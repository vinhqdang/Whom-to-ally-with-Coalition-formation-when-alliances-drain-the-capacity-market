#!/bin/sh
# usage: run.sh OUT LIMIT "n alpha seed" ...   one process at a time
O=$1; T=$2; shift 2
for a in "$@"; do set -- $a; timeout $((T*2)) python3 experiments/stable_structure/cg.py $1 $2 $3 $T $O; done
