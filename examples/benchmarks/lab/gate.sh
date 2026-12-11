#!/bin/zsh
set -e
HERE=${0:A:h}; PROJ=${1:-$HERE/../../..}
TB=${CSHORE_TESTBED:?set CSHORE_TESTBED to the usace_distribute_bundle/testbed directory}
OUT=$(mktemp -d)
for c in supertank_p5a supertank_p6a dette gee lstf; do
  for m in cshore_f extended; do echo "$TB/$c/infile $OUT/${c}_$m $m"; done
done | xargs -P 4 -L 1 sh -c "julia --project=$PROJ $HERE/run_case.jl \$0 \$1 \$2 > \$1.log 2>&1 || { echo FAIL \$1; tail -3 \$1.log; exit 255; }"
python3 $HERE/score_ladder.py $OUT cshore_f,extended | tee $OUT/scores.txt
python3 - $OUT/scores.txt $HERE/gate.toml <<'PY'
import sys, tomllib
rows = {l.split()[0]: l.split()[1:] for l in open(sys.argv[1]) if l.split() and l.split()[0] in ("cshore_f", "extended")}
cols = ["P5a", "P6a", "Dette", "GEEfin", "GEEmean", "LSTF_H", "LSTF_V"]
gate = tomllib.load(open(sys.argv[2], "rb")); bad = []
for mode, floors in gate.items():
    vals = dict(zip(cols, map(float, rows[mode])))
    for k, lim in floors.items():
        v = vals[k]
        ok = v <= lim if k.startswith("LSTF") else v >= lim
        print(f"{mode:8s} {k:8s} {v:7.3f} {'<=' if k.startswith('LSTF') else '>='} {lim:6.3f}  {'ok' if ok else 'FAIL'}")
        ok or bad.append(f"{mode}.{k}")
sys.exit("lab gate FAILED: " + ", ".join(bad) if bad else 0)
PY
echo "lab gate passed ($OUT)"
