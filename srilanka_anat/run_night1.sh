#!/bin/bash
# Night 1, S6-S8 chained (started after S5). Each step logs to $ANAT_ROOT/logs/.
# Stops before any model update if the real-data sign check fails.
# Usage: nohup bash run_night1.sh > $ANAT_ROOT/logs/run_night1.log 2>&1 &
set -e
export ANAT_ROOT=${ANAT_ROOT:-/Data/apurba/projects/srilanka_anat}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
I=$ANAT_ROOT/specfem/inputs
L=$ANAT_ROOT/logs
DEADLINE=09:15          # no new iteration after this (IST); everything ends before 10:00
stamp() { echo "[$(TZ=Asia/Kolkata date +%H:%M:%S)] $*"; }

last_model() {  # last accepted data model, or $1
  python3 - "$1" <<'EOF'
import csv, os, sys
f = os.path.join(os.environ["ANAT_ROOT"], "reports", "inversion_log.csv")
m = sys.argv[1]
if os.path.exists(f):
    for r in csv.DictReader(open(f)):
        if r["prefix"] == "m" and r["accepted"] == "True":
            m = r["to_model"]
print(m)
EOF
}
next_index() {
  python3 - <<'EOF'
import csv, os
f = os.path.join(os.environ["ANAT_ROOT"], "reports", "inversion_log.csv")
n = 0
if os.path.exists(f):
    n = sum(1 for r in csv.DictReader(open(f)) if r["prefix"] == "m")
print(n + 1)
EOF
}

# ---- S6: iteration-0 kernel and sign check at 15-30 s
cp $I/masters_15-30s.csv $I/masters.csv
stamp "S6 kernel m00 15-30s"
python3 06_invert.py kernel --model m00 --band 15-30s > $L/S6_kernel.log 2>&1
stamp "S6 sign check"
python3 06_invert.py signcheck --model m00 --band 15-30s --n 4 > $L/S6_signcheck.log 2>&1
tail -1 $L/S6_signcheck.log
python3 - <<'EOF'
import json, os, sys
r = json.load(open(os.path.join(os.environ["ANAT_ROOT"], "reports", "signcheck_kern_m00_15-30s.json")))
ok = r["predicted_dchi"] * r["central_dchi"] > 0
print("SIGNCHECK", "PASS" if ok else "FAIL", r["ratio_actual_central_over_pred"])
sys.exit(0 if ok else 3)
EOF

# ---- S7: multiscale model updates
for b in 15-30s 10-25s 08-20s; do
  cp $I/masters_$b.csv $I/masters.csv
  M=$(last_model m00); K=$(next_index)
  stamp "S7 band $b from $M (first index $K)"
  python3 06_invert.py iterate --model $M --band $b --niter 3 --first-index $K \
      --deadline-ist $DEADLINE > $L/S7_$b.log 2>&1 || stamp "S7 $b exited with error (see log)"
  tail -3 $L/S7_$b.log
done

# ---- S8: checkerboard at 10-25 s (main band), 3 iterations
cp $I/masters_10-25s.csv $I/masters.csv
stamp "S8 checkerboard 10-25s"
python3 06_invert.py checker --band 10-25s --niter 3 --deadline-ist $DEADLINE > $L/S8_checker.log 2>&1 \
  || stamp "S8 exited with error (see log)"
tail -3 $L/S8_checker.log
stamp "ALL DONE"
