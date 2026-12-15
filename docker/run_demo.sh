#!/bin/bash
# RaPlace demo: MulRan ParkingLot sample -> Octave (paper's MATLAB code) + C++ port,
# PR evaluation at several revisit criteria, prints "[demo] RESULT: PASS|FAIL".
set -uo pipefail
SRC=/raplace
DATA_ROOT=${DATA_ROOT:-/data}
CRITERIA=${REVISIT_CRITERIA:-5 10 20}
MAX_FRAMES=${MAX_FRAMES:-0}
if [ -z "${SEQ_DIR:-}" ]; then
  SEQ_DIR=$(bash "$SRC/docker/fetch_parkinglot.sh" "$DATA_ROOT" | tail -n1) || { echo "[demo] RESULT: FAIL (download)"; exit 1; }
fi
OUT_DIR=${OUT_DIR:-$(mktemp -d)}
mkdir -p "$OUT_DIR"
echo "[demo] sequence: $SEQ_DIR   output: $OUT_DIR   criteria: $CRITERIA m"

# 1) backward-warped Cartesian images expected by MATLAB/pr_src/generateRadon.m
python3 -I "$SRC/docker/polar_to_cart.py" "$SEQ_DIR" "${CART_SIZE:-201}" "${CART_RES:-1.0}" "$MAX_FRAMES" || { echo "[demo] RESULT: FAIL (cart)"; exit 1; }

# 2) paper's MATLAB pipeline under GNU Octave
SEQ_DIR="$SEQ_DIR" OUT_DIR="$OUT_DIR" REVISIT_CRITERIA="$CRITERIA" RAPLACE_SRC="$SRC" \
  octave-cli --no-gui --norc -q "$SRC/docker/raplace_eval.m" 2>&1 | tee "$OUT_DIR/octave.log"

# 3) C++ port (raplace_cpp) straight from the polar scans
/opt/raplace_build/raplace_eval "$SEQ_DIR/sensor_data/radar/polar" "$OUT_DIR/cpp_queries.csv" "$MAX_FRAMES"
python3 -I "$SRC/docker/eval_cpp.py" "$OUT_DIR/cpp_queries.csv" "$SEQ_DIR/global_pose.csv" $CRITERIA \
  | tee "$OUT_DIR/cpp.log"
# upstream streaming demo binary (timing only)
/opt/raplace_build/raplace_demo "$SEQ_DIR/sensor_data/radar/polar" | tail -n1

LAST=${CRITERIA##* }
F1_OCT=$(awk -v c="$LAST" '$1=="OCTAVE_F1" && $2==c {print $3}' "$OUT_DIR/octave.log")
F1_CPP=$(awk -v c="$LAST" '$1=="CPP_F1" && $2==c {print $3}' "$OUT_DIR/cpp.log")
echo "[demo] max F1 @ ${LAST} m: octave=${F1_OCT:-n/a} cpp=${F1_CPP:-n/a}"
if awk -v a="${F1_OCT:-0}" -v b="${F1_CPP:-0}" 'BEGIN{exit !(a>0.5 && b>0.5)}'; then
  echo "[demo] RESULT: PASS"
else
  echo "[demo] RESULT: FAIL"; exit 1
fi
