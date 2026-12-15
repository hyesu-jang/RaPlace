#!/bin/bash
# Fetch the public MulRan "ParkingLot" sample (radar part only) into <root>/ParkingLot:
#   ParkingLot/global_pose.csv, ParkingLot/sensor_data/radar/polar/*.png (477 scans, 3360x400)
# Source: public Google Drive folder linked on https://sites.google.com/view/mulran-pr/download
# (the full DCC/KAIST/Riverside/Sejong sequences need a request form and are not used).
# usage: fetch_parkinglot.sh <root>   -> prints the sequence dir on the last line
set -euo pipefail
ROOT=${1:-/data}
DL=$ROOT/download; SEQ=$ROOT/ParkingLot
mkdir -p "$DL"
get() {  # id name
  if [ ! -s "$DL/$2" ]; then
    echo "[fetch] $2" >&2
    curl -sSL --retry 3 -o "$DL/$2.part" \
      "https://drive.usercontent.google.com/download?id=$1&export=download&confirm=t"
    mv "$DL/$2.part" "$DL/$2"
  fi
}
get 1F9UjrP45ky36USw_W3Lj5snLtJm1zNzV global_pose.csv
get 1JGPX-Gk6cThqB5_xQ-2LvK0dvXwx5GkH polar.zip
if [ ! -f "$SEQ/.ready_radar" ]; then
  echo "[fetch] unpacking into $SEQ" >&2
  mkdir -p "$SEQ/sensor_data/radar"
  cp "$DL/global_pose.csv" "$SEQ/"
  unzip -qo "$DL/polar.zip" -d "$SEQ/sensor_data/radar"
  touch "$SEQ/.ready_radar"
fi
echo "$SEQ"
