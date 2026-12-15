"""Backward-warp MulRan polar radar scans into Cartesian images.

RaPlace's MATLAB code reads <seq>/sensor_data/radar/backward_cart/*.png, which the
public MulRan files do not contain; this script produces them from radar/polar/*.png
(rows = 3360 range bins of 0.0596 m, cols = 400 azimuths) by sampling, for every
Cartesian pixel, the polar image at its (range, azimuth) -- i.e. backward warping.

usage: python3 polar_to_cart.py <seq_dir> [cart_size_px] [metres_per_px] [max_frames]
"""
import os
import sys

import cv2
import numpy as np

RANGE_RES = 0.0596  # MulRan Navtech CIR204-H bin size [m]


def main():
    seq = sys.argv[1]
    size = int(sys.argv[2]) if len(sys.argv) > 2 else 201
    mpp = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    max_frames = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    src = os.path.join(seq, "sensor_data", "radar", "polar")
    dst = os.path.join(seq, "sensor_data", "radar", "backward_cart")
    os.makedirs(dst, exist_ok=True)
    names = sorted(n for n in os.listdir(src) if n.endswith(".png"))
    if max_frames > 0:
        names = names[:max_frames]
    stamp = os.path.join(os.path.dirname(dst), "backward_cart.params")
    params = f"{size} {mpp}"
    same = os.path.exists(stamp) and open(stamp).read() == params
    for old in os.listdir(dst):
        if old.endswith(".png") and (old not in names or not same):
            os.remove(os.path.join(dst, old))
    with open(stamp, "w") as f:
        f.write(params)
    c = (size - 1) / 2.0
    ys, xs = np.mgrid[0:size, 0:size].astype(np.float32)
    dx, dy = (xs - c) * mpp, (c - ys) * mpp
    rng = np.hypot(dx, dy) / RANGE_RES
    az = np.mod(np.arctan2(dy, dx), 2 * np.pi) / (2 * np.pi)
    done = 0
    for n in names:
        out = os.path.join(dst, n)
        if os.path.exists(out):
            continue
        pol = cv2.imread(os.path.join(src, n), cv2.IMREAD_GRAYSCALE)
        n_rng, n_az = pol.shape
        map_x = (az * n_az).astype(np.float32)
        # average range bins falling inside one Cartesian pixel to avoid aliasing
        k = max(1, int(round(mpp / RANGE_RES)))
        pol_s = cv2.blur(pol, (1, k))
        cart = cv2.remap(pol_s, map_x, rng.astype(np.float32), cv2.INTER_LINEAR,
                         borderMode=cv2.BORDER_WRAP)
        cart[rng >= n_rng] = 0
        cv2.imwrite(out, cart)
        done += 1
    print(f"[cart] {len(names)} scans ({done} new) -> {dst}  {size}x{size} px, {mpp} m/px")


if __name__ == "__main__":
    main()
