"""Score the C++ port's per-query output against MulRan ground truth.

Same protocol as MATLAB/main.m (+ Scan Context revisit definition): a query is accepted
when min_dist <= threshold; accepted + nearest candidate within the criterion -> hit,
accepted otherwise -> false alarm; rejected while a true revisit exists -> miss.
The threshold is swept over all observed distances; prints max F1 per criterion.

usage: python3 eval_cpp.py <queries.csv> <global_pose.csv> <criteria...>
"""
import sys

import numpy as np


def poses_for(stamps, gt):
    idx = np.abs(gt[:, 0][None, :] - stamps[:, None]).argmin(axis=1)
    return gt[idx][:, [4, 8]]


def main():
    q = np.genfromtxt(sys.argv[1], delimiter=",", names=True, dtype=None, encoding=None)
    gt = np.loadtxt(sys.argv[2], delimiter=",")
    criteria = [float(c) for c in sys.argv[3:]] or [20.0]
    stamps = np.array([float(s) for s in q["stamp"]])
    xy = poses_for(stamps, gt)
    valid = q["best_idx"] >= 0
    frames = q["frame"][valid]
    best = q["best_idx"][valid]
    dist = q["min_dist"][valid]
    real = np.hypot(*(xy[frames] - xy[best]).T)
    closest = np.array([np.hypot(*(xy[:f - 49] - xy[f]).T).min() for f in frames])
    thr = np.unique(np.r_[dist, dist.max() + 1])
    for c in criteria:
        revisit = closest < c
        correct = real < c
        acc = dist[None, :] <= thr[:, None]
        hits = (acc & correct).sum(1)
        fas = (acc & ~correct).sum(1)
        misses = (~acc & revisit).sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            p = hits / (hits + fas)
            r = hits / (hits + misses)
            f1 = np.nan_to_num(2 * p * r / (p + r))
        b = int(f1.argmax())
        top1 = correct[revisit].mean() if revisit.any() else float("nan")
        print(f"[cpp] criterion {c:4.0f} m: revisit queries {revisit.sum()}/{len(frames)}, "
              f"top-1 correct on revisits {top1:.3f}, max F1 {f1[b]:.3f} "
              f"(P {p[b]:.3f} R {r[b]:.3f} at thr {thr[b]:.5f})")
        print(f"CPP_F1 {c:.0f} {f1[b]:.4f}")


if __name__ == "__main__":
    main()
