---
venue: IROS
year: 2023
repo: hyesu-jang__RaPlace
url: https://github.com/hyesu-jang/RaPlace
commit: 1a9a8bd
paper: "RaPlace: Place Recognition for Imaging Radar using Radon Transform and Mutable Threshold"
languages: MATLAB (run with GNU Octave), C++17/OpenCV, Python
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/run_demo.sh, docker/fetch_parkinglot.sh, docker/polar_to_cart.py, docker/raplace_eval.m, docker/raplace_eval.cpp, docker/eval_cpp.py
base_image: ubuntu:22.04
gpu_required: "no"
data: downloaded public MulRan ParkingLot sample (radar polar.zip 200 MB + global_pose.csv 1.8 MB, public Google Drive, no form)
demo: "ParkingLot (477 Navtech scans, 432 m path): paper's MATLAB pipeline in Octave (Radon sinogram -> |FFT| -> frequency-domain cross-correlation, mutable-threshold distance) and the C++ port, PR/max-F1 vs GT at 5/10/20 m revisit criteria"
run_command: docker build --progress=plain -t osrr/hyesu-jang__raplace:demo . && docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void -v <data>:/data osrr/hyesu-jang__raplace:demo
result: partial
result_detail: "MulRan ParkingLot sample, 427 queries: Octave (upstream MATLAB code) max F1 0.810/0.709/0.571 at 5/10/20 m, C++ port 0.872/0.788/0.576; RESULT: PASS. Paper sequences (MulRan DCC/KAIST/Riverside/Sejong, Oxford; F1 0.73-0.90 intra-session) are behind request/registration forms and were not run"
fixes: MATLAB/main.m does not run as released (undefined criteriaaa and revisitness, placeholder paths) -> fixed copy in docker/raplace_eval.m reusing the upstream pr_src functions, revisitness defined as in Scan Context; backward_cart images not in public MulRan data -> docker/polar_to_cart.py backward warping (201x201, 1 m/px); threshold range extended beyond upstream [0, 0.01]; -march=native overridden with -O3 in the image; C++ evaluation driver added because demo.cpp prints only timings
image_size: 1.49 GB
build_minutes: 9
work_minutes: 75
date: "2026-12-15"
---

## Summary
RaPlace does radar place recognition with the Radon transform and a mutable threshold.
The repository ships three implementations:
- the authors' MATLAB evaluation code (`MATLAB/`),
- a Python script port (`PYTHON/`),
- a lightweight C++/OpenCV port (`raplace_cpp/`).

I ran the MATLAB code in GNU Octave 6.4 with octave-image, which needs no MATLAB licence. I also ran the C++ port. Both ran in a CPU-only Docker image on the public MulRan **ParkingLot** sample: 477 radar scans over a 432 m path in a parking lot, with many revisits. Both find correct loop closures:
- Octave max F1 is 0.81, 0.71 and 0.57 at the 5, 10 and 20 m revisit criteria.
- The C++ port reaches 0.87, 0.79 and 0.58.

The paper's evaluation sequences are MulRan DCC, KAIST, Riverside and Sejong, plus Oxford Radar RobotCar. All of them need a request or registration form, so they were not used. The paper's numbers therefore could not be compared, and the result is `partial`.

## Repository
- `MATLAB/main.m` is the evaluation loop. It is derived from Scan Context. It computes:
  - a per-query nearest candidate, excluding the last 50 frames,
  - the distance `min_dist = (autocorr - max crosscorr)/1000`,
  - PR counters over 100 thresholds.
- `MATLAB/pr_src/generateRadon.m` reads `<seq>/sensor_data/radar/backward_cart/*.png` and `global_pose.csv`. It applies `radon(img, 0:179)`, normalises, then `imresize(…, 0.1)`. It keeps `|fft|` along rho, half spectrum.
- `fast_dft.m` does the circular cross-correlation along theta via FFT.
- `PYTHON/RaPlace.py` is a script with hard-coded `D:/polar` paths. Its TN/FN split uses `real_dist` where it should use revisitness. It was not run.
- `raplace_cpp/` contains `raplace.{hpp,cpp}` (polar->cart LUT, Radon by rotate+reduce, 18-column descriptor, `Matcher`) and `demo.cpp`, which prints timings only.
- `pr_results/` holds the authors' PR counters and PDFs for MulRan and Oxford.
- There are no Dockerfiles and no tests.

## Steps
1. Read the code. `main.m` cannot run as released:
   - `disp(... num2str(criteriaaa(crit)) ...)` refers to an undefined variable.
   - `revisitness` is used but never defined.
   - `data_path = '/somewhere/...'`, and `loadData` saves to `fullfile('somewhere', ...)`.
   - The 25 "top-N" rows are identical because only top-1 is computed.
2. Data. The MulRan main sequences need a Google request form, and Oxford Radar needs registration; neither was used. The MulRan download page links a public **ParkingLot** sample. The same files were already fetched for the earlier `irapkaist__file_player_mulran` replication. `docker/fetch_parkinglot.sh` downloads only `polar.zip` (200 MB, 477 PNGs of 3360 range bins x 400 azimuths) and `global_pose.csv` with `curl drive.usercontent.google.com/...&confirm=t`.
3. The public data has no `backward_cart` images, which `generateRadon.m` expects. `docker/polar_to_cart.py` produces them by backward warping. For every Cartesian pixel it samples the polar image (OpenCV `remap`, azimuth wrap) after a box filter along range to avoid aliasing. Bin size is 0.0596 m.
4. `docker/raplace_eval.m` is a fixed copy of the `main.m` loop that calls the upstream `generateRadon`, `fast_dft` and `dist_btn_pose` unchanged:
   - `revisitness` is defined as "a candidate older than 50 frames lies within the criterion", following Scan Context.
   - The descriptor matching runs once and is scored for 5, 10 and 20 m.
   - The upstream thresholds `[0, 0.01]` are kept, and 96 more up to 0.2 are added so the curve reaches high recall.
   - Counters are saved as the upstream `.mat` files.
5. C++: `docker/raplace_eval.cpp` links the upstream `raplace.cpp` and writes `frame,stamp,best_idx,min_dist`. `docker/eval_cpp.py` scores it with the same protocol, sweeping all distances. The upstream `raplace_demo` is also built and run for timing. The upstream CMake `-march=native` is overridden with `-O3`.
6. Image: `ubuntu:22.04` with apt `octave octave-image libopencv-dev python3-opencv`. The first build took 8.5 min, most of it a slow apt mirror. Runs use the non-root `USER raplace`, `--cpus=3`, `-e NVIDIA_VISIBLE_DEVICES=void`, and builds use `-j3`.
7. First test (120 frames, 401x401 px at 0.5 m/px): it worked, but Octave's `radon.m` (m-file) took 3.4 s per scan. Timing in the container: 201 px 0.76 s, 301 px 1.76 s, 401 px 3.38 s. I switched to 201x201 at 1 m/px (±100 m), configurable with `CART_SIZE` and `CART_RES`.
8. Full run: 6 min in total, `[demo] RESULT: PASS`.

## Result
```
[cart] 477 scans (477 new) -> /data/ParkingLot/sensor_data/radar/backward_cart  201x201 px, 1.0 m/px
[octave] 477 scans -> sinogram FFT descriptors (14x18) in 343.5 s (720.2 ms/scan)
[octave] 427 queries, 91378 descriptor comparisons in 8.1 s
[octave] criterion  5 m: revisit queries 92/427, top-1 correct on revisits 0.728, max F1 0.810 (P 0.970 R 0.696 at thr 0.0008)
[octave] criterion 10 m: revisit queries 122/427, top-1 correct on revisits 0.590, max F1 0.709 (P 1.000 R 0.549 at thr 0.0009)
[octave] criterion 20 m: revisit queries 248/427, top-1 correct on revisits 0.609, max F1 0.571 (P 0.465 R 0.741 at thr 0.0017)
[cpp] 477 frames, 427 queries; mean descriptor 2.10 ms, mean query 0.12 ms
[cpp] criterion    5 m: revisit queries 92/427, top-1 correct on revisits 0.870, max F1 0.872 (P 0.915 R 0.833 at thr 0.00121)
[cpp] criterion   10 m: revisit queries 122/427, top-1 correct on revisits 0.803, max F1 0.788 (P 0.976 R 0.661 at thr 0.00121)
[cpp] criterion   20 m: revisit queries 247/427, top-1 correct on revisits 0.648, max F1 0.576 (P 0.488 R 0.704 at thr 0.00191)
mean desc 5.35 ms, mean query 0.23 ms (db=477)
[demo] max F1 @ 20 m: octave=0.5714 cpp=0.5761
[demo] RESULT: PASS
```
For reference, the paper (Table II) reports intra-session max F1 at 20 m on the gated sequences: DCC 0.735, KAIST 0.781, Riverside 0.897, Sejong 0.858, Oxford 0.543 and 0.734. The ParkingLot sample is not in the paper, so these numbers are not directly comparable. ParkingLot is a small (108 x 69 m) lot driven in loops. At 20 m, 58% of queries count as revisits even when the vehicle is in another aisle, which is a harder case for top-1 recognition than road sequences. Tighter criteria give higher F1.

## How to reproduce
```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/hyesu-jang__RaPlace.git
cd hyesu-jang__RaPlace
docker build --progress=plain -t osrr/hyesu-jang__raplace:demo .
mkdir -p <data> && chmod 777 <data>     # download cache, written by the container's non-root user
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void -v <data>:/data osrr/hyesu-jang__raplace:demo
# options: -e REVISIT_CRITERIA="5 10 20" -e CART_SIZE=401 -e CART_RES=0.5 -e MAX_FRAMES=120
#          -e SEQ_DIR=/data/<MulRan seq with global_pose.csv and sensor_data/radar/polar> -e OUT_DIR=/data/out
```

## Limitations / notes
- The paper's datasets were not used because they are behind request and registration forms. Only the public ParkingLot sample was run, so the paper's F1 and AUC numbers are unverified. With access, the same image runs any MulRan sequence through `SEQ_DIR`.
- The authors' Cartesian image size and resolution are not stated in the repo or the paper. 201x201 at 1 m/px is my choice, made because Octave's m-file `radon` is slow: 0.72 s per scan here, against 86.6 ms reported for MATLAB.
- The thresholds were extended past the upstream `[0, 0.01]`. On ParkingLot the best thresholds (0.0008–0.0017) fall inside the upstream range anyway.
- The hierarchical search (commented out in `main.m`) and the Python port were not run. Revisitness follows the Scan Context definition, because upstream leaves it undefined.
- CPU only. No GPU is needed, and none was used.
- Build and run logs were kept on the replication host (not included).

## Review note (2026-12-15)
Partial confirmed. The upstream MATLAB evaluation ran under Octave and the C++ port ran alongside it, on the public MulRan ParkingLot sample only. The paper's sequences (MulRan DCC/KAIST/Riverside/Sejong and Oxford) are behind request forms and were not run, so no Table II number was reproduced. The Cartesian image size (201 px at 1 m/px) and the revisitness definition are the replicator's choices; the repo does not state them.
