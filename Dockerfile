# RaPlace (IROS 2023) -- radar place recognition with Radon transform + mutable threshold.
#
# Runs the paper's MATLAB code (GNU Octave, no MATLAB licence) and the lightweight C++ port
# (raplace_cpp/) on the public MulRan "ParkingLot" sample (radar polar PNGs + global_pose.csv,
# ~200 MB, fetched from the public Google Drive folder linked on the MulRan download page).
#
# Build:   docker build --progress=plain -t osrr/hyesu-jang__raplace:demo .
# Run:     docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void \
#              -v <data>:/data osrr/hyesu-jang__raplace:demo
#          (<data> caches the download; omit -v to download into the container)
# Options (-e):  REVISIT_CRITERIA="5 10 20"  revisit thresholds in metres
#                CART_SIZE=201 CART_RES=1.0  Cartesian image for the Octave path (px, m/px)
#                MAX_FRAMES=0                use only the first N scans (0 = all 477)
#                OUT_DIR=/data/out           where PR counters / CSVs are written
#                SEQ_DIR=/data/<seq>         use another MulRan sequence already on disk
#                                            (<seq>/global_pose.csv, <seq>/sensor_data/radar/polar/*.png)
# The demo prints "[demo] RESULT: PASS" when both the Octave pipeline and the C++ port run
# and find correct loop closures (max F1 > 0.5 at the largest revisit criterion).
FROM ubuntu:22.04

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
        octave octave-image \
        build-essential cmake libopencv-dev \
        python3 python3-numpy python3-opencv \
        curl ca-certificates unzip \
    && rm -rf /var/lib/apt/lists/*

COPY . /raplace
WORKDIR /raplace

# -march=native in the upstream CMakeLists would tie the binary to the build host's CPU
RUN cmake -S raplace_cpp -B /opt/raplace_build -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_CXX_FLAGS_RELEASE="-O3" \
    && cmake --build /opt/raplace_build -j3 \
    && g++ -O3 -std=c++17 docker/raplace_eval.cpp raplace_cpp/raplace.cpp -Iraplace_cpp \
        $(pkg-config --cflags --libs opencv4) -o /opt/raplace_build/raplace_eval

RUN useradd -m -u 1000 raplace && mkdir -p /data && chown raplace /data
USER raplace
ENV DATA_ROOT=/data
CMD ["bash", "/raplace/docker/run_demo.sh"]
