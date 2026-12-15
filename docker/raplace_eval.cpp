// Runs the RaPlace-Light C++ port (raplace_cpp/) over a MulRan polar directory and
// writes one CSV line per query: frame, best_idx, min_dist (ground truth is matched later).
//   raplace_eval <polar_dir> <out_csv> [max_frames]
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

#include "raplace.hpp"

namespace fs = std::filesystem;

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s <polar_dir> <out_csv> [max_frames]\n", argv[0]);
    return 1;
  }
  std::vector<std::string> files;
  for (const auto& e : fs::directory_iterator(argv[1])) {
    if (e.path().extension() == ".png") files.push_back(e.path().string());
  }
  std::sort(files.begin(), files.end());
  const size_t max_frames = argc > 3 ? std::stoul(argv[3]) : 0;
  if (max_frames > 0 && files.size() > max_frames) files.resize(max_frames);

  raplace::Params p;
  raplace::Descriptor desc_gen(p);
  raplace::Matcher matcher(p);
  FILE* out = std::fopen(argv[2], "w");
  if (!out) return 1;
  std::fprintf(out, "frame,stamp,best_idx,min_dist\n");
  double t_desc = 0, t_query = 0;
  int n_q = 0;
  for (size_t i = 0; i < files.size(); ++i) {
    cv::Mat polar = cv::imread(files[i], cv::IMREAD_GRAYSCALE);
    auto t0 = std::chrono::steady_clock::now();
    cv::Mat d = desc_gen.fromPolar(polar);
    auto t1 = std::chrono::steady_clock::now();
    int best = -1;
    double dist = 0;
    bool ok = matcher.query(d, &best, &dist);
    auto t2 = std::chrono::steady_clock::now();
    matcher.add(d);
    t_desc += std::chrono::duration<double, std::milli>(t1 - t0).count();
    t_query += std::chrono::duration<double, std::milli>(t2 - t1).count();
    const std::string stamp = fs::path(files[i]).stem().string();
    std::fprintf(out, "%zu,%s,%d,%.6f\n", i, stamp.c_str(), ok ? best : -1, ok ? dist : -1.0);
    if (ok) ++n_q;
  }
  std::fclose(out);
  std::printf("[cpp] %zu frames, %d queries; mean descriptor %.2f ms, mean query %.2f ms\n",
              files.size(), n_q, t_desc / files.size(), t_query / files.size());
  return 0;
}
