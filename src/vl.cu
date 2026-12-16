// ============================================================================
// VortexLab 3D (VL) - a simplified CM1-style vortex model for the terminal.
//
//   VL.exe                      interactive menu: pick a preset, change settings, run
//   VL.exe --namelist [file]    run from a namelist file (default namelist.input)
//   VL.exe --advanced [file]    same as --namelist
//   VL.exe --restart file.vlr   continue a run (with --namelist: changed settings)
//   VL.exe --cpu ...            run on the CPU cores instead of the GPU (any of the above)
//   VL.exe --help
//
// Output: a 3D NetCDF file (time, z, y, x) for VisIt / ParaView / Python, a CSV
// time series, and a copy of the settings as a namelist file.
//
// Build (GPU):  nvcc -O3 -std=c++17 --extended-lambda -Xcompiler /openmp -o VL.exe src/vl.cu -lcufft
//               (Linux: -Xcompiler -fopenmp -lgomp; the OpenMP flag makes --cpu use every core)
// Build (CPU):  g++ -O3 -std=c++17 -fopenmp -x c++ src/vl.cu -o VL
// ============================================================================
#include "backend.h"
#include "params.h"
#include "model.h"
#include "ncwriter.h"
#include "render.h"
#include "surface.h"
#include "terrain.h"
#include "restart.h"
#include "ui.h"
#include <csignal>
#include <chrono>
#include <condition_variable>
#include <ctime>
#include <deque>
#include <mutex>
#include <thread>
#include <filesystem>
#include <iostream>
#include <string>

static const char* VL_VERSION = "3.2";
static volatile sig_atomic_t g_stop = 0;
static bool g_noNc = false;   // --no-nc: skip the NetCDF file (and the VisIt files that open it)
// continuing a run: the restart file, and the settings it was made with (some can't change)
static RestartFile* g_rst = nullptr; static Params g_rstParams;
static const char* kLocked[] = { "nx", "ny", "nz", "L", "H", "dz_bot", "follow_domain", "seed", "surface", "trees", "tree_layout", "tree_cover", "tree_patch_size", "tree_height",
                                 "ground", "city", "town_spacing" };
static bool isLocked(const char* key) { for (auto k : kLocked) if (strcmp(k, key) == 0) return true; return false; }
static void onSigint(int) { g_stop = 1; }

// ----------------------------------------------------------------- helpers ----
static std::string trim(std::string s) {
  size_t a = s.find_first_not_of(" \t\r\n"); if (a == std::string::npos) return "";
  size_t b = s.find_last_not_of(" \t\r\n"); return s.substr(a, b - a + 1);
}
static std::string ask(const std::string& prompt) {
  std::cout << prompt << std::flush; std::string s;
  if (!std::getline(std::cin, s)) { std::cout << "\n"; exit(0); }
  return trim(s);
}
static std::string fmtMB(double bytes) { char b[32]; if (bytes >= 1e9) snprintf(b, sizeof b, "%.2f GB", bytes / 1e9); else snprintf(b, sizeof b, "%.1f MB", bytes / 1e6); return b; }
static std::string fmtTime(double s) { char b[32]; int m = (int)(s / 60); snprintf(b, sizeof b, "%d:%04.1f", m, s - 60 * m); return b; }
static std::string withCommas(long v) { std::string s = std::to_string(v); for (int i = (int)s.size() - 3; i > 0; i -= 3) s.insert(i, ","); return s; }
static bool fileExists(const std::string& f) { FILE* x = fopen(f.c_str(), "r"); if (x) { fclose(x); return true; } return false; }
static std::string joinPath(const std::string& dir, const std::string& f) {
  if (dir.empty() || dir == ".") return f;
#ifdef _WIN32
  const char* sep = "\\";
#else
  const char* sep = "/";
#endif
  const char last = dir.back(); return (last == '/' || last == '\\') ? dir + f : dir + sep + f;
}

// ------------------------------------------------------------------- movie ----
// The fog movie is rendered here and encoded by ffmpeg (found next to VL.exe or on the PATH).
static std::string g_exeDir;
static std::string findFfmpeg() {
#ifdef _WIN32
  const std::string local = joinPath(g_exeDir, "ffmpeg.exe");
  if (!g_exeDir.empty() && fileExists(local)) return local;
  if (system("ffmpeg -version >nul 2>&1") == 0) return "ffmpeg";
#else
  const std::string local = joinPath(g_exeDir, "ffmpeg");
  if (!g_exeDir.empty() && fileExists(local)) return local;
  if (system("ffmpeg -version >/dev/null 2>&1") == 0) return "ffmpeg";
#endif
  return "";
}
static const int kMovieFps = 60;   // movie playback rate (frames per second)
// raw RGB frames on stdin -> high-quality H.264 .mp4 (CRF 16) at kMovieFps
static FILE* openMovie(const std::string& ffmpeg, const std::string& out, int w, int h) {
  std::string cmd = "\"" + ffmpeg + "\" -loglevel error -y -f rawvideo -pix_fmt rgb24 -s " + std::to_string(w) + "x" + std::to_string(h) +
                    " -r " + std::to_string(kMovieFps) + " -i - -c:v libx264 -preset medium -crf 16 -pix_fmt yuv420p -movflags +faststart \"" + out + "\"";
#ifdef _WIN32
  cmd = "\"" + cmd + "\"";   // cmd.exe drops the outer pair of quotes
  return _popen(cmd.c_str(), "wb");
#else
  return popen(cmd.c_str(), "w");
#endif
}
static int closeMovie(FILE* f) {
#ifdef _WIN32
  return _pclose(f);
#else
  return pclose(f);
#endif
}

// Movie frames go to ffmpeg from a background thread, so the GPU renders the next frame while the last one
// is piped (13% of a default run with all six movies). One queue, so each movie's frames stay in order; when
// `cap` frames wait, the run waits for ffmpeg. A movie whose ffmpeg stopped gets no more frames; close the
// files only after finish(), as frames for them may still be queued.
struct FrameWriter {
  struct Job { FILE* f; std::vector<unsigned char> px; int id; };
  std::mutex mu; std::condition_variable cv; std::deque<Job> q; std::vector<std::vector<unsigned char>> pool;
  std::vector<char> bad; bool done = false; std::thread th; static const size_t cap = 12;
  void start(int movies) {
    bad.assign(movies, 0);
    th = std::thread([this] {
      for (;;) {
        Job j;
        { std::unique_lock<std::mutex> lk(mu); cv.wait(lk, [&] { return done || !q.empty(); }); if (q.empty()) return; j = std::move(q.front()); q.pop_front(); }
        cv.notify_all();
        const bool ok = fwrite(j.px.data(), 1, j.px.size(), j.f) == j.px.size();
        std::lock_guard<std::mutex> lk(mu); if (!ok) bad[j.id] = 1; pool.push_back(std::move(j.px));
      }
    });
  }
  // queue a copy of a frame for movie id; false: its ffmpeg stopped taking frames
  bool put(int id, FILE* f, const unsigned char* px, size_t n) {
    std::unique_lock<std::mutex> lk(mu);
    cv.wait(lk, [&] { return q.size() < cap || bad[id]; });
    if (bad[id]) return false;
    std::vector<unsigned char> b; if (!pool.empty()) { b = std::move(pool.back()); pool.pop_back(); }
    lk.unlock(); b.assign(px, px + n); lk.lock();
    q.push_back({ f, std::move(b), id }); lk.unlock(); cv.notify_all();
    return true;
  }
  void finish() { if (!th.joinable()) return; { std::lock_guard<std::mutex> lk(mu); done = true; } cv.notify_all(); th.join(); }
  ~FrameWriter() { finish(); }
};

// ------------------------------------------------------------------ device ----
struct DeviceInfo { std::string name; double freeBytes = 0, totalBytes = 0; bool ok = true; };
static DeviceInfo setupDevice(int dev) {
  DeviceInfo d;
#if VL_GPU
  if (!g_cpu) {
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count == 0) {
      d.ok = false;
      d.name = "no NVIDIA GPU found";
      return d;
    }
    if (dev < 0 || dev >= count) { fprintf(stderr, "  note: there is no GPU %d (found %d); using GPU 0\n", dev, count); dev = 0; }
    CUDA_CHECK(cudaSetDevice(dev));
    cudaDeviceProp pr; CUDA_CHECK(cudaGetDeviceProperties(&pr, dev));
    size_t fr = 0, tot = 0; CUDA_CHECK(cudaMemGetInfo(&fr, &tot));
    char b[512]; snprintf(b, sizeof b, "GPU %d: %s (%.1f GB, compute %d.%d)", dev, pr.name, tot / 1e9, pr.major, pr.minor);
    d.name = b; d.freeBytes = (double)fr; d.totalBytes = (double)tot;
    return d;
  }
#endif
  (void)dev;
  int th = 1;
#ifdef _OPENMP
  th = omp_get_max_threads();
#endif
  d.name = "CPU, " + std::to_string(th) + " thread" + (th > 1 ? "s" : "") + (VL_GPU ? " (--cpu, GPU not used)" : " (OpenMP build, no GPU)");
  d.freeBytes = 0;
  return d;
}

// ------------------------------------------------------------ settings view ----
// FFT sizes with only the factors 2, 3, 5 and 7 are fast; others (299 = 13 x 23) make the pressure solve
// slower (299 -> 300 points: the FFTs 40% faster, the whole model 6% on an RTX 5070 Ti)
static bool fastFFTSize(int n) { for (int f : { 2, 3, 5, 7 }) while (n % f == 0) n /= f; return n == 1; }
static void fftSizeNote(const Params& p) {
  const int e = p.sides < 0.5 ? 1 : 0;   // open sides: the FFT has nx - 1 points (the last column holds the boundary)
  std::string tip;
  for (int a = 0; a < 2; a++) {
    const char* key = a ? "ny" : "nx"; const int n = (int)(a ? p.ny : p.nx) - e;
    if (n < 16 || fastFFTSize(n)) continue;
    int m = n; while (!fastFFTSize(m)) m++;
    tip += std::string(tip.empty() ? "" : ", ") + key + " = " + std::to_string(m + e);
  }
  if (!tip.empty()) printf("    tip: %s would make the pressure solve faster (FFT sizes with only the factors 2, 3, 5 and 7)\n", tip.c_str());
}

static void printSummary(const Params& set, const DeviceInfo& dev) {
  const Params p = withSurface(set);   // what the run will use
  const GridInfo g = gridInfo(p);
  std::string e; const int nv = (int)parseOutVars(p.output_vars, e).size();
  const double frames = floor(p.timax * 60 / p.tapfrq + 1e-9) + 1 + (fmod(p.timax * 60, p.tapfrq) > 1e-6 ? 1 : 0);
  printf("  %s Grid %s%d x %d x %d%s = %s cells; dx = dy = %.1f m, dz = %.1f m at the ground to %.1f m at the top; domain %.2f x %.2f x %.2f km\n",
         ui::dot(), ui::bold(), (int)p.nx, (int)p.ny, (int)p.nz, ui::rst(), withCommas(g.cells).c_str(), g.dx, g.dz, 2 * p.H * 1000 / p.nz - g.dz, p.L, g.ly, p.H);
  { std::vector<double> zw; const std::string e = verticalGrid(p, zw); if (!e.empty()) printf("  %s %s%s%s\n", ui::dot(), ui::alert(), e.c_str(), ui::rst()); }
  const double need = Model3D::deviceBytes(p);
  fftSizeNote(p);
  if (onGPU()) {
    const bool big = need > 0.95 * dev.freeBytes;
    printf("  %s Needs about %s of GPU memory (%s free)%s%s%s\n", ui::dot(), fmtMB(need).c_str(), fmtMB(dev.freeBytes).c_str(),
           big ? ui::alert() : "", big ? "  <-- TOO LARGE: lower nx, ny or nz" : "", big ? ui::rst() : "");
  } else printf("  %s Needs about %s of memory\n", ui::dot(), fmtMB(need).c_str());
  if (g_noNc) printf("  %s Output: no NetCDF file (--no-nc); the time series, settings and movies are still written\n", ui::dot());
  else printf("  %s Output: %d variable%s x %.0f frames (every %g s) = about %s of NetCDF\n", ui::dot(), nv, nv == 1 ? "" : "s", frames, p.tapfrq,
              fmtMB(nv * g.cells * 4.0 * frames).c_str());
  if (p.forcing > 0.5)
    printf("  %s Updraft forcing from %.2f to %.2f km high (%.2f m/s2 at its middle, %.2f km radius)\n", ui::dot(),
           std::max(0.0, p.fzc - p.fdep / 2), p.fzc + p.fdep / 2, p.fB, p.frad);
  if (p.turb_amp > 0) {
    printf("  %s Inflow turbulence: +-%g K in %.0f m blocks along the sides (a strip %.0f m wide, up to %.2f km high), new every %g s\n", ui::dot(),
           p.turb_amp, p.turb_block * g.dx, 3 * p.turb_block * g.dx, p.H / 2, p.turb_time);
    if (p.sgs < 0.5) printf("    note: sgs = 'smag' (Smagorinsky) suits a turbulent flow better than the constant eddy viscosity\n");
  }
  if (set.surface < 0.5 && (set.trees > 0.5 || set.city > 0.5))
    printf("  %s Surface off: no trees or towns this run (their settings stay as they are for surface = 'on')\n", ui::dot());
  if (p.trees > 0.5)
    printf("  %s Trees: %s, %g m tall, break at about %g m/s%s\n", ui::dot(),
           p.tree_layout < 0.5 ? (std::to_string((int)lround(p.tree_cover * 100)) + "% of the ground in forest patches").c_str() : "forest everywhere",
           p.tree_height, p.tree_break, p.tree_drag > 0 ? ", slow the wind near the ground" : "");
  if (p.city > 0.5)
    printf("  %s Towns about every %g km, from hamlets to small cities; roofs go at about %g m/s, buildings at %g m/s\n", ui::dot(), p.town_spacing,
           p.city_break, 1.7 * p.city_break);
  if (p.rstfrq > 0) printf("  %s Restart files every %g s and at the end\n", ui::dot(), p.rstfrq);
  else printf("  %s Restart file at the end (continue later with VL.exe --restart)\n", ui::dot());
  if (g_rst) printf("  %s %sContinuing%s from %s at t = %s (timax is the total run length)\n", ui::dot(), ui::strong(), ui::rst(), g_rst->path.c_str(), fmtTime(g_rst->ms.t).c_str());
  if (p.follow_domain > 0.5)
    printf("  %s Domain follows the storm at %g m/s in x (the mean of usfc and utop)\n", ui::dot(), 0.5 * (p.usfc + p.utop));
  if (p.movie > 0.5) {
    const double mf = floor(p.timax * 60 / p.movie_frq + 1e-9) + 1;
    std::string e, names; for (int k : parseMovies(p.movies, e)) names += std::string(names.empty() ? "" : ", ") + movieList()[k].key;
    printf("  %s Movies (%s): %.0f frames each (every %g s) = %.1f s of video at %d frames per second\n", ui::dot(), names.c_str(), mf, p.movie_frq, mf / kMovieFps, kMovieFps);
  }
}

static void printSettings(const Params& p) {
  ui::section("Settings  (preset: " + p.preset + ")");
  const char* group = ""; int i = 0;
  for (auto& d : paramDefs()) {
    i++;
    if (strcmp(group, d.group) != 0) { group = d.group; printf("   %s%s%s\n", ui::sub(), group, ui::rst()); }
    std::string v = fmtVal(d, p); if (*d.unit) v += std::string(" ") + d.unit;
    printf("   %s%3d%s  %s%-14s%s = %s%-14s%s %s%s%s\n", ui::accent(), i, ui::rst(), ui::bold(), d.key, ui::rst(), ui::value(), v.c_str(), ui::rst(), ui::gray(), d.label, ui::rst());
  }
  printf("   %s%3d%s  %s%-14s%s = %s%-14s%s %s%s%s\n", ui::accent(), i + 1, ui::rst(), ui::bold(), "output_vars", ui::rst(), ui::value(), p.output_vars.c_str(), ui::rst(), ui::gray(), "3D fields to write (all, or a list)", ui::rst());
  printf("   %s%3d%s  %s%-14s%s = %s%-14s%s %s%s%s\n", ui::accent(), i + 2, ui::rst(), ui::bold(), "movies", ui::rst(), ui::value(), p.movies.c_str(), ui::rst(), ui::gray(), "Which movies to make (all, or a list)", ui::rst());
}

static bool editSetting(Params& p, int num) {
  const auto& defs = paramDefs();
  if (num == (int)defs.size() + 1) {
    printf("    Variables: fog zvort winterp wspd uinterp vinterp prspert thpert kmh  (or: all)\n");
    std::string v = ask("    output_vars [" + p.output_vars + "]: "); if (v.empty()) return true;
    std::string e; parseOutVars(v, e); if (!e.empty()) { printf("    %s %s\n", ui::bang(), e.c_str()); return false; }
    p.output_vars = v; p.preset = "custom"; return true;
  }
  if (num == (int)defs.size() + 2) {
    for (auto& mv : movieList()) printf("      %-8s %s\n", mv.key, mv.label);
    std::string v = ask("    movies (all, or a list) [" + p.movies + "]: "); if (v.empty()) return true;
    std::string e; parseMovies(v, e); if (!e.empty()) { printf("    %s %s\n", ui::bang(), e.c_str()); return false; }
    p.movies = v; p.preset = "custom"; return true;
  }
  if (num < 1 || num > (int)defs.size()) { printf("    %s No setting number %d\n", ui::bang(), num); return false; }
  const ParamDef& d = defs[num - 1];
  if (g_rst && isLocked(d.key)) {
    printf("    %s %s can't change when continuing a run (the grid, the trees and the seed stay as they were)\n", ui::bang(), d.key);
    return false;
  }
  std::string v;
  if (d.type == P_CHOICE) {
    for (size_t k = 0; k < d.opts.size(); k++) printf("      %zu  %-8s %s\n", k + 1, d.opts[k].first.c_str(), d.opts[k].second.c_str());
    v = ask(std::string("    ") + d.key + " (name or list number) [" + fmtVal(d, p) + "]: "); if (v.empty()) return true;
    // an option name wins over a list number: for adv, "3" means 3rd order, not list entry 3
    bool named = false; for (auto& o : d.opts) if (o.first == v) named = true;
    char* end; long k = strtol(v.c_str(), &end, 10);
    if (!named && *end == 0 && k >= 1 && k <= (long)d.opts.size()) v = d.opts[k - 1].first;
  } else {
    char hint[160];
    snprintf(hint, sizeof hint, "%g-%g", d.lo, d.hi);
    v = ask(std::string("    ") + d.key + " (" + d.label + (*d.unit ? std::string(", ") + d.unit : "") + "; " + hint + ") [" + fmtVal(d, p) + "]: ");
    if (v.empty()) return true;
  }
  const std::string e = setParam(p, d, v);
  if (!e.empty()) { printf("    %s %s\n", ui::bang(), e.c_str()); return false; }
  p.preset = "custom"; return true;
}

// settings that only make sense together (the vertical grid)
static bool gridOk(const Params& p) {
  std::vector<double> zw; const std::string e = verticalGrid(p, zw);
  if (e.empty()) return true;
  printf("  %s %s\n", ui::bang(), e.c_str()); return false;
}
// continuing a run: timax has to reach past the restart time
static bool timaxOk(const Params& p) {
  if (!g_rst || p.timax * 60 > g_rst->ms.t + 1e-6) return true;
  printf("  %s timax (%g min) must be longer than the time the run continues from (%s). Set a larger timax.\n", ui::bang(), p.timax, fmtTime(g_rst->ms.t).c_str());
  return false;
}
// Load a restart file for continuing: its settings become the current ones
static bool loadRestart(const std::string& path, Params& p) {
  static RestartFile rf; std::string err;
  printf("  Reading %s...\n", path.c_str());
  if (!readRestart(path, rf, err)) { printf("  %s %s\n", ui::bang(), err.c_str()); return false; }
  Params q; std::vector<std::string> warn;
  if (!parseNamelist(rf.nml, q, err, warn)) { printf("  %s %s: settings: %s\n", ui::bang(), path.c_str(), err.c_str()); return false; }
  if ((int)q.nx != rf.NX || (int)q.ny != rf.NY || (int)q.nz != rf.NZ) { printf("  %s %s: damaged (grid size)\n", ui::bang(), path.c_str()); return false; }
  g_rst = &rf; g_rstParams = q; p = q;
  return true;
}
// With --restart and --namelist: the settings that can't change must match the restart file
static bool lockedMatch(const Params& p) {
  bool ok = true;
  for (auto& d : paramDefs()) {
    if (!isLocked(d.key) || fabs(p.*(d.ptr) - g_rstParams.*(d.ptr)) < 1e-9) continue;
    fprintf(stderr, "  %s %s is %s in the restart file but %s in the namelist; it can't change when continuing a run\n", ui::bang(), d.key,
            fmtVal(d, g_rstParams).c_str(), fmtVal(d, p).c_str());
    ok = false;
  }
  return ok;
}

static int makeMovies(std::string path, const DeviceInfo& dev);

// Interactive menu. Returns true to run with the chosen settings.
// pick: start by choosing a preset; otherwise go straight to the current settings.
static bool menu(Params& p, const DeviceInfo& dev, bool pick = true) {
  if (pick) {
    ui::section("Pick a starting point");
    const auto& pl = presetList();
    for (size_t i = 0; i < pl.size(); i++) printf("   %s%zu%s  %s\n", ui::accent(), i + 1, ui::rst(), pl[i].label);
    printf("   %s%zu%s  Load settings from a namelist file\n", ui::accent(), pl.size() + 1, ui::rst());
    printf("   %s%zu%s  Continue a run from a restart file (.vlr)\n", ui::accent(), pl.size() + 2, ui::rst());
    printf("   %s%zu%s  Make the movies for a finished run\n", ui::accent(), pl.size() + 3, ui::rst());
    printf("   %sq%s  Quit\n", ui::accent(), ui::rst());
    for (;;) {
      std::string c = ask("\n" + ui::prompt("Choice [1]: "));
      if (c == "q" || c == "Q") return false;
      if (c.empty()) c = "1";
      char* end; long k = strtol(c.c_str(), &end, 10);
      if (*end == 0 && k >= 1 && k <= (long)pl.size()) { g_rst = nullptr; applyPreset(p, pl[k - 1].key); break; }
      if (*end == 0 && k == (long)pl.size() + 2) {
        std::string f = ask(ui::prompt("Restart file (drag it here, or type its path): "));
        if (f.size() >= 2 && (f[0] == '"' || f[0] == '\'') && f.back() == f[0]) f = f.substr(1, f.size() - 2);
        if (f.empty() || !loadRestart(f, p)) continue;
        printf("  Continuing from t = %s. Set timax (the total run length) past that, change any other settings, then r.\n", fmtTime(g_rst->ms.t).c_str());
        break;
      }
      if (*end == 0 && k == (long)pl.size() + 3) {
        std::string f = ask(ui::prompt("Run folder (drag it here, or type its path): "));
        if (f.size() >= 2 && (f[0] == '"' || f[0] == '\'') && f.back() == f[0]) f = f.substr(1, f.size() - 2);
        if (!f.empty()) makeMovies(f, dev);
        printf("\n  Pick another starting point, or q to quit.\n");
        continue;
      }
      if (*end == 0 && k == (long)pl.size() + 1) {
        std::string f = ask(ui::prompt("Namelist file [namelist.input]: ")); if (f.empty()) f = "namelist.input";
        std::string err; std::vector<std::string> warn; Params q;
        if (!readNamelist(f, q, err, warn)) { printf("  %s %s\n", ui::bang(), err.c_str()); continue; }
        for (auto& w : warn) printf("  note: %s\n", w.c_str());
        g_rst = nullptr; p = q; break;
      }
      printf("  %s Type a number from the list, or q\n", ui::bang());
    }
  }
  for (;;) {
    printSettings(p);
    printf("\n"); printSummary(p, dev);
    printf("\n  Type a setting number to change it, or:  %sr%s run   %ss%s save as namelist.input   %sp%s other preset   %sq%s quit\n",
           ui::strong(), ui::rst(), ui::accent(), ui::rst(), ui::accent(), ui::rst(), ui::accent(), ui::rst());
    std::string c = ask(ui::prompt(""));
    if (c.empty()) continue;
    if (c == "q" || c == "Q") return false;
    if (c == "r" || c == "R") {
      if (onGPU() && Model3D::deviceBytes(p) > 0.95 * dev.freeBytes) { printf("  %s Not enough GPU memory for this grid. Lower nx, ny or nz.\n", ui::bang()); continue; }
      if (!timaxOk(p) || !gridOk(p)) continue;
      return true;
    }
    if (c == "s" || c == "S") {
      std::string f = ask(ui::prompt("File name [namelist.input]: ")); if (f.empty()) f = "namelist.input";
      if (fileExists(f)) { std::string y = ask(ui::prompt(f + " exists. Overwrite? [y/N]: ")); if (y != "y" && y != "Y") continue; }
      if (writeNamelist(f, p)) printf("  Saved %s. Run it later with:  VL.exe --namelist %s\n", f.c_str(), f.c_str());
      else printf("  %s Could not write %s\n", ui::bang(), f.c_str());
      continue;
    }
    if (c == "p" || c == "P") return menu(p, dev);
    char* end; long k = strtol(c.c_str(), &end, 10);
    if (*end == 0) editSetting(p, (int)k); else printf("  %s Type a setting number, r, s, p or q\n", ui::bang());
  }
}

// ------------------------------------------------------------ VisIt setup ----
// A VisIt Python script that opens the file and shows the fog as a volume render,
// plus (on Windows) a .bat that finds VisIt and runs it.
static std::string absPath(const std::string& path) {
#ifdef _WIN32
  char buf[4096]; if (_fullpath(buf, path.c_str(), sizeof buf)) { std::string r = buf; for (auto& c : r) if (c == '\\') c = '/'; return r; }
#else
  char* r = realpath(path.c_str(), nullptr); if (r) { std::string s(r); free(r); return s; }
#endif
  return path;
}
static std::string fileName(const std::string& path) { size_t k = path.find_last_of("/\\"); return k == std::string::npos ? path : path.substr(k + 1); }
static void writeVisitFiles(const std::string& base, const std::string& ncName, const Params& p, bool hasFog) {
  const std::string py = base + "_visit.py";
  FILE* f = fopen(py.c_str(), "w"); if (!f) return;
  const double cx = p.L * 500, cy = p.L * p.ny / p.nx * 500;
  fprintf(f,
"# VortexLab: show the ground fog in VisIt as a volume render.\n"
"# Easiest: double-click the matching _open_in_visit.bat (Windows).\n"
"# Or start VisIt with:   visit -s \"%s\"\n"
"# Or in VisIt: Controls > Command..., click Load, pick this file, then Execute.\n"
"import os\n"
"here = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else os.getcwd()\n"
"db = os.path.join(here, \"%s\")\n"
"if not os.path.exists(db): db = \"%s\"\n"
"OpenDatabase(db)\n"
"DeleteAllPlots()\n"
"var = \"%s\"\n"
"AddPlot(\"Volume\", var)\n"
"v = VolumeAttributes()\n"
"def tryset(fn):\n"
"    try: fn()\n"
"    except Exception as e: print('VortexLab script: skipped one volume setting (%%s)' %% e)\n"
"tryset(lambda: setattr(v, 'rendererType', v.RayCasting))\n"
"tryset(lambda: setattr(v, 'lightingFlag', 1))\n"
"tryset(lambda: setattr(v, 'legendFlag', 0))\n"
"tryset(lambda: setattr(v, 'useColorVarMin', 1)); tryset(lambda: setattr(v, 'colorVarMin', 0.0))\n"
"tryset(lambda: setattr(v, 'useColorVarMax', 1)); tryset(lambda: setattr(v, 'colorVarMax', 1.0))\n"
"tryset(lambda: setattr(v, 'samplesPerRay', 400))\n"
"tryset(lambda: setattr(v, 'opacityAttenuation', 0.6))\n"
"# fog colors: blue-gray where thin, white where thick\n"
"def colors():\n"
"    cl = ColorControlPointList()\n"
"    for pos, rgb in ((0.0, (90, 100, 120)), (0.35, (170, 178, 190)), (1.0, (250, 250, 252))):\n"
"        c = ColorControlPoint(); c.position = pos; c.colors = rgb + (255,); cl.AddControlPoints(c)\n"
"    v.colorControlPoints = cl\n"
"tryset(colors)\n"
"# opacity: clear air is invisible, thin fog is a soft haze, thick fog is dense\n"
"def opacity():\n"
"    v.opacityMode = v.FreeformMode\n"
"    for i in range(256):\n"
"        x = i / 255.0\n"
"        v.SetFreeformOpacity(i, int(255 * (0 if x < 0.03 else min(1.0, ((x - 0.03) / 0.97) ** 1.4))))\n"
"tryset(opacity)\n"
"SetPlotOptions(v)\n"
"# dark sky background, no clutter\n"
"a = AnnotationAttributes()\n"
"tryset(lambda: setattr(a, 'backgroundMode', a.Gradient))\n"
"tryset(lambda: setattr(a, 'gradientBackgroundStyle', a.TopToBottom))\n"
"tryset(lambda: setattr(a, 'gradientColor1', (32, 38, 52, 255)))\n"
"tryset(lambda: setattr(a, 'gradientColor2', (8, 9, 12, 255)))\n"
"tryset(lambda: setattr(a, 'foregroundColor', (220, 220, 220, 255)))\n"
"tryset(lambda: setattr(a.axes3D, 'visible', 0))\n"
"tryset(lambda: setattr(a.axes3D, 'bboxFlag', 0))\n"
"tryset(lambda: setattr(a, 'userInfoFlag', 0))\n"
"tryset(lambda: setattr(a, 'databaseInfoFlag', 1))\n"
"tryset(lambda: setattr(a, 'triadFlag', 0))\n"
"SetAnnotationAttributes(a)\n"
"DrawPlots()\n"
"# camera: a little above the ground, looking at the vortex\n"
"view = GetView3D()\n"
"view.viewNormal = (-0.55, -0.75, 0.36)\n"
"view.viewUp = (0, 0, 1)\n"
"view.focus = (%g, %g, %g)\n"
"view.imageZoom = 1.25\n"
"SetView3D(view)\n"
"SetTimeSliderState(TimeSliderGetNStates() - 1)\n"
"print('VortexLab: fog volume ready. Use the time slider (or Play) to animate.')\n",
    py.c_str(), fileName(ncName).c_str(), absPath(ncName).c_str(), hasFog ? "fog" : "zvort", cx, cy, std::min(p.H, 2.0) * 300);
  fclose(f);
#ifdef _WIN32
  const std::string bat = base + "_open_in_visit.bat";
  FILE* b = fopen(bat.c_str(), "w"); if (!b) return;
  fprintf(b,
"@echo off\r\n"
"rem Opens this VortexLab run in VisIt with the fog volume render.\r\n"
"set VISIT=\r\n"
"for /d %%%%D in (\"%%ProgramFiles%%\\LLNL\\VisIt*\") do if exist \"%%%%D\\visit.exe\" set \"VISIT=%%%%D\\visit.exe\"\r\n"
"if not defined VISIT for /d %%%%D in (\"%%LOCALAPPDATA%%\\Programs\\LLNL\\VisIt*\") do if exist \"%%%%D\\visit.exe\" set \"VISIT=%%%%D\\visit.exe\"\r\n"
"if not defined VISIT (\r\n"
"  echo Could not find VisIt in \"%%ProgramFiles%%\\LLNL\". Start VisIt yourself, then use\r\n"
"  echo Controls ^> Command..., Load \"%s\", and Execute.\r\n"
"  pause\r\n"
"  exit /b 1\r\n"
")\r\n"
"cd /d \"%%~dp0\"\r\n"
"start \"\" \"%%VISIT%%\" -s \"%%~dp0%s\"\r\n",
    fileName(py).c_str(), fileName(py).c_str());
  fclose(b);
#endif
}

// ---------------------------------------------------------------------- run ----
// interactive: ask after the run whether to keep the video
// set: the settings as chosen (saved with the output and in restart files); p: what the run uses (withSurface).
// movieBase (--make-movie): only make the movies, as <movieBase>_<movie>.mp4 in a finished run's folder;
// nothing else is written there.
static int run(const Params& set, const std::string& outDir, bool interactive, const std::string& movieBase = "") {
  const bool movOnly = !movieBase.empty(), noNc = g_noNc || movOnly;
  Params p = withSurface(set); if (movOnly) p.movie = 1;
  std::string err; const std::vector<int> vars = parseOutVars(p.output_vars, err);
  if (!err.empty()) { fprintf(stderr, "  %s %s\n", ui::bang(), err.c_str()); return 1; }

  char stampb[32]; time_t now = time(nullptr); strftime(stampb, sizeof stampb, "%Y%m%d_%H%M%S", localtime(&now));
  std::string base = movieBase;
  if (!movOnly) {
    // each run gets its own folder inside the output folder: <outDir>/vortexlab_<preset>_<date>/
    std::string runName = "vortexlab_" + p.preset + "_" + stampb;
    std::error_code ec; std::filesystem::create_directories(outDir, ec);
    for (int k = 2; !ec && std::filesystem::exists(joinPath(outDir, runName), ec); k++)   // two runs in the same second
      runName = "vortexlab_" + p.preset + "_" + stampb + "_" + std::to_string(k);
    const std::string runDir = joinPath(outDir, runName);
    if (!ec) std::filesystem::create_directory(runDir, ec);
    if (ec) { fprintf(stderr, "  %s Cannot create output folder %s: %s\n", ui::bang(), runDir.c_str(), ec.message().c_str()); return 1; }

    // output file names (the files keep the run name, so they still make sense if moved)
    base = joinPath(runDir, runName);
  }
  const std::string ncName = base + ".nc", csvName = base + "_timeseries.csv", nmlName = base + "_namelist.input";

  const RestartFile* rf = g_rst;
  printf("\n  Setting up the model%s...\n", rf ? " from the restart file" : "");
  Model3D m; m.init(p, rf ? &rf->ms : nullptr);
  const int NX = m.NX, NY = m.NY, NZ = m.NZ; const long n = m.n;
  const double tEnd = p.timax * 60, tStart = m.t;
  Terrain ter; ter.init(p, m, tEnd, rf ? &rf->ts : nullptr);

  // NetCDF file
  std::vector<float> xs(NX), ys(NY), zs(NZ);
  for (int i = 0; i < NX; i++) xs[i] = (float)((i + 0.5) * m.dx);
  for (int j = 0; j < NY; j++) ys[j] = (float)((j + 0.5) * m.dx);
  for (int k = 0; k < NZ; k++) zs[k] = (float)m.zcH[k];   // stretched levels
  std::vector<NcWriter::Att> g = {
    { "Conventions", true, "CF-1.6", 0 }, { "title", true, "VortexLab 3D output", 0 },
    { "source", true, std::string("VortexLab ") + VL_VERSION + ": simplified CM1-style 3D Boussinesq vortex model (" + (onGPU() ? "CUDA" : "CPU") + " run)", 0 },
    { "history", true, std::string("Created ") + stampb, 0 }, { "param_preset", true, p.preset, 0 }, { "param_output_vars", true, p.output_vars, 0 },
  };
  if (rf) g.push_back({ "restart_from", true, absPath(rf->path), 0 });
  for (auto& d : paramDefs()) {
    if (d.type == P_CHOICE) g.push_back({ std::string("param_") + d.key, true, fmtVal(d, set), 0 });
    else g.push_back({ std::string("param_") + d.key, false, "", set.*(d.ptr) });
  }
  std::vector<NcWriter::Var3> v3;
  for (int vi : vars) { auto& o = outVars()[vi]; v3.push_back({ o.nc, { { "units", true, o.units, 0 }, { "long_name", true, o.longname, 0 } } }); }
  NcWriter nc;
  if (!noNc && !nc.open(ncName, NX, NY, NZ, xs, ys, zs, g, v3)) { fprintf(stderr, "  %s Cannot create %s\n", ui::bang(), ncName.c_str()); return 1; }
  FILE* csv = movOnly ? nullptr : fopen(csvName.c_str(), "w");
  if (!movOnly && !csv) { fprintf(stderr, "  %s Cannot create %s\n", ui::bang(), csvName.c_str()); return 1; }
  if (csv) fprintf(csv, "time_s,dt_s,step,max_wind_sfc_ms,max_wind_ms,max_zeta_sfc_s-1,max_zeta_s-1,min_pprime_hPa,max_w_ms,min_w_ms,mean_ke_m2s-2,center_x_km,center_y_km,trees_down,debris_flying,buildings_hit,buildings_destroyed\n");
  if (!movOnly) writeNamelist(nmlName, set);
  bool hasFog = false; for (int vi : vars) if (std::string(outVars()[vi].nc) == "fog") hasFog = true;
  if (!noNc) writeVisitFiles(base, ncName, p, hasFog);

  // movies (movieList()): each one is its own ffmpeg; the map movies update their swaths after every step
  struct Movie { int kind; std::string name; FILE* f; long frames; bool stopped; };
  std::vector<Movie> movies; FrameWriter writer; FogRenderer fr; SurfaceFields sfc; bool needSfc = false;
  const float zsign = p.fcor < 0 ? -1.f : 1.f;   // cyclonic: the sense of the background rotation
  if (p.movie > 0.5) {
    std::string e; const std::vector<int> kinds = parseMovies(p.movies, e);
    const std::string ff = e.empty() ? findFfmpeg() : "";
    if (!e.empty()) printf("  note: %s, so no movies are made.\n", e.c_str());
    else if (ff.empty()) printf("  note: ffmpeg was not found, so no movies are made. Install ffmpeg, or put ffmpeg.exe next to VL.exe.\n");
    else for (int k : kinds) {
      if (k == 5 && !ter.on) { if (p.movies != "all") printf("  note: the damage movie needs trees = 'yes' or city = 'yes'; skipped.\n"); continue; }
      if (k >= 2 && k <= 4 && !needSfc) {   // the ground movies
        sfc.init(NX, NY, m.dx, m.umove, p.timax * 60); if (rf) restoreSwath(sfc, *rf);
        sfc.update(m.u, m.v, m.t); needSfc = true;
      }
      if (!fr.img) { fr.init(); fr.zlut = m.zlutC; }
      Movie mv{ k, base + movieList()[k].suffix + ".mp4", nullptr, 0, false };
      mv.f = openMovie(ff, mv.name, fr.W, fr.H);
      if (mv.f) movies.push_back(mv); else printf("  note: could not start ffmpeg for %s.\n", mv.name.c_str());
    }
  }
  if (!movies.empty()) writer.start((int)movies.size());
  // the damage movie's camera follows the vortex (smoothly), from close by
  Camera dcam; dcam.x = m.Lx / 2; dcam.y = m.Ly / 2; dcam.z = 40; dcam.zoom = 0.15;
  VortexTracker dtrack;   // the vortex it follows, found again at every frame
  std::vector<real> zlow; std::vector<float> zsfc;
  auto movieFrame = [&]() {
    const real* zc = nullptr;   // 3D vorticity, computed once per frame time when a movie needs it
    auto vortNow = [&]() { if (!zc) zc = m.centerVorticity(); return zc; };
    const double sx = m.umove * m.t, sy = m.vmove * m.t; const float zm = (float)p.movie_zeta;
    for (size_t mi = 0; mi < movies.size(); mi++) {
      Movie& mv = movies[mi];
      if (!mv.f || mv.stopped) continue;
      fr.dust = (mv.kind == 0 || mv.kind == 5) && ter.on ? ter.dust : nullptr;   // the dust cloud in the fog and damage movies
      const unsigned char* px; const size_t bytes = (size_t)fr.W * fr.H * 3;
      if (mv.kind == 0) px = fr.render(m.tr, NX, NY, NZ, m.dx, m.dz, sx, sy, R3_FOG, 1, 1, GroundTex(), &ter.view);
      else if (mv.kind == 5) {
        {   // the vortex now: vorticity of the lowest levels (cyclonic positive), its strongest compact peak, followed
          const long nh = (long)NX * NY; const int nk = std::min(3, NZ);
          zlow.resize((size_t)nk * nh); zsfc.assign(nh, 0.f); to_host(zlow.data(), vortNow(), (size_t)nk * nh);
          for (int k = 0; k < nk; k++) for (long q = 0; q < nh; q++) zsfc[q] += (float)(zsign * zlow[(size_t)k * nh + q] / nk);
          if (dtrack.update(zsfc.data(), NX, NY, m.dx, 0.2 * p.movie_zeta)) {   // follow it closely, but without jerks
            dcam.x += 0.45 * (dtrack.cx - dcam.x); dcam.y += 0.45 * (dtrack.cy - dcam.y);
          }
        }
        unsigned char* q = fr.render(vortNow(), NX, NY, NZ, m.dx, m.dz, sx, sy, R3_GHOST, zm, zsign, GroundTex(), &ter.view, &dcam);
        std::string lab = p.trees > 0.5 ? "trees down: " + withCommas((long)ter.treesDown()) : "";
        if (p.trees > 0.5) { const long db = (long)ter.treesDebarked(); if (db > 0) lab += " (" + withCommas(db) + " debarked)"; }
        if (p.city > 0.5) lab += (lab.empty() ? "" : "   ") + std::string("buildings hit: ") + withCommas((long)ter.buildingsHit()) + " (" + withCommas((long)ter.buildingsDestroyed()) + " destroyed)";
        labelFrame(q, fr.W, fr.H, "Damage and debris", lab + "    white: the vortex", m.t); px = q;
      }
      else if (mv.kind == 1) {
        unsigned char* q = fr.render(vortNow(), NX, NY, NZ, m.dx, m.dz, sx, sy, R3_VORT, zm, zsign);
        labelFrame(q, fr.W, fr.H, "Vertical vorticity", "red = cyclonic, blue = anticyclonic", m.t); px = q;
      } else {   // a surface field on the ground, the vortex as a faint white column
        GroundTex g; g.ny = NY; g.zmax = zm; g.zsign = zsign;
        if (mv.kind == 2) { g.f = sfc.cz; g.w = NX; g.cmap = 1; }
        else if (mv.kind == 3) { g.f = sfc.cw; g.w = NX; }
        else { g.f = sfc.sw; g.w = sfc.NXc; g.shift = sfc.shiftAt(m.t); }
        unsigned char* q = fr.render(vortNow(), NX, NY, NZ, m.dx, m.dz, sx, sy, R3_GHOST, zm, zsign, g);
        static const char* titles[3] = { "Surface vorticity", "Surface wind speed", "Max wind swath" };
        labelFrame(q, fr.W, fr.H, titles[mv.kind - 2], "on the ground (lowest model level); white: the vortex above", m.t);
        const int cw = fr.W / 2, ch = std::max(10, fr.H / 45);
        colorbar(q, fr.W, fr.H, (fr.W - cw) / 2, (fr.W + cw) / 2, fr.H - ch - fr.H / 14, fr.H - fr.H / 14, mv.kind == 2, zm, zsign);
        px = q;
      }
      if (writer.put((int)mi, mv.f, px, bytes)) { mv.frames++; continue; }
      printf("\n  note: ffmpeg stopped taking frames; %s ends here.\n", mv.name.c_str());
      mv.stopped = true;
    }
  };

  std::vector<float> host(n);
  auto writeFrame = [&]() {
    if (noNc) return;
    nc.beginRecord(m.t);
    for (int vi : vars) { to_host(host.data(), m.fbuf + (long)vi * n, n); nc.writeField(host.data()); }
    nc.endRecord();
  };
  auto csvRow = [&](const Diag& d) {
    if (!csv) return;
    fprintf(csv, "%.4f,%.5f,%ld,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.0f,%.0f,%.0f,%.0f\n", d.t, d.dt, d.step, d.sfcmax, d.smax, d.zvsfc, d.zvmax,
            d.pmin, d.wmax, d.wmin, d.ke, d.cx / 1000, d.cy / 1000, ter.treesDown(), ter.debrisFlying(), ter.buildingsHit(), ter.buildingsDestroyed());
    fflush(csv);
  };

  const double tap = p.tapfrq, dDiag = tap / 8;
  // restart files: <run>_restart_<m>m<ss>s.vlr
  auto rstName = [&](double t) { char b[64]; const int s_ = (int)lround(t); snprintf(b, sizeof b, "_restart_%03dm%02ds.vlr", s_ / 60, s_ % 60); return base + b; };
  double lastRst = -1; std::string lastRstName;
  auto saveRestart = [&]() {
    if (movOnly) return true;
    const std::string nm = rstName(m.t);
    if (writeRestart(nm, set, m, ter, needSfc ? &sfc : nullptr)) { lastRst = m.t; lastRstName = nm; return true; }
    printf("\n  %s Could not write the restart file %s\n", ui::bang(), nm.c_str()); return false;
  };
  auto nextMultiple = [&](double t, double every) { return (floor(t / every + 1e-9) + 1) * every; };
  ui::section("Run");
  printf("  Writing ");
  if (!noNc) printf("%s%s%s\n          ", ui::gray(), ncName.c_str(), ui::rst());
  if (!movOnly) printf("%s%s%s\n          %s%s%s\n", ui::gray(), csvName.c_str(), ui::rst(), ui::gray(), nmlName.c_str(), ui::rst());
  for (size_t i = 0; i < movies.size(); i++) printf("%s%s%s%s\n", movOnly && i == 0 ? "" : "          ", ui::gray(), movies[i].name.c_str(), ui::rst());
  if (movOnly && movies.empty()) { printf("no movies (see the notes above)\n"); return 1; }
  if (rf) printf("  Continuing from %s at t = %s\n", rf->path.c_str(), fmtTime(tStart).c_str());
  if (movOnly) printf("  The run is done again from the start to make the movies: the same settings and seed, so the same storm\n"
                      "  (the time steps land on the movie frames, so details such as the trees knocked down can differ a little).\n");
  printf("  Press %sCtrl+C%s to stop early (the files stay valid%s).\n\n", ui::bold(), ui::rst(), movOnly ? "" : ", and a restart file is written");
  printf("%s   time (m:s)   dt (s)    step  max wind   max w   min w   min p'   max zeta   steps/s   frame%s\n", ui::accent(), ui::rst());
  printf("%s                                   (m/s)   (m/s)   (m/s)    (hPa)      (1/s)%s\n", ui::gray(), ui::rst());

  m.makeFrame(); Diag d = m.diagnostics(); csvRow(d); writeFrame(); movieFrame();
  auto t0 = std::chrono::steady_clock::now(); const long step0 = m.nstep; auto tLast = t0;
  auto rowText = [&](const Diag& dd, double sps, const char* tail) {
    printf("  %10s  %7.3f  %6ld  %8.2f  %6.2f  %6.2f  %7.2f  %9.4f  %8.1f   %s", fmtTime(dd.t).c_str(), dd.dt, dd.step, dd.smax, dd.wmax, dd.wmin, dd.pmin, dd.zvmax, sps, tail);
  };
  rowText(d, 0, ""); printf("%s1%s%s\n", ui::strong(), ui::rst(), ui::eol());
  double nextOut = nextMultiple(tStart, tap), nextDiag = tStart + dDiag, nextMovie = nextMultiple(tStart, p.movie_frq); int frame = 1;
  double nextRst = p.rstfrq > 0 ? nextMultiple(tStart, p.rstfrq) : 1e300;
  signal(SIGINT, onSigint);
  while (m.t < tEnd - 1e-9 && !g_stop) {
    m.dtLimit = std::min(std::min(std::min(nextOut, tEnd), movies.empty() ? 1e300 : nextMovie), nextRst) - m.t;   // land exactly on output times
    m.step();
    if (m.blown) {
      printf("\n\n  %s The model became numerically unstable at t = %.1f s (winds blew up).\n", ui::bang(), m.t);
      printf("    Try a lower cfl, a smaller dtmax, more diffusion (larger kconst or kdiff6), or a coarser grid.\n");
      break;
    }
    ter.step(m);
    if (needSfc) sfc.update(m.u, m.v, m.t);
    if (!movies.empty() && (m.t >= nextMovie - 1e-6 || m.t >= tEnd - 1e-6)) { movieFrame(); while (nextMovie <= m.t + 1e-6) nextMovie += p.movie_frq; }
    const bool out = m.t >= nextOut - 1e-6 || m.t >= tEnd - 1e-6;
    if (out || m.t >= nextDiag - 1e-9) {
      m.makeFrame(); d = m.diagnostics(); csvRow(d);
      nextDiag = m.t + dDiag;
      auto tn = std::chrono::steady_clock::now();
      const double el = std::chrono::duration<double>(tn - t0).count();
      const double sps = el > 0 ? (m.nstep - step0) / el : 0;
      if (out) {
        writeFrame(); frame++;
        while (nextOut <= m.t + 1e-6) nextOut += tap;
        // pad to the width of the ETA text so the \r overwrite leaves no leftovers
        char tail[64]; snprintf(tail, sizeof tail, "%s%-16d%s%s\n", ui::strong(), frame, ui::rst(), ui::eol());
        printf("\r"); rowText(d, sps, tail);
      } else if (std::chrono::duration<double>(tn - tLast).count() > 0.25) {
        const double done = (m.t - tStart) / (tEnd - tStart), eta = done > 0 ? el * (1 - done) / done : 0;
        const std::string tail = ui::bar(done) + " " + std::to_string((int)(100 * done)) + "%  ETA " + fmtTime(eta) + (ui::fancy() ? ui::eol() : "    ");
        printf("\r"); rowText(d, sps, tail.c_str()); fflush(stdout); tLast = tn;
      }
    }
    if (m.t >= nextRst - 1e-6) { saveRestart(); while (nextRst <= m.t + 1e-6) nextRst += p.rstfrq; }
  }
  if (!m.blown && m.t > lastRst + 1e-6) saveRestart();   // at the end (also when stopped early)
  dsync();
  const double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (csv) fclose(csv);
  const int recs = nc.records(); nc.close();
  printf("\n  %s%s%s%s at t = %s after %ld steps (%.1f s of computing, %.1f steps/s).\n", ui::bold(), g_stop || m.blown ? ui::value() : ui::strong(),
         g_stop ? "Stopped" : (m.blown ? "Ended" : "Finished"), ui::rst(), fmtTime(m.t).c_str(), m.nstep - step0, el, el > 0 ? (m.nstep - step0) / el : 0);
  if (!noNc) printf("  Wrote %d frames to %s\n", recs, ncName.c_str());
  if (p.trees > 0.5) printf("  %s trees knocked down\n", withCommas((long)ter.treesDown()).c_str());
  if (p.city > 0.5) printf("  %s of %s buildings hit, %s destroyed\n", withCommas((long)ter.buildingsHit()).c_str(), withCommas(ter.nBuild).c_str(),
                           withCommas((long)ter.buildingsDestroyed()).c_str());
  if (!lastRstName.empty()) printf("  Restart file: %s\n    continue it with:  VL.exe --restart \"%s\"   (menu: Continue a run)\n", lastRstName.c_str(), lastRstName.c_str());
  if (!movies.empty()) {
    printf("  Finishing the movies...\r"); fflush(stdout);
    writer.finish();
    for (auto& mv : movies) {
      const int rc = mv.f ? closeMovie(mv.f) : 1;
      printf("  %s %ld frames (%.1f s) to %s\n", rc == 0 ? "Wrote" : "ffmpeg reported a problem; wrote", mv.frames, (double)mv.frames / kMovieFps, mv.name.c_str());
    }
    if (interactive) {
      const std::string a = ask(ui::prompt(movies.size() == 1 ? "Keep the video? [Y/n]: " : "Keep the videos? [Y/n]: "));
      if (a == "n" || a == "N") { for (auto& mv : movies) { std::error_code e; std::filesystem::remove(mv.name, e); } printf("  Deleted.\n"); }
    }
  }
  sfc.release();
  fr.release();
  ter.release();
  if (!noNc) {
#ifdef _WIN32
  ui::section("View it");
  printf("  To see the fog: double-click %s%s_open_in_visit.bat%s\n", ui::bold(), base.c_str(), ui::rst());
  printf("  (or in VisIt: Controls > Command..., Load %s_visit.py, Execute)\n", base.c_str());
#else
  ui::section("View it");
  printf("  To see the fog:  %svisit -s %s_visit.py%s\n", ui::bold(), base.c_str(), ui::rst());
#endif
  printf("  Slices: Add > Pseudocolor > zvort, then Operators > Slicing > Slice (normal Z = horizontal, X or Y = vertical).\n");
  }
  m.release();
  signal(SIGINT, SIG_DFL);   // Ctrl+C quits again (in the menu)
  return m.blown ? 2 : 0;
}

// --make-movie: the movies for a finished run (its folder, or the settings file in it). The run is done again
// from the start with movies on, from the settings saved in its folder (same seed, so the same storm), and
// only the movies are written, next to the run's other files.
static int makeMovies(std::string path, const DeviceInfo& dev) {
  const std::string tag = "_namelist.input";
  auto isSettings = [&](const std::string& f) { return f.size() > tag.size() && f.compare(f.size() - tag.size(), tag.size(), tag) == 0; };
  std::error_code ec;
  if (std::filesystem::is_directory(path, ec)) {
    std::string found;
    for (auto& e : std::filesystem::directory_iterator(path, ec)) { const std::string f = e.path().string(); if (isSettings(f)) { found = f; break; } }
    if (found.empty()) { printf("  %s No *%s file in %s: is it a run folder?\n", ui::bang(), tag.c_str(), path.c_str()); return 1; }
    path = found;
  }
  if (!isSettings(path) || !fileExists(path)) { printf("  %s %s is not a run folder or a run's *%s file\n", ui::bang(), path.c_str(), tag.c_str()); return 1; }
  Params p; std::string err; std::vector<std::string> warn;
  if (!readNamelist(path, p, err, warn)) { printf("  %s %s: %s\n", ui::bang(), path.c_str(), err.c_str()); return 1; }
  for (auto& w : warn) printf("  note (%s): %s\n", path.c_str(), w.c_str());
  std::string e, names; for (int k : parseMovies(p.movies, e)) names += std::string(names.empty() ? "" : ", ") + movieList()[k].key;
  ui::section("Movies for " + path.substr(0, path.size() - tag.size()));
  printf("  %s %s (preset: %s), %g min; movies: %s, a frame every %g s (change movies or movie_frq in that file first if you like)\n",
         ui::dot(), path.c_str(), p.preset.c_str(), p.timax, names.c_str(), p.movie_frq);
  if (!gridOk(p)) return 1;
  if (onGPU() && Model3D::deviceBytes(p) > 0.95 * dev.freeBytes) { printf("  %s Not enough GPU memory for this grid.\n", ui::bang()); return 1; }
  g_rst = nullptr;
  return run(p, "", false, path.substr(0, path.size() - tag.size()));
}

static void usage() {
  printf("VortexLab 3D %s - simplified CM1-style vortex model (%s build)\n\n", VL_VERSION, VL_GPU ? "CUDA" : "CPU/OpenMP");
  printf("  VL.exe                      interactive menu (pick a preset, change settings, run)\n");
  printf("  VL.exe --namelist [file]    run from a namelist file (default: namelist.input)\n");
  printf("  VL.exe --advanced [file]    same as --namelist\n");
  printf("  VL.exe --restart FILE.vlr   continue a run from a restart file, with its settings and a longer timax\n");
  printf("  VL.exe --make-movie DIR     make the movies for a finished run (its folder): the run is done again with\n");
  printf("                              movies on, from the settings saved there, and only the .mp4 files are written\n");
  printf("                              (add --namelist [file] to continue with those settings; the grid can't change)\n");
  printf("  Options:  --out DIR     folder for the run folders (default: output); each run gets its own folder in it\n");
  printf("            --no-nc       do not write the NetCDF (.nc) file; the time series, settings and movies are still written\n");
  printf("            --device N    use GPU number N (default 0)\n");
  printf("            --cpu         run on all CPU cores instead of the GPU (much slower; no GPU needed; 640x360 movies)\n");
  printf("            --help        this text\n\n");
  printf("If the namelist file does not exist, a commented template is written so you can edit it.\n");
}

int main(int argc, char** argv) {
  std::string nml, outDir = "output", rstPath, movieDir; bool useNml = false; int device = 0;
  ui::init();
  { std::error_code e; g_exeDir = std::filesystem::absolute(argv[0], e).parent_path().string(); }
#ifdef SIGPIPE
  signal(SIGPIPE, SIG_IGN);   // if ffmpeg quits, a failed write is reported instead of ending VL
#endif
  for (int i = 1; i < argc; i++) {
    std::string a = argv[i];
    if (a == "--namelist" || a == "--advanced" || a == "-n") {
      useNml = true;
      if (i + 1 < argc && argv[i + 1][0] != '-') nml = argv[++i];
    } else if (a == "--out" && i + 1 < argc) outDir = argv[++i];
    else if (a == "--no-nc") g_noNc = true;
    else if ((a == "--restart" || a == "-r") && i + 1 < argc) rstPath = argv[++i];
    else if (a == "--make-movie" && i + 1 < argc) movieDir = argv[++i];
    else if (a == "--device" && i + 1 < argc) device = atoi(argv[++i]);
    else if (a == "--cpu") {
#if VL_GPU
      g_cpu = true;
#endif
    }
    else if (a == "--help" || a == "-h" || a == "/?") { usage(); return 0; }
    else { fprintf(stderr, "Unknown option '%s'\n\n", a.c_str()); usage(); return 1; }
  }
  const DeviceInfo dev = setupDevice(device);
  ui::logo(VL_VERSION, onGPU() ? "CUDA" : "CPU", dev.name, dev.ok);
  if (!dev.ok) {
    fprintf(stderr, "\n  %s Cannot run: no NVIDIA GPU was found. Check that the NVIDIA driver is installed and\n"
                    "    up to date (running nvidia-smi in a terminal should list your card),\n"
                    "    or run on the CPU instead:  VL.exe --cpu\n", ui::bang());
    if (argc == 1) ask("\n  Press Enter to exit.");
    return 1;
  }

  if (!movieDir.empty()) return makeMovies(movieDir, dev);
  Params p;
  if (!rstPath.empty()) {   // continue a run: the restart file's settings, or a namelist's
    if (!loadRestart(rstPath, p)) return 1;
    if (useNml) {
      if (nml.empty()) nml = fileExists("namelist.input") ? "namelist.input" : "namelist.inputs";
      std::string err; std::vector<std::string> warn; Params q;
      if (!readNamelist(nml, q, err, warn)) { fprintf(stderr, "\n  %s %s: %s\n", ui::bang(), nml.c_str(), err.c_str()); return 1; }
      for (auto& w : warn) printf("  note (%s): %s\n", nml.c_str(), w.c_str());
      if (!lockedMatch(q)) return 1;
      p = q;
    }
    ui::section(std::string("Continuing ") + rstPath + "  (preset: " + p.preset + ")");
    printSummary(p, dev);
    if (!gridOk(p)) return 1;
    if (!timaxOk(p)) { printf("    (continue with:  VL.exe --restart FILE --namelist settings.input  and a larger timax there)\n"); return 1; }
    if (onGPU() && Model3D::deviceBytes(p) > 0.95 * dev.freeBytes) { fprintf(stderr, "  %s Not enough GPU memory for this grid.\n", ui::bang()); return 1; }
    return run(p, outDir, false);
  }
  if (useNml) {
    if (nml.empty()) nml = fileExists("namelist.input") ? "namelist.input" : fileExists("namelist.inputs") ? "namelist.inputs" : "namelist.input";
    if (!fileExists(nml)) {
      applyPreset(p, "tornado");
      if (writeNamelist(nml, p)) printf("\n  %s was not found, so a template was written there.\n  Edit it, then run:  VL.exe --namelist %s\n", nml.c_str(), nml.c_str());
      else fprintf(stderr, "\n  %s %s not found and could not be created\n", ui::bang(), nml.c_str());
      return 1;
    }
    std::string err; std::vector<std::string> warn;
    if (!readNamelist(nml, p, err, warn)) { fprintf(stderr, "\n  %s %s: %s\n", ui::bang(), nml.c_str(), err.c_str()); return 1; }
    for (auto& w : warn) printf("  note (%s): %s\n", nml.c_str(), w.c_str());
    ui::section("Settings from " + nml + "  (preset: " + p.preset + ")");
    printSummary(p, dev);
    if (onGPU() && Model3D::deviceBytes(p) > 0.95 * dev.freeBytes) { fprintf(stderr, "  %s Not enough GPU memory for this grid. Lower nx, ny or nz.\n", ui::bang()); return 1; }
    if (!gridOk(p)) return 1;
    return run(p, outDir, false);
  }
  // after each run, back to the menu with the same settings; q quits
  for (bool pick = true;; pick = false) {
    if (!menu(p, dev, pick)) return 0;
    run(p, outDir, true);
    if (g_rst) { g_rst = nullptr; printf("  (The next run starts from the beginning; pick Continue in the start menu to go on from a restart file.)\n"); }
    g_stop = 0;   // a run stopped with Ctrl+C should not stop the next one
    const std::string a = ask("\n" + ui::prompt("Press Enter to go back to the menu, or q to quit: "));
    if (a == "q" || a == "Q") return 0;
  }
}
