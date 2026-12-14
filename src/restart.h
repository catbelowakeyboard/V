// ============================================================================
// Restart files (.vlr): everything needed to continue a run later, maybe with changed
// settings (not the grid). Written every rstfrq seconds and at the end of a run.
//   Binary, little-endian, all fields as 32-bit floats:
//     "VLRESTART" 1, grid size, the settings (as namelist text), model time and state,
//     fog patches, the max wind swath (if kept), trees and debris (if any), "VLEND".
//   A file is written as name.part and renamed when complete, so a run stopped while
//   writing never leaves a broken restart file behind.
// ============================================================================
#pragma once
#include "model.h"
#include "terrain.h"
#include "surface.h"
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

struct RestartFile {
  std::string path, nml;   // the settings the run had, as namelist text
  int NX = 0, NY = 0, NZ = 0;
  ModelState ms; TerrainState ts;
  bool hasSwath = false; int swNXc = 0, swBase = 0; std::vector<float> swath;
};

namespace rst {
template <class T> inline bool put(FILE* f, const T& v) { return fwrite(&v, sizeof(T), 1, f) == 1; }
template <class T> inline bool putv(FILE* f, const std::vector<T>& v) {
  const uint64_t n = v.size(); return put(f, n) && (n == 0 || fwrite(v.data(), sizeof(T), n, f) == n);
}
template <class T> inline bool get(FILE* f, T& v) { return fread(&v, sizeof(T), 1, f) == 1; }
template <class T> inline bool getv(FILE* f, std::vector<T>& v, uint64_t maxN = (1ull << 34)) {
  uint64_t n = 0; if (!get(f, n) || n > maxN) return false; v.resize((size_t)n);
  return n == 0 || fread(v.data(), sizeof(T), (size_t)n, f) == n;
}
inline bool puts_(FILE* f, const std::string& s) { const uint64_t n = s.size(); return put(f, n) && (n == 0 || fwrite(s.data(), 1, n, f) == n); }
inline bool gets_(FILE* f, std::string& s) {
  uint64_t n = 0; if (!get(f, n) || n > (1u << 24)) return false; s.resize((size_t)n);
  return n == 0 || fread(&s[0], 1, (size_t)n, f) == n;
}
const char MAGIC[10] = "VLRESTART", END[6] = "VLEND";
const uint32_t VERSION = 3;
}  // namespace rst

// sfc may be null (no ground movies, so no swath kept)
inline bool writeRestart(const std::string& path, const Params& p, const Model3D& m, const Terrain& ter, const SurfaceFields* sfc) {
  using namespace rst;
  ModelState ms; m.saveState(ms);
  TerrainState ts; ter.saveState(ts);
  const std::string part = path + ".part";
  FILE* f = fopen(part.c_str(), "wb"); if (!f) return false;
  bool ok = fwrite(MAGIC, 1, 10, f) == 10 && put(f, VERSION);
  ok = ok && put(f, (int32_t)m.NX) && put(f, (int32_t)m.NY) && put(f, (int32_t)m.NZ) && puts_(f, namelistString(p));
  ok = ok && put(f, ms.t) && put(f, ms.dt) && put(f, ms.umove) && put(f, ms.vmove) && put(f, (int64_t)ms.nstep) && put(f, ms.prng);
  ok = ok && putv(f, ms.patches) && putv(f, ms.u) && putv(f, ms.v) && putv(f, ms.w) && putv(f, ms.b) && putv(f, ms.tr) && putv(f, ms.phi);
  const int32_t hs = sfc && sfc->sw ? 1 : 0; ok = ok && put(f, hs);
  if (hs) {
    std::vector<float> sw((size_t)sfc->NXc * sfc->NY); to_host(sw.data(), sfc->sw, sw.size());
    ok = ok && put(f, (int32_t)sfc->NXc) && put(f, (int32_t)sfc->base) && putv(f, sw);
  }
  const int32_t ht = ter.on ? 1 : 0; ok = ok && put(f, ht);
  if (ht) {
    ok = ok && put(f, ts.cs) && put(f, (int32_t)ts.GI0) && put(f, (int32_t)ts.GJ0) && put(f, (int32_t)ts.TW) && put(f, (int32_t)ts.TH);
    ok = ok && putv(f, ts.st) && putv(f, ts.dir) && put(f, ts.cnt) && put(f, (int64_t)ts.np);
    ok = ok && putv(f, ts.px) && putv(f, ts.py) && putv(f, ts.pz) && putv(f, ts.pvx) && putv(f, ts.pvy) && putv(f, ts.pvz);
    ok = ok && putv(f, ts.pvt) && putv(f, ts.psz) && putv(f, ts.pst) && putv(f, ts.pk) && putv(f, ts.bst);
    ok = ok && putv(f, ts.plx) && putv(f, ts.ply) && putv(f, ts.pld) && putv(f, ts.pls);
    ok = ok && putv(f, ts.dust);
  }
  ok = ok && fwrite(END, 1, 6, f) == 6;
  ok = (fclose(f) == 0) && ok;
  std::error_code ec;
  if (!ok) { std::filesystem::remove(part, ec); return false; }
  std::filesystem::rename(part, path, ec);
  return !ec;
}

inline bool readRestart(const std::string& path, RestartFile& r, std::string& err) {
  using namespace rst;
  r = RestartFile(); r.path = path;
  FILE* f = fopen(path.c_str(), "rb"); if (!f) { err = "cannot open " + path; return false; }
  auto fail = [&](const char* why) { fclose(f); err = path + ": " + why; return false; };
  char mg[10]; uint32_t ver = 0;
  if (fread(mg, 1, 10, f) != 10 || memcmp(mg, MAGIC, 10) != 0) return fail("not a VortexLab restart file");
  if (!get(f, ver) || ver != VERSION) return fail("made by a different VortexLab version");
  int32_t a, b, c;
  if (!get(f, a) || !get(f, b) || !get(f, c) || !gets_(f, r.nml)) return fail("damaged (header)");
  r.NX = a; r.NY = b; r.NZ = c;
  int64_t ns = 0;
  ModelState& ms = r.ms;
  if (!get(f, ms.t) || !get(f, ms.dt) || !get(f, ms.umove) || !get(f, ms.vmove) || !get(f, ns) || !get(f, ms.prng)) return fail("damaged (time)");
  ms.nstep = (long)ns;
  if (!getv(f, ms.patches) || !getv(f, ms.u) || !getv(f, ms.v) || !getv(f, ms.w) || !getv(f, ms.b) || !getv(f, ms.tr) || !getv(f, ms.phi)) return fail("damaged (fields)");
  const size_t n = (size_t)a * b * c, nw = (size_t)a * b * (c + 1);
  if (ms.u.size() != n || ms.v.size() != n || ms.w.size() != nw || ms.b.size() != n || ms.tr.size() != n || ms.phi.size() != n) return fail("damaged (field sizes)");
  int32_t hs = 0; if (!get(f, hs)) return fail("damaged (swath)");
  if (hs) {
    int32_t w, bs; if (!get(f, w) || !get(f, bs) || !getv(f, r.swath) || r.swath.size() != (size_t)w * b) return fail("damaged (swath)");
    r.hasSwath = true; r.swNXc = w; r.swBase = bs;
  }
  int32_t ht = 0; if (!get(f, ht)) return fail("damaged (trees)");
  if (ht) {
    TerrainState& ts = r.ts; int32_t g0, g1, tw, th; int64_t np = 0;
    if (!get(f, ts.cs) || !get(f, g0) || !get(f, g1) || !get(f, tw) || !get(f, th)) return fail("damaged (trees)");
    ts.GI0 = g0; ts.GJ0 = g1; ts.TW = tw; ts.TH = th;
    if (!getv(f, ts.st) || !getv(f, ts.dir) || !get(f, ts.cnt) || !get(f, np)) return fail("damaged (trees)");
    ts.np = (long)np;
    if (!getv(f, ts.px) || !getv(f, ts.py) || !getv(f, ts.pz) || !getv(f, ts.pvx) || !getv(f, ts.pvy) || !getv(f, ts.pvz) ||
        !getv(f, ts.pvt) || !getv(f, ts.psz) || !getv(f, ts.pst) || !getv(f, ts.pk)) return fail("damaged (debris)");
    if (!getv(f, ts.bst)) return fail("damaged (buildings)");
    if (!getv(f, ts.plx) || !getv(f, ts.ply) || !getv(f, ts.pld) || !getv(f, ts.pls)) return fail("damaged (power poles)");
    if (!getv(f, ts.dust)) return fail("damaged (dust)");
    if (ts.st.size() != (size_t)tw * th || ts.dir.size() != ts.st.size()) return fail("damaged (tree sizes)");
  }
  char e[6]; if (fread(e, 1, 6, f) != 6 || memcmp(e, END, 6) != 0) return fail("incomplete (the end is missing)");
  fclose(f);
  return true;
}

// copy a saved swath onto a new swath grid (both fixed to the ground; columns may be shifted)
inline void restoreSwath(SurfaceFields& sfc, const RestartFile& r) {
  if (!r.hasSwath || !sfc.sw || r.NY != sfc.NY) return;
  std::vector<float> sw((size_t)sfc.NXc * sfc.NY, 0.f);
  for (int j = 0; j < sfc.NY; j++) for (int c = 0; c < sfc.NXc; c++) {
    const int co = c - sfc.base + r.swBase;   // the same ground column on the saved grid
    if (co >= 0 && co < r.swNXc) sw[(size_t)j * sfc.NXc + c] = r.swath[(size_t)j * r.swNXc + co];
  }
  to_dev(sfc.sw, sw.data(), sw.size());
}
