// ============================================================================
// Streaming NetCDF writer, "64-bit offset" format (CDF-2), so files can grow
// past 2 GB. Time is the unlimited record dimension: each output frame is
// appended as one record and the record count in the header is updated right
// away, so the file is readable even if the run is stopped early.
// Variables: time(time), x(x), y(y), z(z), and 3D fields (time, z, y, x).
// ============================================================================
#pragma once
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>

#if defined(_MSC_VER)
#define vl_fseek _fseeki64
#else
#define vl_fseek fseeko
#endif

class NcWriter {
public:
  struct Att { std::string name; bool isText; std::string text; double num; };
  struct Var3 { std::string name; std::vector<Att> atts; };

  bool open(const std::string& path, int nx, int ny, int nz,
            const std::vector<float>& x, const std::vector<float>& y, const std::vector<float>& z,
            const std::vector<Att>& gatts, const std::vector<Var3>& vars) {
    f_ = fopen(path.c_str(), "wb"); if (!f_) return false;
    nx_ = nx; ny_ = ny; nz_ = nz; nvar_ = (int)vars.size(); numrecs_ = 0;
    const uint64_t field = (uint64_t)nx * ny * nz * 4;
    // header is built twice: once to measure it, then with the real offsets
    std::vector<uint8_t> h = header(gatts, vars, 0);
    const uint64_t hsize = h.size();
    const uint64_t xb = hsize, yb = xb + pad4(nx * 4), zb = yb + pad4(ny * 4), recStart = zb + pad4(nz * 4);
    h = header(gatts, vars, 1, xb, yb, zb, recStart, field);
    if (h.size() != hsize) return false;
    fwrite(h.data(), 1, h.size(), f_);
    writeFloats(x.data(), nx); padTo4(nx * 4);
    writeFloats(y.data(), ny); padTo4(ny * 4);
    writeFloats(z.data(), nz); padTo4(nz * 4);
    return true;
  }
  // one record: the time value, then each field in the order given to open()
  void beginRecord(double t) { uint8_t b[8]; be64(b, t); fwrite(b, 1, 8, f_); }
  void writeField(const float* data) { writeFloats(data, (long)nx_ * ny_ * nz_); }
  void endRecord() {
    numrecs_++;
    fflush(f_);
    long long end = ftello_();
    vl_fseek(f_, 4, SEEK_SET); uint8_t b[4]; be32(b, (uint32_t)numrecs_); fwrite(b, 1, 4, f_);
    vl_fseek(f_, end, SEEK_SET); fflush(f_);
  }
  void close() { if (f_) fclose(f_); f_ = nullptr; }
  int records() const { return numrecs_; }
  ~NcWriter() { close(); }

private:
  FILE* f_ = nullptr; int nx_ = 0, ny_ = 0, nz_ = 0, nvar_ = 0, numrecs_ = 0;
  std::vector<uint8_t> swap_;

  long long ftello_() {
#if defined(_MSC_VER)
    return _ftelli64(f_);
#else
    return ftello(f_);
#endif
  }
  static uint64_t pad4(uint64_t n) { return (n + 3) & ~(uint64_t)3; }
  static void be32(uint8_t* b, uint32_t v) { b[0] = v >> 24; b[1] = v >> 16; b[2] = v >> 8; b[3] = v; }
  static void be64(uint8_t* b, double d) { uint64_t v; memcpy(&v, &d, 8); for (int i = 0; i < 8; i++) b[i] = (uint8_t)(v >> (56 - 8 * i)); }
  void padTo4(uint64_t n) { static const uint8_t z[4] = { 0, 0, 0, 0 }; fwrite(z, 1, pad4(n) - n, f_); }
  void writeFloats(const float* d, long n) {
    const long chunk = 1 << 20;
    swap_.resize((size_t)std::min(n, chunk) * 4);
    for (long o = 0; o < n; o += chunk) {
      const long m = std::min(chunk, n - o);
      for (long i = 0; i < m; i++) { uint32_t v; memcpy(&v, d + o + i, 4); be32(&swap_[i * 4], v); }
      fwrite(swap_.data(), 1, m * 4, f_);
    }
  }

  // ---- header encoding ----
  struct Buf {
    std::vector<uint8_t> b;
    void u32(uint32_t v) { uint8_t t[4]; be32(t, v); b.insert(b.end(), t, t + 4); }
    void u64(uint64_t v) { for (int i = 0; i < 8; i++) b.push_back((uint8_t)(v >> (56 - 8 * i))); }
    void name(const std::string& s) { u32((uint32_t)s.size()); b.insert(b.end(), s.begin(), s.end()); while (b.size() % 4) b.push_back(0); }
    void att(const Att& a) {
      name(a.name);
      if (a.isText) { u32(2); u32((uint32_t)a.text.size()); b.insert(b.end(), a.text.begin(), a.text.end()); while (b.size() % 4) b.push_back(0); }
      else { u32(6); u32(1); uint8_t t[8]; be64(t, a.num); b.insert(b.end(), t, t + 8); }
    }
    void atts(const std::vector<Att>& v) { if (v.empty()) { u32(0); u32(0); return; } u32(0x0C); u32((uint32_t)v.size()); for (auto& a : v) att(a); }
  };
  std::vector<uint8_t> header(const std::vector<Att>& gatts, const std::vector<Var3>& vars, int real,
                              uint64_t xb = 0, uint64_t yb = 0, uint64_t zb = 0, uint64_t rec = 0, uint64_t field = 0) {
    Buf h;
    h.b = { 'C', 'D', 'F', 2 };
    h.u32((uint32_t)numrecs_);
    // dimensions: 0 time (unlimited), 1 z, 2 y, 3 x
    h.u32(0x0A); h.u32(4);
    h.name("time"); h.u32(0); h.name("z"); h.u32(nz_); h.name("y"); h.u32(ny_); h.name("x"); h.u32(nx_);
    h.atts(gatts);
    h.u32(0x0B); h.u32(4 + (uint32_t)vars.size());
    auto T = [](const char* n, const char* v) { return Att{ n, true, v, 0 }; };
    // coordinate variables (fixed size)
    struct C { const char* n; int dim; int len; uint64_t begin; std::vector<Att> a; };
    std::vector<C> cs = {
      { "x", 3, nx_, xb, { T("units", "m"), T("long_name", "x distance"), T("axis", "X") } },
      { "y", 2, ny_, yb, { T("units", "m"), T("long_name", "y distance"), T("axis", "Y") } },
      { "z", 1, nz_, zb, { T("units", "m"), T("long_name", "height"), T("axis", "Z"), T("positive", "up") } },
    };
    for (auto& c : cs) { h.name(c.n); h.u32(1); h.u32(c.dim); h.atts(c.a); h.u32(5); h.u32((uint32_t)pad4(c.len * 4)); h.u64(real ? c.begin : 0); }
    // time (record)
    h.name("time"); h.u32(1); h.u32(0);
    h.atts({ T("units", "seconds since 2000-01-01 00:00:00"), T("long_name", "time since start of simulation"), T("standard_name", "time"), T("axis", "T"), T("calendar", "standard") });
    h.u32(6); h.u32(8); h.u64(real ? rec : 0);
    // 3D record fields
    uint64_t off = rec + 8;
    for (auto& v : vars) {
      h.name(v.name); h.u32(4); h.u32(0); h.u32(1); h.u32(2); h.u32(3);
      h.atts(v.atts); h.u32(5);
      h.u32(field > 0xFFFFFFF0ull ? 0xFFFFFFFFu : (uint32_t)field);
      h.u64(real ? off : 0); off += field;
    }
    return h.b;
  }
};
