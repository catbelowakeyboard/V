// ============================================================================
// Surface fields for the 3D ground movies, and the labels drawn on movie frames.
//   SurfaceFields: the wind speed and vertical vorticity at the lowest model level,
//   and the max wind swath. The swath is kept on a grid fixed to the ground, so with
//   follow_domain it holds the whole track.
// Colors (colors.h): wind on the Idealized viewer's storm-scale wind table
// (WeatherFront's 850 mb wind table, 0-100 kt); vorticity red cyclonic, blue anticyclonic.
// ============================================================================
#pragma once
#include "backend.h"
#include "colors.h"
#include "font.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

// ---------------------------------------------------------- host drawing ----
namespace draw {
inline void fill(unsigned char* img, int W, int H, int x0, int y0, int x1, int y1, int r, int g, int b) {
  for (int y = std::max(y0, 0); y < std::min(y1, H); y++)
    for (int x = std::max(x0, 0); x < std::min(x1, W); x++) { unsigned char* o = img + ((long)y * W + x) * 3; o[0] = r; o[1] = g; o[2] = b; }
}
inline void frame(unsigned char* img, int W, int H, int x0, int y0, int x1, int y1, int r, int g, int b) {   // 1 px outline outside the box
  fill(img, W, H, x0 - 1, y0 - 1, x1 + 1, y0, r, g, b); fill(img, W, H, x0 - 1, y1, x1 + 1, y1 + 1, r, g, b);
  fill(img, W, H, x0 - 1, y0, x0, y1, r, g, b); fill(img, W, H, x1, y0, x1 + 1, y1, r, g, b);
}
inline int width(const std::string& s, const BitmapFont& f) { return (int)s.size() * f.w; }
// text with its top-left corner at (x, y), blended over the image
inline void text(unsigned char* img, int W, int H, int x, int y, const std::string& s, const BitmapFont& f, int r, int g, int b) {
  for (size_t n = 0; n < s.size(); n++) {
    int c = (unsigned char)s[n]; if (c < 32 || c > 126) c = '?';
    const char* gl = f.glyphs[c - 32];
    for (int yy = 0; yy < f.h; yy++) for (int xx = 0; xx < f.w; xx++) {
      const char h = gl[yy * f.w + xx]; const int a = h <= '9' ? h - '0' : h - 'a' + 10;
      const int px = x + (int)n * f.w + xx, py = y + yy;
      if (!a || px < 0 || py < 0 || px >= W || py >= H) continue;
      unsigned char* o = img + ((long)py * W + px) * 3;
      o[0] = (unsigned char)(o[0] + (r - o[0]) * a / 15); o[1] = (unsigned char)(o[1] + (g - o[1]) * a / 15); o[2] = (unsigned char)(o[2] + (b - o[2]) * a / 15);
    }
  }
}
inline std::string clock(double t) { char b[32]; const int s = (int)(t + 0.5); snprintf(b, sizeof b, "%d:%02d", s / 60, s % 60); return b; }
}  // namespace draw

// a horizontal colorbar in [cx0, cx1) x [cy0, cy1) with tick labels below (host RGB, W x H)
inline void colorbar(unsigned char* im, int W, int H, int cx0, int cx1, int cy0, int cy1, bool vort, float zmax, float zsign) {
  const BitmapFont& S = fontSmall();
  const float lo = vort ? -zmax : 0.f, hi = vort ? zmax : 51.44f;
  for (int x = cx0; x < cx1; x++) {
    const float v = lo + (hi - lo) * (x - cx0 + 0.5f) / (cx1 - cx0);
    float r, g, b, a;
    if (vort) vortColor(v * zsign, zmax, zsign, r, g, b, a); else windColor(v, r, g, b, a);
    a /= 255.f;
    draw::fill(im, W, H, x, cy0, x + 1, cy1, (int)(22 + a * (r - 22)), (int)(25 + a * (g - 25)), (int)(31 + a * (b - 31)));
  }
  draw::frame(im, W, H, cx0, cy0, cx1, cy1, 70, 76, 88);
  char lab[32];
  for (int k = 0; k <= (vort ? 4 : 5); k++) {
    const float v = vort ? lo + (hi - lo) * k / 4 : 10.f * k;
    const int x = cx0 + (int)((v - lo) / (hi - lo) * (cx1 - cx0));
    if (vort) snprintf(lab, sizeof lab, "%g", fabs(v) < 1e-9 ? 0.0 : (double)v); else snprintf(lab, sizeof lab, "%d", (int)v);
    draw::fill(im, W, H, x, cy1, x + 1, cy1 + 5, 150, 156, 166);
    draw::text(im, W, H, x - draw::width(lab, S) / 2, cy1 + 7, lab, S, 190, 195, 204);
  }
  draw::text(im, W, H, cx1 + 20, cy0, vort ? "1/s" : "m/s", S, 190, 195, 204);
  if (vort) {
    draw::text(im, W, H, cx0 - 20 - draw::width("anticyclonic", S), cy0, "anticyclonic", S, 120, 160, 235);
    draw::text(im, W, H, cx1 + 80, cy0, "cyclonic", S, 235, 110, 100);
  }
}

// title and time on a 3D movie frame (host RGB, W x H)
inline void labelFrame(unsigned char* img, int W, int H, const std::string& title, const std::string& sub, double t) {
  const BitmapFont& f = W >= 1280 ? fontLarge() : fontSmall(); const BitmapFont& s = fontSmall();
  const int m = W / 48;
  draw::text(img, W, H, m, m, title, f, 235, 238, 242);
  if (!sub.empty()) draw::text(img, W, H, m, m + f.h + 4, sub, s, 150, 156, 166);
  const std::string tt = "t = " + draw::clock(t);
  draw::text(img, W, H, W - m - draw::width(tt, f), m, tt, f, 235, 238, 242);
}

// ---------------------------------------------------------- the fields ----
struct SurfaceFields {
  int NX = 0, NY = 0, NXc = 0, base = 0;   // NXc: swath width over the ground; base: its column of grid x = 0 at shift 0
  double dx = 0, umove = 0;
  float *cw = nullptr, *cz = nullptr, *sw = nullptr;   // device: wind speed and vorticity now; max wind swath

  // tEnd: run length (s), for the width of the swath grid when the domain follows the storm
  void init(int nx, int ny, double dx_, double umove_, double tEnd) {
    NX = nx; NY = ny; dx = dx_; umove = umove_;
    const int travel = (int)ceil(fabs(umove) * tEnd / dx) + 1;
    NXc = umove != 0 ? NX + travel : NX; base = umove < 0 ? travel - 1 : 0;
    const long nh = (long)NX * NY, nc = (long)NXc * NY;
    cw = dalloc<float>(nh); cz = dalloc<float>(nh); sw = dalloc<float>(nc);
    std::vector<float> zero(nc, 0.f); to_dev(sw, zero.data(), nc);
  }
  void release() { if (!cw) return; dfree(cw); dfree(cz); dfree(sw); cw = nullptr; }

  // the ground-grid column of grid column 0 at time t
  int shiftAt(double t) const { return base + (int)lround(umove * t / dx); }

  // after every step: the surface fields now, and the swath (grid columns shifted onto the ground grid)
  void update(const real* U, const real* V, double t) {
    const int NX_ = NX, NY_ = NY, NXc_ = NXc; const long nh = (long)NX * NY;
    const int shift = shiftAt(t);
    const float um = (float)umove, idx1 = (float)(1 / dx);
    float *CW = cw, *CZ = cz, *SW = sw;
    pfor(nh, LAMBDA(long q) {
      const int i = (int)(q % NX_), j = (int)(q / NX_);
      const int ip = i + 1 < NX_ ? i + 1 : 0, jp = j + 1 < NY_ ? j + 1 : 0;
      const float uc = 0.5f * (float)(U[q] + U[(long)j * NX_ + ip]) + um, vc = 0.5f * (float)(V[q] + V[(long)jp * NX_ + i]);   // ground-relative
      auto corner = [&](int a, int b_) {   // vorticity at the corner at the lower left of cell (a, b_)
        const int am = a > 0 ? a - 1 : NX_ - 1, bm = b_ > 0 ? b_ - 1 : NY_ - 1;
        return (float)(V[(long)b_ * NX_ + a] - V[(long)b_ * NX_ + am] - U[(long)b_ * NX_ + a] + U[(long)bm * NX_ + a]) * idx1;
      };
      const float s = sqrtf(uc * uc + vc * vc);
      CW[q] = s; CZ[q] = 0.25f * (corner(i, j) + corner(ip, j) + corner(i, jp) + corner(ip, jp));
      const int ig = i + shift;
      if (ig >= 0 && ig < NXc_) { const long c = (long)j * NXc_ + ig; if (s > SW[c]) SW[c] = s; }
    });
  }
};
