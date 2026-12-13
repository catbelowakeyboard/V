// ============================================================================
// 3D movie frames: a field rendered as a volume (emission-absorption ray marching)
// over a dark sky and a dark ground with a 250 m grid. Runs on the GPU or the CPU.
//   fog:        the look of the VisIt fog script: blue-gray thin fog, white thick fog
//   vorticity:  red where cyclonic, blue where anticyclonic, glowing where strong
//   ghost:      the vortex (strong vorticity) as a faint white column
// The ground can show a surface field (GroundTex), e.g. the surface wind or a swath.
// ============================================================================
#pragma once
#include "backend.h"
#include "colors.h"
#include <algorithm>
#include <vector>

// A surface field painted on the ground: w x ny cells of size dx, cell column c centered at
// x = (c + 0.5 - shift) * dx in the domain's frame (shift != 0 for a swath kept over the ground)
struct GroundTex {
  const float* f = nullptr; int w = 0, ny = 0; double shift = 0;
  int cmap = 0; float zmax = 1, zsign = 1;   // cmap 0: wind speed, 1: vorticity
};

enum { R3_FOG = 0, R3_VORT = 1, R3_GHOST = 2 };

struct FogRenderer {
#if VL_GPU
  static constexpr int W = 1920, H = 1080;
#else
  static constexpr int W = 640, H = 360;   // smaller frames keep CPU runs quick
#endif
  unsigned char* img = nullptr;            // W*H*3 RGB on the device
  std::vector<unsigned char> host;

  void init() { img = dalloc<unsigned char>((size_t)W * H * 3); host.resize((size_t)W * H * 3); }
  void release() { dfree(img); }

  // fog: NZ levels of NY*NX cell-centered values (0..1), or with vort the vertical vorticity (1/s), full
  // color at |zeta| = zmax, cyclonic where zeta * zsign > 0. (sx, sy): how far the domain has moved over
  // the ground, so the ground grid scrolls when it follows the storm. Returns W*H*3 RGB bytes, top row first.
  unsigned char* render(const real* fog, int NX, int NY, int NZ, double dx, double dz, double sx = 0, double sy = 0,
                              int mode = R3_FOG, float zmax = 1, float zsign = 1, const GroundTex& gt = GroundTex()) {
    const bool vort = mode != R3_FOG;
    const double Lx = NX * dx, Ly = NY * dx, Hz = NZ * dz;
    // camera: same direction and focus as the VisIt script, framed to fit the domain
    double vn[3] = { -0.55, -0.75, 0.36 };
    const double vl = sqrt(vn[0] * vn[0] + vn[1] * vn[1] + vn[2] * vn[2]); for (double& c : vn) c /= vl;
    // the fog stays low, so the camera aims low and close; vorticity fills the whole depth: aim at mid-height, farther back
    const double foc[3] = { Lx / 2, Ly / 2, vort ? 0.45 * Hz : std::min(Hz, 2000.0) * 0.3 };
    const double th = tan(0.5 * 30 * VL_PI / 180);   // 30 degree vertical field of view
    const double dist = 0.5 * sqrt(Lx * Lx + Ly * Ly + Hz * Hz) / th * (vort ? 0.95 : 0.62);
    const double fw[3] = { -vn[0], -vn[1], -vn[2] };
    double rt[3] = { fw[1], -fw[0], 0 };   // fw x (0,0,1)
    const double rl = sqrt(rt[0] * rt[0] + rt[1] * rt[1]); rt[0] /= rl; rt[1] /= rl;
    const double up[3] = { rt[1] * fw[2] - rt[2] * fw[1], rt[2] * fw[0] - rt[0] * fw[2], rt[0] * fw[1] - rt[1] * fw[0] };

    const float ox = (float)(foc[0] + vn[0] * dist), oy = (float)(foc[1] + vn[1] * dist), oz = (float)(foc[2] + vn[2] * dist);
    const float fx = (float)fw[0], fy = (float)fw[1], fz = (float)fw[2];
    const float rx = (float)rt[0], ry = (float)rt[1], ux = (float)up[0], uy = (float)up[1], uz = (float)up[2];
    const float lx = (float)Lx, ly = (float)Ly, lz = (float)Hz, idx = (float)(1 / dx), idz = (float)(1 / dz);
    const float ds = (float)(0.5 * std::min(dx, dz)), thf = (float)th, asp = (float)W / H;
    const float far_ = (float)(4 * dist), gsx = (float)fmod(sx, 250.0), gsy = (float)fmod(sy, 250.0);
    const int W_ = W, H_ = H; const long nh = (long)NX * NY; const bool vo = vort, ghost = mode == R3_GHOST; const float izm = 1 / zmax;
    const float* GF = gt.f; const int gw = gt.w, gny = gt.ny, gcm = gt.cmap; const float gsh = (float)gt.shift, gzm = gt.zmax, gzs = gt.zsign, gidx = (float)(1 / dx);
    unsigned char* out = img;

    pfor((long)W * H, LAMBDA(long q) {
      const int px = (int)(q % W_), py = (int)(q / W_);
      const float u = (2 * (px + 0.5f) / W_ - 1) * thf * asp, v = (1 - 2 * (py + 0.5f) / H_) * thf;
      float dxr = fx + u * rx + v * ux, dyr = fy + u * ry + v * uy, dzr = fz + v * uz;
      const float il = 1 / sqrtf(dxr * dxr + dyr * dyr + dzr * dzr); dxr *= il; dyr *= il; dzr *= il;

      // background: sky gradient, or the ground plane (z = 0) with a faint 250 m grid
      const float g = (py + 0.5f) / H_;
      float br = 32 + (8 - 32) * g, bg = 38 + (9 - 38) * g, bb = 52 + (12 - 52) * g;
      if (dzr < 0) {
        const float tg = -oz / dzr;
        const float gx = ox + tg * dxr + gsx + 250000.f, gy = oy + tg * dyr + gsy + 250000.f;   // offset keeps fmodf positive
        const float mx = fmodf(fabsf(gx), 250.f), my = fmodf(fabsf(gy), 250.f);
        const float line = (mx < 4 || mx > 246 || my < 4 || my > 246) ? 1.f : 0.f;
        const float fade = expf(-tg / far_);
        float gr = 24 + 14 * line, gg = 27 + 16 * line, gb = 32 + 20 * line;
        if (GF) {   // the surface field on the ground (bilinear, cell-centered)
          float ci = (ox + tg * dxr) * gidx + gsh - 0.5f, cj = (oy + tg * dyr) * gidx - 0.5f;
          if (ci > -0.5f && ci < gw - 0.5f && cj > -0.5f && cj < gny - 0.5f) {
            ci = fminf(fmaxf(ci, 0.f), (float)(gw - 1)); cj = fminf(fmaxf(cj, 0.f), (float)(gny - 1));
            const int i0 = (int)ci, j0 = (int)cj, i1 = i0 + 1 < gw ? i0 + 1 : i0, j1 = j0 + 1 < gny ? j0 + 1 : j0;
            const float a = ci - i0, b = cj - j0;
            const float f0 = GF[(long)j0 * gw + i0] + a * (GF[(long)j0 * gw + i1] - GF[(long)j0 * gw + i0]);
            const float f1 = GF[(long)j1 * gw + i0] + a * (GF[(long)j1 * gw + i1] - GF[(long)j1 * gw + i0]);
            float cr_, cg_, cb_, ca;
            if (gcm == 0) windColor(f0 + b * (f1 - f0), cr_, cg_, cb_, ca); else vortColor(f0 + b * (f1 - f0), gzm, gzs, cr_, cg_, cb_, ca);
            ca *= 0.92f / 255;
            gr += ca * (cr_ - gr) + 6 * line; gg += ca * (cg_ - gg) + 6 * line; gb += ca * (cb_ - gb) + 6 * line;
          }
        }
        br = br + fade * (gr - br); bg = bg + fade * (gg - bg); bb = bb + fade * (gb - bb);
      }

      // ray through the domain box [0,lx] x [0,ly] x [0,lz]
      float t0 = 0, t1 = 1e30f;
      const float o3[3] = { ox, oy, oz }, d3[3] = { dxr, dyr, dzr }, hi3[3] = { lx, ly, lz };
      for (int a = 0; a < 3; a++) {
        if (fabsf(d3[a]) < 1e-12f) { if (o3[a] < 0 || o3[a] > hi3[a]) t1 = -1; continue; }
        float ta = (0 - o3[a]) / d3[a], tb = (hi3[a] - o3[a]) / d3[a]; if (ta > tb) { const float s = ta; ta = tb; tb = s; }
        t0 = fmaxf(t0, ta); t1 = fminf(t1, tb);
      }
      float T = 1, cr = 0, cg = 0, cb = 0;
      if (t1 > t0) {
        uint32_t h = (uint32_t)px * 1973u + (uint32_t)py * 9277u + 26699u;   // per-pixel offset hides banding
        h = (h ^ (h >> 13)) * 0x5bd1e995u; h ^= h >> 15;
        for (float t = t0 + ds * (h & 1023) / 1024.f; t < t1 && T > 0.01f; t += ds) {
          const float x = ox + t * dxr, y = oy + t * dyr, z = oz + t * dzr;
          // trilinear sample of the cell-centered fog
          float gi = x * idx - 0.5f, gj = y * idx - 0.5f, gk = z * idz - 0.5f;
          gi = fminf(fmaxf(gi, 0.f), (float)(NX - 1)); gj = fminf(fmaxf(gj, 0.f), (float)(NY - 1)); gk = fminf(fmaxf(gk, 0.f), (float)(NZ - 1));
          const int i0 = (int)gi, j0 = (int)gj, k0 = (int)gk;
          const int i1 = i0 + 1 < NX ? i0 + 1 : i0, j1 = j0 + 1 < NY ? j0 + 1 : j0, k1 = k0 + 1 < NZ ? k0 + 1 : k0;
          const float a = gi - i0, b = gj - j0, c = gk - k0;
          const real* L0 = fog + k0 * nh; const real* L1 = fog + k1 * nh;
          const float f00 = L0[(long)j0 * NX + i0] + a * (L0[(long)j0 * NX + i1] - L0[(long)j0 * NX + i0]);
          const float f01 = L0[(long)j1 * NX + i0] + a * (L0[(long)j1 * NX + i1] - L0[(long)j1 * NX + i0]);
          const float f10 = L1[(long)j0 * NX + i0] + a * (L1[(long)j0 * NX + i1] - L1[(long)j0 * NX + i0]);
          const float f11 = L1[(long)j1 * NX + i0] + a * (L1[(long)j1 * NX + i1] - L1[(long)j1 * NX + i0]);
          float f = (f00 + b * (f01 - f00)) + c * ((f10 + b * (f11 - f10)) - (f00 + b * (f01 - f00)));
          if (vo) {   // vorticity: invisible below 15% of zmax, then denser and brighter
            const float s = fabsf(f) * izm;
            if (s < 0.15f) continue;
            const float dens = fminf((s - 0.15f) / 0.6f, 1.f);
            if (ghost) {   // a faint white column, so the ground stays readable
              const float alpha = 1 - expf(-dens * ds / 220.f);
              cr += T * alpha * 235; cg += T * alpha * 238; cb += T * alpha * 245; T *= 1 - alpha;
              continue;
            }
            const float alpha = 1 - expf(-dens * ds / 50.f);
            const bool cyc = f * zsign > 0;
            const float r_ = cyc ? 150 + 105 * dens : 35 + 120 * dens, g_ = cyc ? 30 + 150 * dens * dens : 70 + 140 * dens * dens,
                        b_ = cyc ? 30 + 130 * dens * dens : 170 + 85 * dens;
            cr += T * alpha * r_; cg += T * alpha * g_; cb += T * alpha * b_;
            T *= 1 - alpha;
            continue;
          }
          f = fminf(fmaxf(f, 0.f), 1.f);
          if (f < 0.01f) continue;   // clear air is invisible
          // lifted fog is thin (0.03-0.15 in a funnel), so density saturates early to keep it visible
          const float dens = fminf((f - 0.01f) / 0.25f, 1.f);
          const float alpha = 1 - expf(-dens * ds / 40.f);   // thick fog: ~63% opaque per 40 m
          // color ramp: blue-gray where thin, white where thick; a little brighter higher up
          float r_, g_, b_;
          if (dens < 0.35f) { const float s = dens / 0.35f; r_ = 90 + 80 * s; g_ = 100 + 78 * s; b_ = 120 + 70 * s; }
          else { const float s = (dens - 0.35f) / 0.65f; r_ = 170 + 80 * s; g_ = 178 + 72 * s; b_ = 190 + 62 * s; }
          const float lit = 0.8f + 0.2f * fminf(z / 600.f, 1.f);
          cr += T * alpha * r_ * lit; cg += T * alpha * g_ * lit; cb += T * alpha * b_ * lit;
          T *= 1 - alpha;
        }
      }
      const long o = q * 3;
      out[o] = (unsigned char)fminf(cr + T * br, 255.f);
      out[o + 1] = (unsigned char)fminf(cg + T * bg, 255.f);
      out[o + 2] = (unsigned char)fminf(cb + T * bb, 255.f);
    });
    to_host(host.data(), img, host.size());
    return host.data();
  }
};
