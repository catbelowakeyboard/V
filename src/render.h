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
#include "land.h"
#include <algorithm>
#include <vector>

// A surface field painted on the ground: w x ny cells of size dx, cell column c centered at
// x = (c + 0.5 - shift) * dx in the domain's frame (shift != 0 for a swath kept over the ground)
struct GroundTex {
  const float* f = nullptr; int w = 0, ny = 0; double shift = 0;
  int cmap = 0; float zmax = 1, zsign = 1;   // cmap 0: wind speed, 1: vorticity
};

enum { R3_FOG = 0, R3_VORT = 1, R3_GHOST = 2 };

// optional camera: look at (x, y, z) in the grid's frame (m), from zoom x the default distance
struct Camera { double x = 0, y = 0, z = 0, zoom = 1; };

// the camera, for drawing lines and specks over a rendered frame (domain-frame coordinates)
struct Proj { float ox, oy, oz, fx, fy, fz, rx, ry, ux, uy, uz, thf, asp, pang; int W, H; };
HD inline bool project(const Proj& P, float x, float y, float z, float& px, float& py, float& dist) {
  const float rx = x - P.ox, ry = y - P.oy, rz = z - P.oz, dep = rx * P.fx + ry * P.fy + rz * P.fz;
  if (dep < 1) return false;
  px = ((rx * P.rx + ry * P.ry) / (dep * P.thf * P.asp) + 1) * 0.5f * P.W; py = (1 - (rx * P.ux + ry * P.uy + rz * P.uz) / (dep * P.thf)) * 0.5f * P.H;
  dist = sqrtf(rx * rx + ry * ry + rz * rz); return true;
}
// a thin 3D line w meters wide (fainter than a pixel: at least minA), hanging sag meters in the middle, over
// the frame wherever nothing nearer hides it
HD inline void drawLine(unsigned char* out, const float* DEP, const Proj& P, float ax, float ay, float az, float bx, float by, float bz,
                        float sag, float w, float minA, float cr, float cg, float cb) {
  const int nseg = sag > 0 ? 8 : 1;
  for (int sgi = 0; sgi < nseg; sgi++) {
    const float s0 = (float)sgi / nseg, s1 = (float)(sgi + 1) / nseg;
    float X0, Y0, D0, X1, Y1, D1;
    if (!project(P, ax + s0 * (bx - ax), ay + s0 * (by - ay), az + s0 * (bz - az) - 4 * sag * s0 * (1 - s0), X0, Y0, D0)) continue;
    if (!project(P, ax + s1 * (bx - ax), ay + s1 * (by - ay), az + s1 * (bz - az) - 4 * sag * s1 * (1 - s1), X1, Y1, D1)) continue;
    if ((X0 < 0 && X1 < 0) || (Y0 < 0 && Y1 < 0) || (X0 >= P.W && X1 >= P.W) || (Y0 >= P.H && Y1 >= P.H)) continue;
    const int n = (int)fminf(fmaxf(fabsf(X1 - X0), fabsf(Y1 - Y0)), 3000.f) + 1;
    for (int k = 0; k <= n; k++) {
      const float f = (float)k / n, X = X0 + f * (X1 - X0), Y = Y0 + f * (Y1 - Y0), D = D0 + f * (D1 - D0);
      if (X < 0 || Y < 0 || X >= P.W || Y >= P.H) continue;
      const float wp = w / (D * P.pang);   // width in pixels
      if (wp < 1.5f) {   // thinner than a pixel or so: one pixel, faint
        const long q = (long)Y * P.W + (long)X;
        if (D > DEP[q] * 1.002f + 0.5f) continue;
        const float a = fminf(1.f, fmaxf(wp, minA));
        unsigned char* o = out + q * 3;
        o[0] = (unsigned char)(o[0] + a * (cr - o[0])); o[1] = (unsigned char)(o[1] + a * (cg - o[1])); o[2] = (unsigned char)(o[2] + a * (cb - o[2]));
        continue;
      }
      // wider: a solid round brush, lit on one side
      const int R = (int)fminf(0.5f * wp, 40.f); const float r2 = 0.25f * wp * wp;
      for (int b = -R; b <= R; b++) for (int a2 = -R; a2 <= R; a2++) {
        if (a2 * a2 + b * b > r2) continue;
        const int XX = (int)X + a2, YY = (int)Y + b; if (XX < 0 || YY < 0 || XX >= P.W || YY >= P.H) continue;
        const long q = (long)YY * P.W + XX;
        if (D > DEP[q] * 1.002f + 0.5f) continue;
        const float sh = 1.15f - 0.45f * (a2 + R) / (2.f * R + 1);
        unsigned char* o = out + q * 3; o[0] = (unsigned char)fminf(cr * sh, 255.f); o[1] = (unsigned char)fminf(cg * sh, 255.f); o[2] = (unsigned char)fminf(cb * sh, 255.f);
      }
    }
  }
}
// power pole k (domain frame): base, top, and the two ends of its crossarm, leaning as it is now
HD inline void poleGeom(const TerrainView& T, long k, float fsx, float fsy, float& bx, float& by, float& tx, float& ty, float& tz,
                        float& lx, float& ly, float& lz, float& rx, float& ry, float& rz) {
  const uint32_t h = thash((uint32_t)k, 5u, T.seed);
  auto ang = [&](int st) { return st == 0 ? 0.035f * hf(h) : (st == 1 ? 0.25f + 0.35f * hf(h * 3u + 1u) : 1.5f); };
  const int st = T.pls[k], pr = T.plp[k]; const float tau = T.tnow - T.plt[k];
  float a = ang(st);
  if (tau >= 0 && tau < 1.5f) { const float f = (tau / 1.5f) * (tau / 1.5f); a = ang(pr) + (a - ang(pr)) * f; }
  const float d = st == 0 ? 6.2831853f * hf(h * 7u + 2u) : T.pld[k], H = 10.5f;
  bx = T.plx[k] - fsx; by = T.ply[k] - fsy;
  const float ex = sinf(a) * cosf(d), ey = sinf(a) * sinf(d), ez = cosf(a);
  tx = bx + H * ex; ty = by + H * ey; tz = H * ez;
  const float cx = bx + 0.9f * H * ex, cy = by + 0.9f * H * ey, cz = 0.9f * H * ez, la = T.pla[k];
  const float ax = -sinf(la), ay = cosf(la);   // the crossarm: across the road
  lx = cx - 1.2f * ax; ly = cy - 1.2f * ay; lz = cz; rx = cx + 1.2f * ax; ry = cy + 1.2f * ay; rz = cz;
}

// a power flash's brightness tau seconds after the lines were hit (0: dark): a few random bursts that fade out
HD inline float flashLevel(const TerrainView& T, float tau, uint32_t id) {
  if (tau < 0 || tau >= T.fdur) return 0.f;
  const int n = (int)floorf(tau / T.fstep);
  const float r = hf(thash(id, (uint32_t)n, T.seed ^ 0xf1a5u)), env = sqrtf(1 - tau / T.fdur);
  return n == 0 ? 1.f : (r > 0.45f ? env * (0.55f + 0.45f * hf(thash(id, (uint32_t)n, 77u))) : 0.08f * env);
}

struct FogRenderer {
#if VL_GPU || defined(VL_HIRES)
  static constexpr int W = 1920, H = 1080;
#else
  static constexpr int W = 640, H = 360;   // smaller frames keep CPU runs quick
#endif
  unsigned char* img = nullptr;            // W*H*3 RGB on the device
  float* depth = nullptr;
  float* surf = nullptr;                   // per pixel: the surface color and distance (between the two passes)
  const real* dust = nullptr;              // the dust cloud on the same grid (extinction per km), drawn see-through gray-brown
  const float* zlut = nullptr;             // height -> fractional level index (stretched levels); null: even levels                  // per pixel: how far the view reaches (opaque surface or thick fog), for the debris
  std::vector<unsigned char> host;

  static constexpr int MAXFL = 48;          // power flashes drawn at once
  float* fl = nullptr; unsigned* fn = nullptr;
  void init() {
    img = dalloc<unsigned char>((size_t)W * H * 3); depth = dalloc<float>((size_t)W * H); surf = dalloc<float>((size_t)W * H * 4); host.resize((size_t)W * H * 3);
    fl = dalloc<float>(4 * MAXFL); fn = dalloc<unsigned>(1);
  }
  void release() { dfree(img); dfree(depth); dfree(surf); }

  // fog: NZ levels of NY*NX cell-centered values (0..1), or with vort the vertical vorticity (1/s), full
  // color at |zeta| = zmax, cyclonic where zeta * zsign > 0. (sx, sy): how far the domain has moved over
  // the ground, so the ground grid scrolls when it follows the storm. Returns W*H*3 RGB bytes, top row first.
  unsigned char* render(const real* fog, int NX, int NY, int NZ, double dx, double dz, double sx = 0, double sy = 0,
                              int mode = R3_FOG, float zmax = 1, float zsign = 1, const GroundTex& gt = GroundTex(),
                              const TerrainView* tv = nullptr, const Camera* cam = nullptr) {
    const bool vort = mode != R3_FOG;
    const double Lx = NX * dx, Ly = NY * dx, Hz = NZ * dz;
    // camera: same direction and focus as the VisIt script, framed to fit the domain
    double vn[3] = { -0.55, -0.75, 0.36 };
    const double vl = sqrt(vn[0] * vn[0] + vn[1] * vn[1] + vn[2] * vn[2]); for (double& c : vn) c /= vl;
    // the fog stays low, so the camera aims low and close; vorticity fills the whole depth: aim at mid-height, farther back
    double foc[3] = { Lx / 2, Ly / 2, vort ? 0.45 * Hz : std::min(Hz, 2000.0) * 0.3 };
    if (cam) { foc[0] = cam->x; foc[1] = cam->y; foc[2] = cam->z; }
    const double th = tan(0.5 * 30 * VL_PI / 180);   // 30 degree vertical field of view
    const double dist = 0.5 * sqrt(Lx * Lx + Ly * Ly + Hz * Hz) / th * (cam ? cam->zoom : (vort ? 0.95 : 0.62));
    const double fw[3] = { -vn[0], -vn[1], -vn[2] };
    double rt[3] = { fw[1], -fw[0], 0 };   // fw x (0,0,1)
    const double rl = sqrt(rt[0] * rt[0] + rt[1] * rt[1]); rt[0] /= rl; rt[1] /= rl;
    const double up[3] = { rt[1] * fw[2] - rt[2] * fw[1], rt[2] * fw[0] - rt[0] * fw[2], rt[0] * fw[1] - rt[1] * fw[0] };

    const float ox = (float)(foc[0] + vn[0] * dist), oy = (float)(foc[1] + vn[1] * dist), oz = (float)(foc[2] + vn[2] * dist);
    const float fx = (float)fw[0], fy = (float)fw[1], fz = (float)fw[2];
    const float rx_ = (float)rt[0], ry_ = (float)rt[1], ux = (float)up[0], uy = (float)up[1], uz = (float)up[2];
    const float lx = (float)Lx, ly = (float)Ly, lz = (float)Hz, idx = (float)(1 / dx), idz = (float)(1 / dz);
    const float ds = (float)(0.5 * std::min(dx, dz)), thf = (float)th, asp = (float)W / H;
    const float far_ = (float)(4 * dist), gsx = (float)fmod(sx, 250.0), gsy = (float)fmod(sy, 250.0);
    const int W_ = W, H_ = H; const long nh = (long)NX * NY; const bool vo = vort, ghost = mode == R3_GHOST; const float izm = 1 / zmax;
    const float* GF = gt.f; const int gw = gt.w, gny = gt.ny, gcm = gt.cmap; const float gsh = (float)gt.shift, gzm = gt.zmax, gzs = gt.zsign, gidx = (float)(1 / dx);
    unsigned char* out = img; float* DEP = depth; float* SURF = surf; const float* ZL = zlut; const real* DU = dust;
    const bool ter = tv != nullptr; const TerrainView TV = tv ? *tv : TerrainView();
    const float fsx = (float)sx, fsy = (float)sy, pang = 2 * thf / H_;   // pixel angle (rad)

    // two passes, so each GPU kernel stays small: the surface (sky, ground, trees, buildings), then the fog over it
    pfor_big((long)W * H, LAMBDA(long q) {
      const int px = (int)(q % W_), py = (int)(q / W_);
      const float u = (2 * (px + 0.5f) / W_ - 1) * thf * asp, v = (1 - 2 * (py + 0.5f) / H_) * thf;
      float dxr = fx + u * rx_ + v * ux, dyr = fy + u * ry_ + v * uy, dzr = fz + v * uz;
      const float il = 1 / sqrtf(dxr * dxr + dyr * dyr + dzr * dzr); dxr *= il; dyr *= il; dzr *= il;

      // background: sky gradient, or the ground plane (z = 0) with a faint 250 m grid
      const float g = (py + 0.5f) / H_;
      float br = 32 + (8 - 32) * g, bg = 38 + (9 - 38) * g, bb = 52 + (12 - 52) * g;
      float tOpaque = 1e30f;
      if (ter && TV.grass) { const float s = fminf(g / 0.62f, 1.f); br = 56 + 68 * s; bg = 62 + 66 * s; bb = 72 + 62 * s; }   // stormy sky
      if (ter) {   // the fog movie: grass or plain ground, trees, broken trees
        const float hr = TV.grass ? 118.f : br, hg = TV.grass ? 122.f : bg, hb = TV.grass ? 128.f : bb;   // haze
        const float tgr = dzr < 0 ? -oz / dzr : 1e30f;
        float cr_, cg_, cb_, tr_, tg_, tb_;
        const float tbl = traceBuildings(TV.L, ox + fsx, oy + fsy, oz, dxr, dyr, dzr, tgr, pang, cr_, cg_, cb_);
        Haze hz;   // bare twigs and thin limbs in front
        const float tt = traceTrees(TV, ox + fsx, oy + fsy, oz, dxr, dyr, dzr, tbl, pang, tr_, tg_, tb_, hz);
        if (tt < tbl) { tOpaque = tt; cr_ = tr_; cg_ = tg_; cb_ = tb_; }
        else if (tbl < tgr) tOpaque = tbl;
        else if (dzr < 0) {
          tOpaque = tgr;
          groundColor(TV, ox + tgr * dxr + fsx, oy + tgr * dyr + fsy, tgr * pang / sqrtf(-dzr), -dzr, cr_, cg_, cb_);
        }
        if (hz.a > 0 && tOpaque < 1e29f) { cr_ = hz.r + (1 - hz.a) * cr_; cg_ = hz.g + (1 - hz.a) * cg_; cb_ = hz.b + (1 - hz.a) * cb_; }
        if (tOpaque < 1e29f) {
          const float fade = expf(-tOpaque / 10000.f);   // stormy haze
          br = hr + fade * (cr_ - hr); bg = hg + fade * (cg_ - hg); bb = hb + fade * (cb_ - hb);
        }
      } else if (dzr < 0) {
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

      float* S4 = SURF + q * 4; S4[0] = br; S4[1] = bg; S4[2] = bb; S4[3] = tOpaque;
    });
    pfor((long)W * H, LAMBDA(long q) {
      const int px = (int)(q % W_), py = (int)(q / W_);
      const float u = (2 * (px + 0.5f) / W_ - 1) * thf * asp, v = (1 - 2 * (py + 0.5f) / H_) * thf;
      float dxr = fx + u * rx_ + v * ux, dyr = fy + u * ry_ + v * uy, dzr = fz + v * uz;
      const float il = 1 / sqrtf(dxr * dxr + dyr * dyr + dzr * dzr); dxr *= il; dyr *= il; dzr *= il;
      const float* S4 = SURF + q * 4; const float br = S4[0], bg = S4[1], bb = S4[2], tOpaque = S4[3];
      // ray through the domain box [0,lx] x [0,ly] x [0,lz]
      float t0 = 0, t1 = 1e30f;
      const float o3[3] = { ox, oy, oz }, d3[3] = { dxr, dyr, dzr }, hi3[3] = { lx, ly, lz };
      for (int a = 0; a < 3; a++) {
        if (fabsf(d3[a]) < 1e-12f) { if (o3[a] < 0 || o3[a] > hi3[a]) t1 = -1; continue; }
        float ta = (0 - o3[a]) / d3[a], tb = (hi3[a] - o3[a]) / d3[a]; if (ta > tb) { const float s = ta; ta = tb; tb = s; }
        t0 = fmaxf(t0, ta); t1 = fminf(t1, tb);
      }
      float T = 1, cr = 0, cg = 0, cb = 0, tHalf = 1e30f;
      t1 = fminf(t1, tOpaque);
      if (t1 > t0) {
        uint32_t h = (uint32_t)px * 1973u + (uint32_t)py * 9277u + 26699u;   // per-pixel offset hides banding
        h = (h ^ (h >> 13)) * 0x5bd1e995u; h ^= h >> 15;
        for (float t = t0 + ds * (h & 1023) / 1024.f; t < t1 && T > 0.01f; t += ds) {
          const float x = ox + t * dxr, y = oy + t * dyr, z = oz + t * dzr;
          // trilinear sample of the cell-centered fog
          float gi = x * idx - 0.5f, gj = y * idx - 0.5f, gk = ZL ? zIndex(ZL, z, lz) : z * idz - 0.5f;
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
          {   // fade out over the last 4% toward the sides, so the domain's edge is not a hard line in the picture
            const float de = fminf(fminf(x, lx - x), fminf(y, ly - y)), fw = 0.04f * fminf(lx, ly);
            if (de < fw) f *= smooth01(0.f, fw, de);
          }
          if (DU) {   // the dust cloud: gray-brown, a little lighter higher up where the light reaches it
            const real* D0 = DU + k0 * nh; const real* D1 = DU + k1 * nh;
            const float e00 = D0[(long)j0 * NX + i0] + a * (D0[(long)j0 * NX + i1] - D0[(long)j0 * NX + i0]);
            const float e01 = D0[(long)j1 * NX + i0] + a * (D0[(long)j1 * NX + i1] - D0[(long)j1 * NX + i0]);
            const float e10 = D1[(long)j0 * NX + i0] + a * (D1[(long)j0 * NX + i1] - D1[(long)j0 * NX + i0]);
            const float e11 = D1[(long)j1 * NX + i0] + a * (D1[(long)j1 * NX + i1] - D1[(long)j1 * NX + i0]);
            const float e0 = e00 + b * (e01 - e00), ex = e0 + c * ((e10 + b * (e11 - e10)) - e0);
            if (ex > 0.05f) {
              // billows and wisps finer than the model grid, churning upward: puffs of dirt with gaps between them
              const float gx = x + fsx, gy = y + fsy, tn = TV.tnow;
              const float n = 0.62f * vnoise3(gx / 75.f, gy / 75.f, (z - 6.f * tn) / 60.f, 0xd057u) + 0.38f * vnoise3(gx / 26.f, gy / 26.f, (z - 9.f * tn) / 22.f, 0xd058u);
              const float mod = 2.2f * smooth01(0.3f, 0.72f, n);
              const float alpha = 1 - expf(-ex * mod * ds * 0.001f), lit = (0.78f + 0.3f * fminf(z / 400.f, 1.f)) * (0.9f + 0.2f * n);
              cr += T * alpha * 112 * lit; cg += T * alpha * 101 * lit; cb += T * alpha * 88 * lit; T *= 1 - alpha;
              if (T < 0.45f && tHalf > 1e29f) tHalf = t;
              if (T < 0.01f) break;
            }
          }
          if (vo) {   // vorticity: invisible below 15% of zmax, then denser and brighter
            const float s = fabsf(f) * izm;
            if (s < 0.15f) continue;
            const float dens = fminf((s - 0.15f) / 0.6f, 1.f);
            if (ghost) {   // a faint white column, so the ground stays readable
              const float alpha = 1 - expf(-dens * ds / (ter ? 360.f : 220.f));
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
          if (T < 0.45f && tHalf > 1e29f) tHalf = t;
        }
      }
      const long o = q * 3;
      out[o] = (unsigned char)fminf(cr + T * br, 255.f);
      out[o + 1] = (unsigned char)fminf(cg + T * bg, 255.f);
      out[o + 2] = (unsigned char)fminf(cb + T * bb, 255.f);
      DEP[q] = fminf(tOpaque, tHalf);
    });
    // power poles and their wires
    if (ter && TV.npl > 0) {
      const Proj P = { ox, oy, oz, fx, fy, fz, rx_, ry_, ux, uy, uz, thf, asp, pang, W_, H_ };
      pfor(TV.npl, LAMBDA(long k) {
        float bx, by, tx, ty, tz, lx, ly, lz, rx, ry, rz; poleGeom(TV, k, fsx, fsy, bx, by, tx, ty, tz, lx, ly, lz, rx, ry, rz);
        float X, Y, D; if (!project(P, bx, by, 5.f, X, Y, D) || X < -400 || Y < -400 || X > P.W + 400 || Y > P.H + 400) return;
        drawLine(out, DEP, P, bx, by, 0.f, tx, ty, tz, 0.f, 0.28f, 0.1f, 92, 72, 54);
        drawLine(out, DEP, P, lx, ly, lz, rx, ry, rz, 0.f, 0.12f, 0.06f, 80, 64, 50);
        const int n = TV.pln[k]; if (n < 0) return;
        float bx2, by2, tx2, ty2, tz2, lx2, ly2, lz2, rx2, ry2, rz2; poleGeom(TV, n, fsx, fsy, bx2, by2, tx2, ty2, tz2, lx2, ly2, lz2, rx2, ry2, rz2);
        const float sag = (TV.pls[k] == 2 || TV.pls[n] == 2) ? 0.2f : 0.8f;
        drawLine(out, DEP, P, lx, ly, lz, lx2, ly2, lz2, sag, 0.025f, 0.05f, 36, 36, 40);
        drawLine(out, DEP, P, rx, ry, rz, rx2, ry2, rz2, sag, 0.025f, 0.05f, 36, 36, 40);
        drawLine(out, DEP, P, tx, ty, tz, tx2, ty2, tz2, sag, 0.025f, 0.05f, 36, 36, 40);
      });
    }
    // debris: dark specks (a disc when close), hidden behind trees, the ground and thick fog
    if (ter && TV.np > 0) {
      const float* PX = TV.px; const float* PY = TV.py; const float* PZ = TV.pz; const float* PS = TV.psz;
      const unsigned char* PST = TV.pst; const unsigned char* PK = TV.pk; const float tnow_ = TV.tnow;
      pfor(TV.np, LAMBDA(long s) {
        const unsigned char stt = PST[s]; if (!stt) return;
        const float rx = PX[s] - fsx - ox, ry = PY[s] - fsy - oy, rz = PZ[s] + (stt == 2 ? 0.3f : 0.f) - oz;
        const float dep = rx * fx + ry * fy + rz * fz; if (dep < 1) return;
        const float su = (rx * rx_ + ry * ry_) / (dep * thf * asp), sv = (rx * ux + ry * uy + rz * uz) / (dep * thf);
        const float pxf = (su + 1) * 0.5f * W_, pyf = (1 - sv) * 0.5f * H_;
        if (pxf < 0 || pyf < 0 || pxf >= W_ || pyf >= H_) return;
        // flying pieces tumble: their outline grows and shrinks as they turn
        const uint32_t hq = thash((uint32_t)s, 11u, 5u);
        const float tum = stt == 1 ? 0.35f + 0.65f * fabsf(sinf(tnow_ * (2.f + 6.f * hf(hq)) + 6.2831853f * hf(hq * 3u + 1u))) : 1.f;
        const float dist = sqrtf(rx * rx + ry * ry + rz * rz), pw = dist * pang, rad = 0.5f * PS[s] * tum / pw;
        // flying pieces stay visible as specks; those lying on the ground cover only what they cover (a sprinkle,
        // not a carpet), and look paler: splintered wood, dried leaves
        const float a = stt == 2 ? fminf(1.f, fmaxf(3.f * rad * rad, 0.02f)) * 0.75f : fminf(1.f, fmaxf(2 * rad, 0.22f)) * 0.9f;
        float cR = PK[s] ? 52.f : 66.f, cG = PK[s] ? 43.f : 64.f, cB = PK[s] ? 35.f : 40.f;   // branches, leaves
        if (stt == 2) { cR = PK[s] ? 104.f : 92.f; cG = PK[s] ? 88.f : 86.f; cB = PK[s] ? 68.f : 50.f; }
        if (PK[s] == 2) {   // from buildings: wood, shingles, siding and insulation
          const float k = hf(thash((uint32_t)s, 3u, 7u));
          if (k < 0.45f) { cR = 118; cG = 96; cB = 72; } else if (k < 0.75f) { cR = 62; cG = 62; cB = 66; } else { cR = 196; cG = 190; cB = 176; }
        }
        const int ri = rad > 0.7f ? (int)fminf(rad, 3.f) : 0, ci = (int)pxf, cj = (int)pyf;
        for (int b = -ri; b <= ri; b++) for (int a2 = -ri; a2 <= ri; a2++) {
          if (a2 * a2 + b * b > ri * ri) continue;
          const int X = ci + a2, Y = cj + b; if (X < 0 || Y < 0 || X >= W_ || Y >= H_) continue;
          const long qq = (long)Y * W_ + X;
          if (dist > DEP[qq] * 1.002f + 1.5f) continue;
          unsigned char* o = out + qq * 3;
          o[0] = (unsigned char)(o[0] + a * (cR - o[0])); o[1] = (unsigned char)(o[1] + a * (cG - o[1])); o[2] = (unsigned char)(o[2] + a * (cB - o[2]));
        }
      });
    }
    // power flashes: where lines are being hit right now, a blue-green arc lights the storm around it
    if (ter && TV.flashes) {
      unsigned zero = 0; to_dev(fn, &zero, 1);
      float* FL = fl; unsigned* FN = fn; const int MX = MAXFL; const float tnf = TV.tnow;
      if (TV.npl > 0) pfor(TV.npl, LAMBDA(long k) {   // poles going down (half of them spark), or leaning (one in five)
        const int st = TV.pls[k]; if (st == 0) return;
        if (hf(thash((uint32_t)k, 31u, TV.seed)) > (st == 2 ? 0.5f : 0.2f)) return;
        const float lv = flashLevel(TV, tnf - TV.plt[k], (uint32_t)k); if (lv <= 0) return;
        float bx, by, tx, ty, tz, lx, ly, lz, rx, ry, rz; poleGeom(TV, k, fsx, fsy, bx, by, tx, ty, tz, lx, ly, lz, rx, ry, rz);
        const unsigned i = atomic_add_u(FN, 1u); if (i >= (unsigned)MX) return;
        FL[4 * i] = 0.5f * (lx + rx); FL[4 * i + 1] = 0.5f * (ly + ry); FL[4 * i + 2] = fmaxf(lz, 1.f); FL[4 * i + 3] = lv;
      });
      if (TV.nB > 0 && TV.bown && TV.L.btm) pfor(TV.nB, LAMBDA(long e) {   // town buildings hit: their lines and transformer (one in eight)
        const float tau = tnf - TV.L.btm[e]; if (tau < 0 || tau >= TV.fdur) return;
        if (hf(thash((uint32_t)e, 41u, TV.seed)) > 0.125f) return;
        const float lv = flashLevel(TV, tau, (uint32_t)e + 0x9e3779b9u); if (lv <= 0) return;
        const LandView& L = TV.L; const int cell = TV.bown[e], a = cell % L.TNW, b = cell / L.TNW;
        Town Tn; if (!townAt(L.TC, L.seed, a + L.TI0, b + L.TJ0, Tn)) return;
        const long loc = e - L.tbase[cell]; const int Li = (int)(loc % (2 * Tn.n)) - Tn.n, Lj = (int)(loc / (2 * Tn.n)) - Tn.n;
        float x, y; fromTown(Tn, (Li + 0.95f) * Tn.lu, (Lj + 0.5f) * Tn.lv, x, y);   // a pole by the street side of the lot
        const unsigned i = atomic_add_u(FN, 1u); if (i >= (unsigned)MX) return;
        FL[4 * i] = x - fsx; FL[4 * i + 1] = y - fsy; FL[4 * i + 2] = 8.f; FL[4 * i + 3] = lv;
      });
      unsigned nfl = 0; to_host(&nfl, fn, 1); if (nfl > (unsigned)MAXFL) nfl = MAXFL;
      if (nfl > 0) {
        const Proj P = { ox, oy, oz, fx, fy, fz, rx_, ry_, ux, uy, uz, thf, asp, pang, W_, H_ };
        const int nf = (int)nfl;
        pfor((long)W_ * H_, LAMBDA(long q) {
          const float pxp = (float)(q % W_) + 0.5f, pyp = (float)(q / W_) + 0.5f;
          float halo = 0, glob = 0, core = 0;
          for (int f = 0; f < nf; f++) {
            float X, Y, D; if (!project(P, FL[4 * f], FL[4 * f + 1], FL[4 * f + 2], X, Y, D)) continue;
            const float lv = FL[4 * f + 3], rc = fmaxf(1.5f, 3.f / (D * P.pang)), rh = fmaxf(14.f, 90.f / (D * P.pang));
            const float ddx = pxp - X, ddy = pyp - Y, r2 = ddx * ddx + ddy * ddy;
            // the arc itself shows only where nothing nearer hides it; its glow lights the air all around
            const int cx = (int)X, cy = (int)Y;
            const bool seen = cx >= 0 && cy >= 0 && cx < P.W && cy < P.H && DEP[(long)cy * P.W + cx] >= D * 0.98f - 3.f;
            if (seen) core += lv * 1.6f * expf(-r2 / (rc * rc));
            halo += lv * (seen ? 0.9f : 0.4f) / (1.f + r2 / (rh * rh)); glob += 0.012f * lv;
          }
          // many flashes at once light the storm more, but never wash it out
          const float add = 0.6f * (1 - expf(-halo)) + fminf(glob, 0.08f); core = fminf(core, 1.2f);
          if (add <= 0.002f && core <= 0.002f) return;
          unsigned char* o = out + q * 3;
          const float r = o[0] + add * 70.f + core * 215.f, g = o[1] + add * 175.f + core * 240.f, b = o[2] + add * 255.f + core * 255.f;
          o[0] = (unsigned char)fminf(r, 255.f); o[1] = (unsigned char)fminf(g, 255.f); o[2] = (unsigned char)fminf(b, 255.f);
        });
      }
    }
    to_host(host.data(), img, host.size());
    return host.data();
  }
};
