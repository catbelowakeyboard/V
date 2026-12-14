// ============================================================================
// Trees, grass and debris as the fog movie draws them (GPU or CPU).
//   Trees sit one per cell of a ground-fixed tree grid (cell size cs, ~7 m). Everything
//   about a tree (position in its cell, height, crown shape, color, strength) comes from
//   a hash of its cell, so only its state is stored: 0 no tree, 1 standing, 2 broken.
//   Broken trees lie on the ground in the wind direction they fell in (dir).
//   Coordinates here are ground-fixed: x_ground = x_grid + (distance the grid has moved).
// ============================================================================
#pragma once
#include "backend.h"

HD inline uint32_t thash(uint32_t a, uint32_t b, uint32_t c) {
  uint32_t h = a * 0x8da6b343u ^ b * 0xd8163841u ^ c * 0xcb1ab31fu ^ 0x9e3779b9u;
  h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
  return h;
}
HD inline float hf(uint32_t h) { return (float)(h >> 8) * (1.f / 16777216.f); }   // 0..1
HD inline float smooth01(float e0, float e1, float x) { float t = (x - e0) / (e1 - e0); t = t < 0 ? 0 : (t > 1 ? 1 : t); return t * t * (3 - 2 * t); }

// smooth value noise, 0..1
HD inline float vnoise2(float x, float y, uint32_t seed) {
  const float fx = floorf(x), fy = floorf(y); const int ix = (int)fx, iy = (int)fy;
  float tx = x - fx, ty = y - fy; tx = tx * tx * (3 - 2 * tx); ty = ty * ty * (3 - 2 * ty);
  const float a = hf(thash((uint32_t)ix, (uint32_t)iy, seed)), b = hf(thash((uint32_t)(ix + 1), (uint32_t)iy, seed));
  const float c = hf(thash((uint32_t)ix, (uint32_t)(iy + 1), seed)), d = hf(thash((uint32_t)(ix + 1), (uint32_t)(iy + 1), seed));
  return (a + tx * (b - a)) + ty * ((c + tx * (d - c)) - (a + tx * (b - a)));
}

struct TreeGeom { float x, y, h, rc, rz, zc, tone, strength; int conifer; };

// the tree of global tree cell (gi, gj); th: typical height (m)
HD inline TreeGeom treeGeom(int gi, int gj, float cs, float th, uint32_t seed) {
  TreeGeom g;
  const uint32_t h1 = thash((uint32_t)gi, (uint32_t)gj, seed ^ 0x51ed27u), h2 = thash((uint32_t)gi, (uint32_t)gj, seed ^ 0x2c1b3c6du);
  const uint32_t h3 = thash((uint32_t)gj, (uint32_t)gi, seed ^ 0x68e31da4u);
  g.h = th * (0.7f + 0.6f * hf(h1));
  g.conifer = hf(h2) < 0.45f;
  if (g.conifer) { g.rc = 0.16f * g.h; g.rz = 0.42f * g.h; g.zc = 0.54f * g.h; }
  else { g.rc = 0.26f * g.h; g.rz = 0.29f * g.h; g.zc = 0.64f * g.h; }
  if (g.rc > 0.9f * cs) g.rc = 0.9f * cs;   // a crown reaches at most into the next cell
  g.x = (gi + 0.15f + 0.7f * hf(h3)) * cs; g.y = (gj + 0.15f + 0.7f * hf(h3 * 2654435761u + 1u)) * cs;
  g.tone = hf(h1 * 747796405u + 7u);
  g.strength = 0.75f + 0.5f * hf(h2 * 2891336453u + 3u);
  return g;
}

// What the renderer needs (plain values and device pointers)
struct TerrainView {
  int grass = 0, trees = 0;
  int GI0 = 0, GJ0 = 0, TW = 0, TH = 0;     // tree grid: global index of local cell (0, 0), size
  float cs = 7, th = 18, hmax = 0;          // cell size, typical tree height, tallest possible tree
  uint32_t seed = 1;
  const unsigned char* st = nullptr; const float* dir = nullptr;
  long np = 0;                               // debris pool
  const float *px = nullptr, *py = nullptr, *pz = nullptr, *psz = nullptr; const unsigned char *pst = nullptr, *pk = nullptr;
};

HD inline unsigned char treeState(const TerrainView& T, int gi, int gj) {
  const int ci = gi - T.GI0, cj = gj - T.GJ0;
  if (ci < 0 || cj < 0 || ci >= T.TW || cj >= T.TH) return 0;
  return T.st[(long)cj * T.TW + ci];
}

// Crown shapes. Conifer: a cone (apex at zc + rz, base radius rc at zc - rz). Broadleaf: four
// overlapping lumps (three around, one on top), so the outline is ragged, not a ball.
HD inline void lobe(const TreeGeom& g, int gi, int gj, uint32_t seed, int k, float& cx, float& cy, float& cz, float& rr, float& rz) {
  if (k == 3) { cx = g.x; cy = g.y; cz = g.zc + 0.32f * g.rz; rr = 0.62f * g.rc; rz = 0.62f * g.rz; return; }
  const uint32_t h = thash((uint32_t)gi, (uint32_t)gj, seed ^ (0x85ebca6bu + 977u * (unsigned)k));
  const float a = 6.2831853f * (k / 3.f + 0.3f * hf(h)), off = g.rc * (0.32f + 0.12f * hf(h * 5u + 1u));
  cx = g.x + off * cosf(a); cy = g.y + off * sinf(a); cz = g.zc - g.rz * (0.05f + 0.25f * hf(h * 9u + 2u));
  rr = g.rc * (0.6f + 0.1f * hf(h * 13u + 3u)); rz = g.rz * (0.62f + 0.1f * hf(h * 17u + 4u));
}
HD inline bool ellHit(float ox, float oy, float oz, float dx, float dy, float dz, float cx, float cy, float cz, float rr, float rz, float& t) {
  const float ir = 1 / rr, iz = 1 / rz;
  const float qx = (ox - cx) * ir, qy = (oy - cy) * ir, qz = (oz - cz) * iz, ex = dx * ir, ey = dy * ir, ez = dz * iz;
  const float A = ex * ex + ey * ey + ez * ez, B = qx * ex + qy * ey + qz * ez, C = qx * qx + qy * qy + qz * qz - 1;
  const float disc = B * B - A * C; if (disc < 0) return false;
  t = (-B - sqrtf(disc)) / A; return t > 0;
}
// nearest hit closer than tmax: distance, and which part was hit (lobe number)
HD inline bool crownHit(const TreeGeom& g, int gi, int gj, uint32_t seed, float ox, float oy, float oz, float dx, float dy, float dz,
                        float tmax, float& t, int& part) {
  float tb;
  if (!ellHit(ox, oy, oz, dx, dy, dz, g.x, g.y, g.zc, 1.08f * g.rc, 1.08f * g.rz, tb) || tb > tmax) return false;   // bounding ellipsoid
  bool hit = false; t = tmax;
  if (g.conifer) {
    const float zt = g.zc + g.rz, L = 2 * g.rz, k = g.rc / L, k2 = k * k;
    const float qx = ox - g.x, qy = oy - g.y, qz = zt - oz;
    const float A = dx * dx + dy * dy - k2 * dz * dz, B = 2 * (qx * dx + qy * dy + k2 * qz * dz), C = qx * qx + qy * qy - k2 * qz * qz;
    const float disc = B * B - 4 * A * C;
    if (disc >= 0 && fabsf(A) > 1e-12f) {
      const float sq = sqrtf(disc), r0 = (-B - sq) / (2 * A), r1 = (-B + sq) / (2 * A);
      const float ra = fminf(r0, r1), rb = fmaxf(r0, r1);
      for (int c = 0; c < 2; c++) {
        const float tt = c == 0 ? ra : rb; if (tt <= 0 || tt >= t) continue;
        const float dzp = qz - tt * dz; if (dzp < 0 || dzp > L) continue;
        t = tt; hit = true; part = 0; break;
      }
    }
    return hit;
  }
  for (int kk = 0; kk < 4; kk++) {
    float cx, cy, cz, rr, rz, tt; lobe(g, gi, gj, seed, kk, cx, cy, cz, rr, rz);
    if (ellHit(ox, oy, oz, dx, dy, dz, cx, cy, cz, rr, rz, tt) && tt < t) { t = tt; hit = true; part = kk; }
  }
  return hit;
}
HD inline void crownNormal(const TreeGeom& g, int gi, int gj, uint32_t seed, int part, float hx, float hy, float hz, float& nx, float& ny, float& nz) {
  if (g.conifer) {
    const float k = g.rc / (2 * g.rz); nx = hx - g.x; ny = hy - g.y;
    nz = k * (sqrtf(nx * nx + ny * ny) + 1e-6f);   // outward normal of the cone: (radial, k) scaled
  } else {
    float cx, cy, cz, rr, rz; lobe(g, gi, gj, seed, part, cx, cy, cz, rr, rz);
    nx = (hx - cx) / (rr * rr); ny = (hy - cy) / (rr * rr); nz = (hz - cz) / (rz * rz);
  }
  const float nl = 1 / sqrtf(nx * nx + ny * ny + nz * nz); nx *= nl; ny *= nl; nz *= nl;
}

// Nearest standing tree crown along the ray (ground-fixed origin O, unit direction D), between
// t = 0 and tmax. Returns the hit distance (or tmax) and the shaded crown color.
HD inline float traceTrees(const TerrainView& T, float ox, float oy, float oz, float dx, float dy, float dz, float tmax,
                           float& cr, float& cg, float& cb) {
  if (!T.trees || dz > -1e-4f) return tmax;
  const float cs = T.cs;
  float tE = oz > T.hmax ? (T.hmax - oz) / dz : 0.f, tX = fminf(-oz / dz, tmax);
  // the tree grid's footprint
  const float x0 = T.GI0 * cs, x1 = (T.GI0 + T.TW) * cs, y0 = T.GJ0 * cs, y1 = (T.GJ0 + T.TH) * cs;
  if (fabsf(dx) > 1e-9f) { float a = (x0 - ox) / dx, b = (x1 - ox) / dx; if (a > b) { const float s = a; a = b; b = s; } tE = fmaxf(tE, a); tX = fminf(tX, b); }
  else if (ox < x0 || ox > x1) return tmax;
  if (fabsf(dy) > 1e-9f) { float a = (y0 - oy) / dy, b = (y1 - oy) / dy; if (a > b) { const float s = a; a = b; b = s; } tE = fmaxf(tE, a); tX = fminf(tX, b); }
  else if (oy < y0 || oy > y1) return tmax;
  if (tE >= tX) return tmax;
  const float px = ox + (tE + 1e-3f) * dx, py = oy + (tE + 1e-3f) * dy;
  int gi = (int)floorf(px / cs), gj = (int)floorf(py / cs);
  const int sxs = dx > 0 ? 1 : -1, sys = dy > 0 ? 1 : -1;
  const float tdx = fabsf(dx) > 1e-9f ? cs / fabsf(dx) : 1e30f, tdy = fabsf(dy) > 1e-9f ? cs / fabsf(dy) : 1e30f;
  float tmx = fabsf(dx) > 1e-9f ? ((gi + (dx > 0 ? 1 : 0)) * cs - ox) / dx : 1e30f;
  float tmy = fabsf(dy) > 1e-9f ? ((gj + (dy > 0 ? 1 : 0)) * cs - oy) / dy : 1e30f;
  float best = tmax; TreeGeom bg; bg.x = 0; int bi = 0, bj = 0, bp = 0;
  for (int it = 0; it < 4096; it++) {
    for (int b = -1; b <= 1; b++) for (int a = -1; a <= 1; a++) {
      if (treeState(T, gi + a, gj + b) != 1) continue;
      const TreeGeom g = treeGeom(gi + a, gj + b, cs, T.th, T.seed);
      float tc_; int part;
      if (crownHit(g, gi + a, gj + b, T.seed, ox, oy, oz, dx, dy, dz, best, tc_, part)) { best = tc_; bg = g; bi = gi + a; bj = gj + b; bp = part; }
    }
    const float tc = fminf(tmx, tmy);
    if (best <= tc || tc >= tX) break;
    if (tmx < tmy) { gi += sxs; tmx += tdx; } else { gj += sys; tmy += tdy; }
  }
  if (best >= tmax) return tmax;
  // shade the crown: soft overcast light from above, a little sun from the side, leafy bumps
  const float hx = ox + best * dx, hy = oy + best * dy, hz = oz + best * dz;
  float nx, ny, nz; crownNormal(bg, bi, bj, T.seed, bp, hx, hy, hz, nx, ny, nz);
  float nl;
  const uint32_t hv = thash((uint32_t)(int)floorf(hx * 1.3f), (uint32_t)(int)floorf(hy * 1.3f), (uint32_t)(int)floorf(hz * 1.3f) ^ T.seed);
  nx += 0.55f * (hf(hv) - 0.5f); ny += 0.55f * (hf(hv * 3u + 1u) - 0.5f); nz += 0.55f * (hf(hv * 7u + 5u) - 0.5f);
  nl = 1 / sqrtf(nx * nx + ny * ny + nz * nz); nx *= nl; ny *= nl; nz *= nl;
  const float sun = fmaxf(0.f, 0.52f * nx - 0.45f * ny + 0.72f * nz);
  const float sky = 0.5f + 0.5f * nz;
  float ao = 0.5f + 0.5f * smooth01(bg.zc - bg.rz, bg.zc + bg.rz, hz);
  if (bg.conifer) {   // branch tiers: each whorl darker underneath
    const float L = 2 * bg.rz, ph = (bg.zc + bg.rz - hz) / (L / 5.5f);
    ao *= 0.72f + 0.28f * (ph - floorf(ph));
  }
  const float leaf = 0.82f + 0.36f * hf(hv * 11u + 3u);   // leaf clumps: some brighter, some in shade
  float r, g, b;
  if (bg.conifer) { r = 30 + 10 * bg.tone; g = 50 + 14 * bg.tone; b = 36 + 8 * bg.tone; }
  else if (bg.tone > 0.88f) { r = 92; g = 96; b = 50; }   // a few yellow-green trees
  else { r = 54 + 18 * bg.tone; g = 78 + 20 * bg.tone; b = 36 + 8 * bg.tone; }
  const float lit = (0.62f * sky + 0.62f * sun) * ao * leaf * 1.15f;
  cr = r * lit; cg = g * lit; cb = b * lit;
  return best;
}

// The ground at (x, y) (ground-fixed), seen with a pixel footprint of pw meters:
// grass (or the plain dark ground with its 250 m grid), forest floor, broken trees.
HD inline void groundColor(const TerrainView& T, float x, float y, float pw, float& r, float& g, float& b) {
  if (!T.grass) {
    const float gx = x + 250000.f, gy = y + 250000.f;   // offset keeps fmodf positive
    const float mx = fmodf(gx, 250.f), my = fmodf(gy, 250.f);
    const float line = (mx < 4 || mx > 246 || my < 4 || my > 246) ? 1.f : 0.f;
    r = 24 + 14 * line; g = 27 + 16 * line; b = 32 + 20 * line;
  } else {
    // grass: fields of slightly different green (~400 m), patchy (~40 m), fine texture (~4 m)
    const float f1 = vnoise2(x / 420.f, y / 420.f, T.seed ^ 0x1234u), f2 = vnoise2(x / 37.f, y / 37.f, T.seed ^ 0x5678u);
    const float f3 = pw < 6 ? vnoise2(x / 3.7f, y / 3.7f, T.seed ^ 0x9abcu) : 0.5f;
    const float bright = 0.78f + 0.22f * f2 + 0.16f * (f3 - 0.5f);
    const float dry = smooth01(0.55f, 0.9f, f1);   // some fields drier, more yellow
    r = (62 + 34 * dry) * bright; g = (84 + 12 * dry) * bright; b = (44 + 8 * dry) * bright;
  }
  if (!T.trees) return;
  const float cs = T.cs; const int gi = (int)floorf(x / cs), gj = (int)floorf(y / cs);
  // forest floor and the shade of the trees around
  int standing = 0, any = 0;
  for (int bb = -1; bb <= 1; bb++) for (int aa = -1; aa <= 1; aa++) { const unsigned char s = treeState(T, gi + aa, gj + bb); any += s != 0; standing += s == 1; }
  if (any) { const float f = 0.55f * any / 9.f; r += f * (36 - r); g += f * (42 - g); b += f * (28 - b); }
  const float sh = 1 - 0.06f * standing; r *= sh; g *= sh; b *= sh;
  // broken trees lying on the ground: a pale broken trunk and the crown in a tangle near its top
  const int R = (int)ceilf(1.3f * T.th / cs) + 1;
  for (int bb = -R; bb <= R; bb++) for (int aa = -R; aa <= R; aa++) {
    if (treeState(T, gi + aa, gj + bb) != 2) continue;
    const TreeGeom tg = treeGeom(gi + aa, gj + bb, cs, T.th, T.seed);
    const float th = T.dir[(long)(gj + bb - T.GJ0) * T.TW + (gi + aa - T.GI0)];
    const float ux = cosf(th), uy = sinf(th), L = 0.92f * tg.h;
    const float rx = x - tg.x, ry = y - tg.y, al = rx * ux + ry * uy, ac = -rx * uy + ry * ux;   // along / across the trunk
    if (al < -1.5f || al > L + tg.rc) continue;
    // crown: an elongated, ragged blob around the upper part of the trunk
    const float cc = (al - (tg.zc + 0.1f * tg.h)) / (tg.rz * 1.1f), cw = ac / (tg.rc * 0.9f);
    const float rag = 0.75f + 0.5f * vnoise2(x * 0.9f, y * 0.9f, tg.conifer ? 77u : 91u);
    const float cd = cc * cc + cw * cw;
    if (cd < rag) {
      const float a = 0.92f * smooth01(rag, rag * 0.6f, cd);
      const float cr0 = tg.conifer ? 38.f : 58.f, cg0 = tg.conifer ? 44.f : 52.f, cb0 = tg.conifer ? 28.f : 30.f;   // a dark tangle of branches and leaves
      const float v = 0.8f + 0.4f * hf(thash((uint32_t)(int)floorf(x * 1.5f), (uint32_t)(int)floorf(y * 1.5f), 5u));
      r += a * (cr0 * v - r); g += a * (cg0 * v - g); b += a * (cb0 * v - b);
    }
    // trunk: pale wood where it snapped, anti-aliased to the pixel size
    const float w = 0.022f * tg.h + 0.15f;
    if (al >= 0 && al <= L) {
      const float d = fabsf(ac), half = fmaxf(w, 0.5f * pw);
      if (d < half) {
        const float a = fminf(1.f, 2 * w / pw) * smooth01(half, half * 0.5f, d);
        r += a * (150 - r); g += a * (136 - g); b += a * (112 - b);
      }
    }
  }
}
