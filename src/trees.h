// ============================================================================
// Trees, grass and debris as the fog movie draws them (GPU or CPU).
//   Trees sit one per cell of a ground-fixed tree grid (cell size cs, ~7 m). Everything
//   about a tree (position in its cell, height, crown shape, color, strength) comes from
//   a hash of its cell, so only its state is stored (see TS_ below): standing, stripped of its
//   leaves, snapped (a stump stands) or uprooted, debarked. Broken trees fall (an animation of
//   TFALL seconds) and lie on the ground in the wind direction they fell in (dir).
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

// smooth 3D value noise, 0..1
HD inline float vnoise3(float x, float y, float z, uint32_t seed) {
  const float fx = floorf(x), fy = floorf(y), fz = floorf(z); const int ix = (int)fx, iy = (int)fy, iz = (int)fz;
  float tx = x - fx, ty = y - fy, tz = z - fz; tx = tx * tx * (3 - 2 * tx); ty = ty * ty * (3 - 2 * ty); tz = tz * tz * (3 - 2 * tz);
  float c[2];
  for (int k = 0; k < 2; k++) {
    const uint32_t sk = seed + 0x9e3779b9u * (uint32_t)(iz + k);
    const float a = hf(thash((uint32_t)ix, (uint32_t)iy, sk)), b = hf(thash((uint32_t)(ix + 1), (uint32_t)iy, sk));
    const float cc = hf(thash((uint32_t)ix, (uint32_t)(iy + 1), sk)), d = hf(thash((uint32_t)(ix + 1), (uint32_t)(iy + 1), sk));
    c[k] = (a + tx * (b - a)) + ty * ((cc + tx * (d - cc)) - (a + tx * (b - a)));
  }
  return c[0] + tz * (c[1] - c[0]);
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

// The land (fields, roads, water, towns; see land.h): plain values and device pointers
struct LandView {
  int fields = 0, city = 0;
  uint32_t seed = 1;
  float TC = 2500;                          // town cell size (m)
  int TI0 = 0, TJ0 = 0, TNW = 0, TNH = 0;   // town cells in the table
  const int* tbase = nullptr;               // per town cell: first entry in bst, or -1
  const unsigned char* bst = nullptr;       // building states per lot
  float hmax = 0;                           // tallest building (m)
  // damage as it happens (animations): when a building's state changed, from what, and the wind direction then
  const float* btm = nullptr; const float* bdir = nullptr; const unsigned char* bfrom = nullptr;
  float tnow = 0;                           // model time now (s)
};

// What the renderer needs (plain values and device pointers)
struct TerrainView {
  LandView L;
  int grass = 0, trees = 0;
  int GI0 = 0, GJ0 = 0, TW = 0, TH = 0;     // tree grid: global index of local cell (0, 0), size
  float cs = 7, th = 18, hmax = 0;          // cell size, typical tree height, tallest possible tree
  uint32_t seed = 1;
  const unsigned char* st = nullptr; const float* dir = nullptr;
  long np = 0;                               // debris pool
  const float *px = nullptr, *py = nullptr, *pz = nullptr, *psz = nullptr; const unsigned char *pst = nullptr, *pk = nullptr;
  const float* tbt = nullptr;               // per tree cell: when it broke (s), for the fall
  const int* fown = nullptr;                // per tree cell: a tree falling over it (its cell index), or -1
  float tnow = 0;                           // model time now (s)
  // power poles along the paved country roads
  long npl = 0;
  const float *plx = nullptr, *ply = nullptr, *pla = nullptr, *pld = nullptr, *plt = nullptr;   // where, line direction, lean direction, when hit
  const int* pln = nullptr;                 // the next pole on the line (wires), or -1
  const unsigned char *pls = nullptr, *plp = nullptr;   // state (0 up, 1 leaning, 2 down), the state before
  // power flashes: on/off, how long one lasts and how often it flickers (s); per lot of the town table, its town cell
  int flashes = 0; float fdur = 1.5f, fstep = 0.12f; long nB = 0; const int* bown = nullptr;
};

// tree states: the form in the low 2 bits, and flags
//   form 0 no tree, 1 standing, 2 uprooted (lies on the ground), 3 snapped (a stump stands, the top lies)
enum { TS_LEAFLESS = 4, TS_DEBARK = 8, TS_LIMBLESS = 16 };   // leaves stripped; bark stripped; limbs broken off
#define TFALL 3.f   // seconds a broken tree takes to fall
// where a snapped tree breaks; what a tree does when the wind beats it: 1 stands (stripped of its limbs), 2 uproots, 3 snaps
HD inline float snapHeight(int gi, int gj, uint32_t seed, float h) { return h * (0.22f + 0.33f * hf(thash((uint32_t)gi, (uint32_t)gj, seed ^ 0x5aa9u))); }
HD inline int treeFate(int conifer, int gi, int gj, uint32_t seed) {
  const float f = hf(thash((uint32_t)gi, (uint32_t)gj, seed ^ 0xfa7e5u));
  return f < 0.14f ? 1 : (f < 0.14f + (conifer ? 0.5f : 0.36f) ? 3 : 2);
}
// how far a falling tree has turned (rad): slowly at first, then fast
HD inline float fallAngle(float tau) { const float f = fminf(fmaxf(tau / TFALL, 0.f), 1.f); return 1.53f * f * f; }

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
// ray and ellipsoid: entry and exit
HD inline bool ellSpan(float ox, float oy, float oz, float dx, float dy, float dz, float cx, float cy, float cz, float rr, float rz, float& t0, float& t1) {
  const float ir = 1 / rr, iz = 1 / rz;
  const float qx = (ox - cx) * ir, qy = (oy - cy) * ir, qz = (oz - cz) * iz, ex = dx * ir, ey = dy * ir, ez = dz * iz;
  const float A = ex * ex + ey * ey + ez * ez, B = qx * ex + qy * ey + qz * ez, C = qx * qx + qy * qy + qz * qz - 1;
  const float disc = B * B - A * C; if (disc < 0) return false;
  const float sq = sqrtf(disc); t0 = (-B - sq) / A; t1 = (-B + sq) / A; return t1 > 0;
}
// ------------------------------------------------------------- leafy crowns ----
// A broadleaf crown is NCLUMP leaf clumps around the outside of its envelope (an ellipsoid) over a
// darker core; a few clumps are missing, so the outline has gaps and bays. A conifer is NTIER
// drooping tiers of branches, each a cone wider at its foot, stacked up to the leader.
// Up close, 3D noise carves the clumps into leaves and holes (faded out as pixels grow, so far-off
// trees stay solid and don't sparkle).
#define NCLUMP 20
#define NTIER 6
HD inline bool clumpOf(const TreeGeom& g, int gi, int gj, uint32_t seed, int k, float& cx, float& cy, float& cz, float& rr, float& rz) {
  if (k == NCLUMP) { cx = g.x; cy = g.y; cz = g.zc - 0.05f * g.rz; rr = 0.58f * g.rc; rz = 0.58f * g.rz; return true; }   // the core
  const uint32_t h = thash((uint32_t)gi, (uint32_t)gj, seed ^ (0x6a09e667u + 0x9e3779b1u * (uint32_t)k));
  if (k > 1 && hf(h * 11u + 5u) < 0.28f) return false;   // a gap
  const float zz = 1.f - 1.75f * (k + 0.5f + 0.5f * (hf(h) - 0.5f)) / NCLUMP;   // from the top down to the lower flanks
  const float rad = sqrtf(fmaxf(0.f, 1 - zz * zz)), ph = k * 2.39996f + 0.9f * hf(h * 3u + 1u);
  const float f = 0.64f + 0.1f * hf(h * 5u + 2u), sc = 0.22f + 0.1f * hf(h * 7u + 3u);
  cx = g.x + g.rc * f * rad * cosf(ph); cy = g.y + g.rc * f * rad * sinf(ph); cz = g.zc + g.rz * f * zz;
  rr = g.rc * sc * 1.05f; rz = g.rz * sc;
  return true;
}
// conifer tier k (0 = lowest): its cone (apex height za, radius per meter below the apex sl) and the heights it shows
HD inline void tierOf(const TreeGeom& g, int gi, int gj, uint32_t seed, int k, float& za, float& sl, float& z0, float& z1) {
  const float zb = g.zc - g.rz, L = 2 * g.rz, dz = L / (NTIER + 0.6f);
  const uint32_t h = thash((uint32_t)gi, (uint32_t)gj, seed ^ (0x3c6ef372u + 0x85ebca6bu * (uint32_t)k));
  z0 = zb + k * dz;
  const float R = g.rc * (1 - (z0 - zb) / L) * (0.9f + 0.18f * hf(h));   // the envelope's radius at the tier's foot
  za = k == NTIER - 1 ? g.zc + g.rz : z0 + 1.55f * dz; sl = R / (za - z0);
  z1 = k == NTIER - 1 ? za : z0 + 1.2f * dz;
}
// leaves (true) or a gap at p, 'step' small steps into the foliage (deeper: denser); carve 0 = solid
HD inline bool leafAt(float px, float py, float pz, int step, float carve, float pw, uint32_t seed) {
  if (carve <= 0) return true;
  // sprays (~30 cm), leaf clusters (~10 cm), leaves (~5 cm); the finer ones only while a pixel is smaller than they are
  const float w2 = smooth01(0.2f, 0.06f, pw), w3 = smooth01(0.09f, 0.03f, pw);
  const float n = 0.4f * vnoise3(px * 3.f, py * 3.f, pz * 3.f, seed ^ 0x51u)
                + 0.36f * (w2 * vnoise3(px * 9.f, py * 9.f, pz * 9.f, seed ^ 0x52u) + (1 - w2) * 0.5f)
                + 0.24f * (w3 * vnoise3(px * 21.f, py * 21.f, pz * 21.f, seed ^ 0x53u) + (1 - w3) * 0.5f);
  return n > carve * (0.635f - 0.008f * step);   // as dense all the way through: some rays pass right through a clump
}
// how much to carve where the ray grazes a clump (its outline), seen with pixel size pw: 0..1
HD inline float edgeCarve(float cosi, float pw) { return smooth01(0.55f, 0.1f, cosi) * smooth01(1.5f, 0.3f, pw); }
// nearest leafy hit closer than tmax (pw: pixel size there): distance, and which clump or tier was hit
HD inline bool crownHit(const TreeGeom& g, int gi, int gj, uint32_t seed, float ox, float oy, float oz, float dx, float dy, float dz,
                        float tmax, float pw, float& t, int& part) {
  float tb; const float bs = g.conifer ? 1.45f : 1.1f;
  if (!ellHit(ox, oy, oz, dx, dy, dz, g.x, g.y, g.zc, bs * g.rc, bs * g.rz, tb) || tb > tmax) return false;   // bounding ellipsoid
  const float carve = smooth01(1.0f, 0.15f, pw), st = fmaxf(0.1f, 0.6f * pw);
  bool hit = false; t = tmax;
  if (g.conifer) {
    for (int k = 0; k < NTIER; k++) {
      float za, sl, z0, z1; tierOf(g, gi, gj, seed, k, za, sl, z0, z1);
      const float k2 = sl * sl, qx = ox - g.x, qy = oy - g.y, qz = za - oz;
      const float A = dx * dx + dy * dy - k2 * dz * dz, B = 2 * (qx * dx + qy * dy + k2 * qz * dz), C = qx * qx + qy * qy - k2 * qz * qz;
      const float disc = B * B - 4 * A * C;
      if (disc < 0 || fabsf(A) < 1e-12f) continue;
      const float sq = sqrtf(disc), r0 = (-B - sq) / (2 * A), r1 = (-B + sq) / (2 * A);
      float te = -1;
      for (int c = 0; c < 2; c++) {
        const float tt = c == 0 ? fminf(r0, r1) : fmaxf(r0, r1); if (tt <= 0 || tt >= t) continue;
        const float zp = oz + tt * dz; if (zp < z0 || zp > z1 || zp > za) continue;
        te = tt; break;
      }
      if (te < 0) continue;
      const float dzt = (z1 - z0) / 1.2f;
      const float stc = fmaxf(st, 0.35f);
      for (int sp = 0; sp < 6; sp++) {
        const float tt = te + sp * stc; if (tt >= t) break;
        const float px = ox + tt * dx, py = oy + tt * dy, pz = oz + tt * dz;
        if (sp > 0) { const float rx = px - g.x, ry = py - g.y; if (pz < z0 || pz > z1 || rx * rx + ry * ry > k2 * (za - pz) * (za - pz)) break; }
        const float rim = smooth01(0.45f * dzt, 0.f, pz - z0);   // ragged tips at the foot of each tier
        const float rx = px - g.x, ry = py - g.y, rl = sqrtf(rx * rx + ry * ry) + 1e-6f, nn = sqrtf(1 + k2);
        const float cosi = fabsf((rx / rl) * dx + (ry / rl) * dy + sl * dz) / nn;
        if (leafAt(px, py, pz, sp, fmaxf(carve * (0.55f + 0.45f * rim), edgeCarve(cosi, pw) + 0.6f * rim * smooth01(1.5f, 0.3f, pw)), pw, seed)) { t = tt; hit = true; part = k; break; }
      }
    }
    return hit;
  }
  for (int k = 0; k <= NCLUMP; k++) {
    float cx, cy, cz, rr, rz, t0, t1;
    if (!clumpOf(g, gi, gj, seed, k, cx, cy, cz, rr, rz)) continue;
    if (!ellSpan(ox, oy, oz, dx, dy, dz, cx, cy, cz, rr, rz, t0, t1) || t0 >= t) continue;
    t0 = fmaxf(t0, 0.f);
    // where the ray only grazes the clump, its outline: ragged, leafy
    const float ex = (ox + t0 * dx - cx) / (rr * rr), ey = (oy + t0 * dy - cy) / (rr * rr), ez = (oz + t0 * dz - cz) / (rz * rz);
    const float cosi = fabsf(ex * dx + ey * dy + ez * dz) / fmaxf(sqrtf(ex * ex + ey * ey + ez * ez), 1e-6f);
    const float cv = fmaxf(carve, 1.15f * edgeCarve(cosi, pw));
    const float stp = fmaxf(st, 0.2f * (t1 - t0));
    for (int sp = 0; sp < 6; sp++) {
      const float tt = t0 + sp * stp; if (tt > t1 || tt >= t) break;
      if (leafAt(ox + tt * dx, oy + tt * dy, oz + tt * dz, sp, cv, pw, seed)) { t = tt; hit = true; part = k; break; }
    }
  }
  return hit;
}
HD inline void crownNormal(const TreeGeom& g, int gi, int gj, uint32_t seed, int part, float hx, float hy, float hz, float& nx, float& ny, float& nz) {
  if (g.conifer) {
    float za, sl, z0, z1; tierOf(g, gi, gj, seed, part, za, sl, z0, z1);
    nx = hx - g.x; ny = hy - g.y; const float r = sqrtf(nx * nx + ny * ny) + 1e-6f;
    nx /= r; ny /= r; nz = sl;   // outward normal of the cone
  } else {
    float cx, cy, cz, rr, rz; clumpOf(g, gi, gj, seed, part, cx, cy, cz, rr, rz);
    nx = (hx - cx) / (rr * rr); ny = (hy - cy) / (rr * rr); nz = (hz - cz) / (rz * rz);
  }
  const float nl = 1 / sqrtf(nx * nx + ny * ny + nz * nz); nx *= nl; ny *= nl; nz *= nl;
}

// ------------------------------------------------ trunks, limbs, bare crowns ----
// what lies in front of the first solid hit and lets some light through: bare twigs, limbs thinner than a pixel
struct Haze {
  float a = 0, r = 0, g = 0, b = 0;
  HD void add(float al, float cr, float cg, float cb) { const float w = (1 - a) * al; r += w * cr; g += w * cg; b += w * cb; a += w; }
};
// a falling tree's frame: turned about a horizontal axis through the pivot (px, py, pz), the top toward (ux, uy), by the angle (c, s)
struct TiltFrame { float px, py, pz, ux, uy, c, s; };
// the nearest solid hit so far when it is a leafy crown: shaded once after the search (crownShade is big;
// inside the search loop it made the GPU kernel run out of registers). A nearer bark hit clears it.
struct CrownHit { bool on = false, tilt = false; int gi = 0, gj = 0, part = 0; float hx = 0, hy = 0, hz = 0, pw = 0; TiltFrame F{}; };
HD inline void tiltIn(const TiltFrame& F, float x, float y, float z, bool point, float& X, float& Y, float& Z) {   // world -> tree
  if (point) { x -= F.px; y -= F.py; z -= F.pz; }
  const float a = x * F.ux + y * F.uy, b = -x * F.uy + y * F.ux;   // along the fall, across
  const float a0 = a * F.c - z * F.s, z0 = a * F.s + z * F.c;
  X = a0 * F.ux - b * F.uy; Y = a0 * F.uy + b * F.ux; Z = z0;
  if (point) { X += F.px; Y += F.py; Z += F.pz; }
}
HD inline void tiltOut(const TiltFrame& F, float x, float y, float z, float& X, float& Y, float& Z) {   // a direction, tree -> world
  const float a = x * F.ux + y * F.uy, b = -x * F.uy + y * F.ux;
  const float a1 = a * F.c + z * F.s, z1 = -a * F.s + z * F.c;
  X = a1 * F.ux - b * F.uy; Y = a1 * F.uy + b * F.ux; Z = z1;
}

// ray (unit direction) and capsule (segment a-b, radius r): entry distance
HD inline bool capHit(float ox, float oy, float oz, float dx, float dy, float dz, float ax, float ay, float az,
                      float bx, float by, float bz, float r, float& t) {
  const float bax = bx - ax, bay = by - ay, baz = bz - az, oax = ox - ax, oay = oy - ay, oaz = oz - az;
  const float baba = bax * bax + bay * bay + baz * baz, bard = bax * dx + bay * dy + baz * dz, baoa = bax * oax + bay * oay + baz * oaz;
  const float rdoa = dx * oax + dy * oay + dz * oaz, oaoa = oax * oax + oay * oay + oaz * oaz;
  const float A = baba - bard * bard, B = baba * rdoa - baoa * bard, C = baba * oaoa - baoa * baoa - r * r * baba;
  if (A > 1e-9f * baba) {
    const float h = B * B - A * C; if (h < 0) return false;
    t = (-B - sqrtf(h)) / A;
    const float y = baoa + t * bard;
    if (y > 0 && y < baba) return t > 0;
  }
  // the round ends
  bool hit = false; t = 1e30f;
  for (int e = 0; e < 2; e++) {
    const float cx = e ? ox - bx : oax, cy = e ? oy - by : oay, cz = e ? oz - bz : oaz;
    const float b2 = dx * cx + dy * cy + dz * cz, c2 = cx * cx + cy * cy + cz * cz - r * r, h2 = b2 * b2 - c2;
    if (h2 > 0) { const float tt = -b2 - sqrtf(h2); if (tt > 0 && tt < t) { t = tt; hit = true; } }
  }
  return hit;
}

// bark, or bare wood where it was debarked (pale 1) or splintered (pale 2), lit like the crowns
HD inline void barkShade(float nx, float ny, float nz, float z, float h, int pale, float& r, float& g, float& b) {
  const float sun = fmaxf(0.f, 0.52f * nx - 0.45f * ny + 0.72f * nz), sky = 0.5f + 0.5f * nz;
  const float lit = (0.62f * sky + 0.7f * sun) * (0.72f + 0.28f * fminf(z / (0.5f * h + 1.f), 1.f)) * 1.1f;
  if (pale == 2) { r = 210; g = 190; b = 150; } else if (pale) { r = 172; g = 162; b = 142; } else { r = 80; g = 70; b = 60; }
  r *= lit; g *= lit; b *= lit;
}
// a trunk or limb: solid where it is wider than about a pixel, otherwise a faint line in the haze
HD inline void capPart(float ox, float oy, float oz, float dx, float dy, float dz, float ax, float ay, float az, float bx, float by, float bz,
                       float r, float pw, int pale, float splitZ, float h, const TiltFrame* F,
                       float& best, float& cr, float& cg, float& cb, Haze& hz, CrownHit& ch) {
  const float re = fmaxf(r, 0.5f * pw); float t;
  if (!capHit(ox, oy, oz, dx, dy, dz, ax, ay, az, bx, by, bz, re, t) || t >= best) return;
  const float px = ox + t * dx, py = oy + t * dy, pz = oz + t * dz;
  const float bax = bx - ax, bay = by - ay, baz = bz - az, baba = bax * bax + bay * bay + baz * baz;
  float k = ((px - ax) * bax + (py - ay) * bay + (pz - az) * baz) / fmaxf(baba, 1e-12f); k = k < 0 ? 0.f : (k > 1 ? 1.f : k);
  float nx = px - ax - k * bax, ny = py - ay - k * bay, nz = pz - az - k * baz;
  const float nl = 1 / fmaxf(sqrtf(nx * nx + ny * ny + nz * nz), 1e-6f); nx *= nl; ny *= nl; nz *= nl;
  if (F) tiltOut(*F, nx, ny, nz, nx, ny, nz);
  float r_, g_, b_; barkShade(nx, ny, nz, pz, h, pz > splitZ ? 2 : pale, r_, g_, b_);
  const float al = r / re;
  if (al > 0.85f) { best = t; cr = r_; cg = g_; cb = b_; ch.on = false; } else hz.add(al, r_, g_, b_);
}
// limb k (0..4) of a tree, from the trunk out into the crown; a short stub where the limbs broke off
HD inline void limb(const TreeGeom& g, int gi, int gj, uint32_t seed, int k, bool stub, float& ax, float& ay, float& az, float& bx, float& by, float& bz) {
  const uint32_t h = thash((uint32_t)gi, (uint32_t)gj, seed ^ (0x3b9ac9u + 131u * (unsigned)k));
  const float a = 6.2831853f * (k / 5.f + 0.15f * hf(h));
  const float z0 = g.conifer ? g.zc - 0.7f * g.rz + 0.3f * g.rz * k : g.zc - 0.75f * g.rz + 0.2f * g.rz * k + 0.1f * g.rz * hf(h * 3u + 1u);
  const float L = stub ? 0.1f * g.h * (0.6f + 0.6f * hf(h * 5u + 2u)) : (g.conifer ? 0.9f * g.rc * (1 - 0.17f * k) : 0.95f * g.rc);
  const float rise = g.conifer ? 0.15f : (stub ? 0.5f : 0.6f + 0.5f * hf(h * 7u + 3u)), n = 1 / sqrtf(1 + rise * rise);
  ax = g.x; ay = g.y; az = z0; bx = g.x + L * n * cosf(a); by = g.y + L * n * sinf(a); bz = z0 + L * n * rise;
}

// the leafy crown at a hit (pw: pixel size): soft overcast light from above, a little sun from the side;
// each clump or tier lit as a whole (darker inside the crown and under the tier above), each its own
// shade of green, leaves glinting and in shadow when seen close up
HD inline void crownShade(const TreeGeom& bg, int bi, int bj, uint32_t seed, int bp, float hx, float hy, float hz, float pw, const TiltFrame* F,
                          float& cr, float& cg, float& cb) {
  float nx, ny, nz; crownNormal(bg, bi, bj, seed, bp, hx, hy, hz, nx, ny, nz);
  const float fine = smooth01(0.6f, 0.15f, pw), leafy = smooth01(0.12f, 0.04f, pw);
  const float LX = hx * 19.f, LY = hy * 19.f, LZ = hz * 19.f;   // single leaves, each tilted its own way
  const float X = hx * 2.2f, Y = hy * 2.2f, Z = hz * 2.2f;
  nx += 0.7f * (vnoise3(X, Y, Z, seed ^ 0x1e1u) - 0.5f) + fine * 0.8f * (vnoise3(X * 3.f, Y * 3.f, Z * 3.f, seed ^ 0x1e5u) - 0.5f);
  ny += 0.7f * (vnoise3(X, Y, Z, seed ^ 0x2e2u) - 0.5f) + fine * 0.8f * (vnoise3(X * 3.f, Y * 3.f, Z * 3.f, seed ^ 0x2e6u) - 0.5f);
  nz += 0.5f * (vnoise3(X, Y, Z, seed ^ 0x3e3u) - 0.5f);
  nx += leafy * 2.f * (vnoise3(LX, LY, LZ, seed ^ 0x5e1u) - 0.5f); ny += leafy * 2.f * (vnoise3(LX, LY, LZ, seed ^ 0x5e2u) - 0.5f);
  nz += leafy * 1.2f * (vnoise3(LX, LY, LZ, seed ^ 0x5e3u) - 0.5f);
  const float nl = 1 / sqrtf(nx * nx + ny * ny + nz * nz); nx *= nl; ny *= nl; nz *= nl;
  if (F) tiltOut(*F, nx, ny, nz, nx, ny, nz);
  const float sun = fmaxf(0.f, 0.52f * nx - 0.45f * ny + 0.72f * nz), sky = 0.5f + 0.5f * nz;
  float ao = 0.62f + 0.38f * smooth01(bg.zc - bg.rz, bg.zc + bg.rz, hz);   // the crown shades its own lower part
  const uint32_t ph = thash((uint32_t)bi, (uint32_t)bj, seed ^ (0x77u + 31u * (uint32_t)bp));
  float tint = 0.93f + 0.14f * hf(ph);
  if (bg.conifer) {
    float za, sl, z0, z1; tierOf(bg, bi, bj, seed, bp, za, sl, z0, z1);
    ao *= 1.f - 0.6f * smooth01(0.2f, 1.f, (hz - z0) / ((z1 - z0) / 1.2f));   // in the shade of the tier above
    // needles: fine streaks down and out along the branches
    const float rx = hx - bg.x, ry = hy - bg.y, a = atan2f(ry, rx) * (2.5f + 2.f * sqrtf(rx * rx + ry * ry));
    tint *= 1.f + fine * 0.25f * (vnoise2(a, hz * 6.f, seed ^ 0x61u) - 0.5f);
  } else {
    const float ex = (hx - bg.x) / bg.rc, ey = (hy - bg.y) / bg.rc, ez = (hz - bg.zc) / bg.rz;
    ao *= 0.45f + 0.55f * smooth01(0.5f, 0.98f, sqrtf(ex * ex + ey * ey + ez * ez));   // deep in the crown: dark
    if (bp == NCLUMP) ao *= 0.8f;
    else {   // deeper into the clump: darker
      float cx, cy, cz, rr, rz; clumpOf(bg, bi, bj, seed, bp, cx, cy, cz, rr, rz);
      const float qx = (hx - cx) / rr, qy = (hy - cy) / rr, qz = (hz - cz) / rz;
      ao *= 0.55f + 0.45f * smooth01(0.45f, 1.f, sqrtf(qx * qx + qy * qy + qz * qz));
    }
  }
  // leaves: some catch the light, some are in shadow (close up), clumps of them (farther off)
  const float leaf = 1.f + 0.3f * (vnoise3(X * 0.7f, Y * 0.7f, Z * 0.7f, seed ^ 0x4e4u) - 0.5f) + fine * 0.5f * (vnoise3(X * 4.4f, Y * 4.4f, Z * 4.4f, seed ^ 0x4e9u) - 0.5f)
                  + leafy * 0.6f * (vnoise3(LX * 1.3f, LY * 1.3f, LZ * 1.3f, seed ^ 0x5e9u) - 0.5f);
  float r, g, b;
  if (bg.conifer) { r = 30 + 10 * bg.tone; g = 52 + 14 * bg.tone; b = 38 + 8 * bg.tone; }
  else if (bg.tone > 0.88f) { r = 94; g = 98; b = 50; }   // a few yellow-green trees
  else { r = 54 + 18 * bg.tone; g = 80 + 20 * bg.tone; b = 36 + 8 * bg.tone; }
  const float lit = (0.6f * sky + 0.7f * sun) * ao * leaf * tint * 1.2f;
  cr = r * lit; cg = g * lit; cb = b * lit;
}

// One tree against the ray (o, d in the tree's own frame), its parts between heights zlo and zhi: a
// stump has zhi = the snap height, a falling top zlo = the snap height. Solid hits closer than best
// replace it; bare twigs and limbs thinner than a pixel (pw: pixel size there) go to the haze.
HD inline void treeTest(const TreeGeom& g, int gi, int gj, uint32_t seed, unsigned char s, float zlo, float zhi,
                        float ox, float oy, float oz, float dx, float dy, float dz, float pw, const TiltFrame* F,
                        float& best, float& cr, float& cg, float& cb, Haze& hz, CrownHit& ch) {
  const bool leafy = !(s & TS_LEAFLESS), limbs = !(s & TS_LIMBLESS); const int pale = (s & TS_DEBARK) ? 1 : 0;
  const float rt = 0.012f * g.h + 0.08f, split = zhi < g.h ? zhi - 0.7f : 1e9f;
  // the trunk: up into the crown, or the bare pole
  const float ttop = leafy ? (g.conifer ? 0.78f * g.h : g.zc + 0.25f * g.rz) : (limbs ? (g.conifer ? 0.95f : 0.88f) * g.h : 0.8f * g.h);   // seen through the gaps of a leafy crown too
  const float za = fmaxf(zlo, 0.f), zb = fminf(zhi, ttop);
  if (zb > za) capPart(ox, oy, oz, dx, dy, dz, g.x, g.y, za, g.x, g.y, zb, rt * (1 - 0.45f * za / g.h), pw, pale, split, g.h, F, best, cr, cg, cb, hz, ch);
  {   // the limbs (through the leaves, or bare), or the stubs where they broke off
    for (int k = 0; k < 5; k++) {
      float ax, ay, az, bx, by, bz; limb(g, gi, gj, seed, k, !limbs, ax, ay, az, bx, by, bz);
      if (leafy) { bx = ax + 0.75f * (bx - ax); by = ay + 0.75f * (by - ay); bz = az + 0.75f * (bz - az); }   // hidden ends inside the leaves
      if (az < zlo || az > zhi) continue;
      capPart(ox, oy, oz, dx, dy, dz, ax, ay, az, bx, by, bz, (limbs ? 0.42f : 0.55f) * rt, pw, pale, 1e9f, g.h, F, best, cr, cg, cb, hz, ch);
    }
  }
  if (zhi < g.h) return;   // a stump has no crown
  if (leafy) {
    float tc_; int part;
    if (crownHit(g, gi, gj, seed, ox, oy, oz, dx, dy, dz, best, pw, tc_, part)) {
      best = tc_;
      ch.on = true; ch.gi = gi; ch.gj = gj; ch.part = part; ch.hx = ox + tc_ * dx; ch.hy = oy + tc_ * dy; ch.hz = oz + tc_ * dz; ch.pw = pw;
      ch.tilt = F != nullptr; if (F) ch.F = *F;
    }
  } else if (limbs) {   // stripped: a see-through tangle of bare twigs (a few needles left on conifers)
    // the twigs: denser and sparser tufts (a fine texture up close, fading to an even gray-brown far off)
    const float tr = g.conifer ? 52.f : 76.f, tg = g.conifer ? 56.f : 72.f, tb = g.conifer ? 40.f : 66.f;
    const float fine = smooth01(1.5f, 0.4f, pw);
    for (int kk = 0; kk < (g.conifer ? 1 : 4); kk++) {
      float cx, cy, cz, rr, rz, t0, t1;
      if (g.conifer) { cx = g.x; cy = g.y; cz = g.zc; rr = g.rc; rz = g.rz; } else lobe(g, gi, gj, seed, kk, cx, cy, cz, rr, rz);
      if (!ellSpan(ox, oy, oz, dx, dy, dz, cx, cy, cz, rr, rz, t0, t1) || t0 >= best) continue;
      const float tm = 0.5f * (fmaxf(t0, 0.f) + fminf(t1, best));
      const float qx = ox + tm * dx, qy = oy + tm * dy, qz = oz + tm * dz, X = qx * 1.6f, Y = qy * 1.6f, Z = qz * 1.6f;
      // ridged noise: thin filaments, like a mesh of twigs
      const float r1 = 1 - fabsf(2 * vnoise3(X, Y, Z, seed ^ 0x77u) - 1), r2 = 1 - fabsf(2 * vnoise3(X * 2.3f, Y * 2.3f, Z * 2.3f, seed ^ 0x78u) - 1);
      const float tw = r1 * r1 * r1 * r1 + 0.7f * r2 * r2 * r2 * r2;
      const float tex = 1.f + fine * (2.6f * tw - 0.75f);
      const float lit = 0.7f + 0.35f * smooth01(cz - rz, cz + rz, qz);
      const float al = (1 - expf(-(g.conifer ? 0.09f : 0.06f) * (fminf(t1, best) - fmaxf(t0, 0.f)))) * fmaxf(tex, 0.f);
      hz.add(fminf(al, 1.f), tr * lit, tg * lit, tb * lit);
    }
  }
}

// Nearest solid tree part along the ray (ground-fixed origin O, unit direction D), between t = 0 and
// tmax: its distance (or tmax) and color; the see-through parts in front of it in hz. pang: pixel angle.
// Standing trees and stumps are found from the tree cells around the ray; falling trees from the
// cells they fall over (fown).
HD inline float traceTrees(const TerrainView& T, float ox, float oy, float oz, float dx, float dy, float dz, float tmax, float pang,
                           float& cr, float& cg, float& cb, Haze& hz) {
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
  float best = tmax; int pgi = -2000000000, pgj = -2000000000, lastF = -1; CrownHit ch;
  const float dxy2 = dx * dx + dy * dy, rdxy = dxy2 > 1e-12f ? 1 / sqrtf(dxy2) : 0.f;
  for (int it = 0; it < 4096; it++) {
    for (int b = -1; b <= 1; b++) for (int a = -1; a <= 1; a++) {
      const int ci = gi + a, cj = gj + b;
      if (abs(ci - pgi) <= 1 && abs(cj - pgj) <= 1) continue;   // already tested from the cell before
      const unsigned char s = treeState(T, ci, cj); const int form = s & 3;
      if (form != 1 && form != 3) continue;
      const TreeGeom g = treeGeom(ci, cj, cs, T.th, T.seed);
      const float tc = fmaxf((g.x - ox) * dx + (g.y - oy) * dy + (g.zc - oz) * dz, 1.f), pw = tc * pang;
      if (rdxy > 0) {   // skip a tree when the ray misses its bounding cylinder, or meets it only behind a solid hit or above it
        // every part (crown, limbs, stubs, twigs; widened to half a pixel) lies within R of the trunk and below ztop:
        // broadleaf lobes reach 1.14 rc, conifer tiers 1.08 rc, limbs 0.95 rc, stubs 0.12 h; tops at zc + 1.1 rz (zc + rz)
        const float R = fmaxf(1.15f * g.rc, 0.12f * g.h) + 0.03f * g.h + 0.1f + 0.5f * pw, ztop = g.zc + 1.1f * g.rz + 0.1f + 0.5f * pw;
        const float ex = g.x - ox, ey = g.y - oy, pd = fabsf(ex * dy - ey * dx) * rdxy;
        if (pd >= R) continue;
        const float tm = (ex * dx + ey * dy) / dxy2, hc = sqrtf(R * R - pd * pd) * rdxy;
        if (tm - hc >= best || oz + (tm + hc) * dz > ztop) continue;   // dz < 0: the ray is lowest where it leaves
      }
      const float zhi = form == 3 ? snapHeight(ci, cj, T.seed, g.h) : 1e9f;
      treeTest(g, ci, cj, T.seed, s, 0.f, zhi, ox, oy, oz, dx, dy, dz, pw, nullptr, best, cr, cg, cb, hz, ch);
    }
    pgi = gi; pgj = gj;
    if (T.fown) {   // a tree falling over this cell
      const int ci = gi - T.GI0, cj = gj - T.GJ0;
      if (ci >= 0 && cj >= 0 && ci < T.TW && cj < T.TH) {
        const int f = T.fown[(long)cj * T.TW + ci];
        if (f >= 0 && f != lastF) {
          lastF = f;
          const float tau = T.tnow - T.tbt[f]; const unsigned char s = T.st[f]; const int form = s & 3;
          if (tau >= 0 && tau < TFALL && (form == 2 || form == 3)) {
            const int fgi = f % T.TW + T.GI0, fgj = f / T.TW + T.GJ0;
            const TreeGeom g = treeGeom(fgi, fgj, cs, T.th, T.seed);
            const float zp = form == 3 ? snapHeight(fgi, fgj, T.seed, g.h) : 0.f, an = fallAngle(tau), th = T.dir[f];
            const TiltFrame F = { g.x, g.y, zp, cosf(th), sinf(th), cosf(an), sinf(an) };
            float lx, ly, lz, ex, ey, ez; tiltIn(F, ox, oy, oz, true, lx, ly, lz); tiltIn(F, dx, dy, dz, false, ex, ey, ez);
            const float tc = fmaxf((g.x - ox) * dx + (g.y - oy) * dy + (g.zc - oz) * dz, 1.f);
            treeTest(g, fgi, fgj, T.seed, s, zp, 1e9f, lx, ly, lz, ex, ey, ez, tc * pang, &F, best, cr, cg, cb, hz, ch);
          }
        }
      }
    }
    const float tc = fminf(tmx, tmy);
    if (best <= tc || tc >= tX) break;
    if (tmx < tmy) { gi += sxs; tmx += tdx; } else { gj += sys; tmy += tdy; }
  }
  if (ch.on) crownShade(treeGeom(ch.gi, ch.gj, cs, T.th, T.seed), ch.gi, ch.gj, T.seed, ch.part, ch.hx, ch.hy, ch.hz, ch.pw, ch.tilt ? &ch.F : nullptr, cr, cg, cb);
  return best;
}
