// ============================================================================
// The land under the storm, generated from the seed (GPU or CPU, nothing stored but the
// damage): farm fields, country roads and dirt tracks, rivers and ponds, and towns.
//   Coordinates are ground-fixed meters, like the trees.
//   Roads run roughly north-south and east-west on a ~1.1 km grid with wobbles and gaps;
//   the land between them is split into fields, each with its own crop.
//   Towns: at most one per town cell (town_spacing), of a random kind (hamlet, village,
//   town, small city), with a street grid turned at a random angle. Every lot of a town
//   has an entry in the building state array: 0 no building, 1 standing, 2 roof torn off,
//   3 destroyed. Everything else about a building comes from a hash of its lot.
// ============================================================================
#pragma once
#include "trees.h"


// ------------------------------------------------------------------ roads ----
#define LAND_RS 1100.f   // road grid spacing (m)
#define BPEEL 3.f        // seconds a roof takes to peel off
#define BCOLL 4.f        // seconds a destroyed building takes to come down

// x of north-south road i at height y (and y of east-west road j at x, with another seed)
HD inline float roadLine(int i, float along, uint32_t sd) {
  return (i + 0.5f + 0.5f * (hf(thash((uint32_t)i, 7u, sd)) - 0.5f)) * LAND_RS
         + 70.f * (vnoise2(along / 950.f, i * 17.31f, sd ^ 0x1111u) - 0.5f) + 16.f * (vnoise2(along / 260.f, i * 5.17f, sd ^ 0x1212u) - 0.5f);
}
// what road line i is: 2 a divided highway (about 1 in 9 lines, never broken), 1 a paved two-lane road, 0 gravel
HD inline int roadKind(int i, uint32_t sd) {
  if (hf(thash((uint32_t)i, 55u, sd ^ 0x4141u)) < 0.11f) return 2;
  return hf(thash((uint32_t)i, 99u, sd ^ 0x3131u)) < 0.45f ? 1 : 0;
}
HD inline bool roadSeg(int i, float along, uint32_t sd) {
  return roadKind(i, sd) == 2 || hf(thash((uint32_t)i, (uint32_t)(int)floorf(along / LAND_RS + 0.37f), sd ^ 0x2121u)) < 0.72f;
}
HD inline int roadPaved(int i, uint32_t sd) { return roadKind(i, sd) >= 1; }
// half width of the paved or graveled part: highway (median 9 m, two 3.7 m lanes and shoulders each way), road, gravel
HD inline float roadHalfWidth(int kind) { return kind == 2 ? 20.2f : (kind == 1 ? 3.6f : 2.6f); }

// nearest road: signed distance to its edge (negative on the road), half width, kind, distance to its
// middle, position along it, and which line it is (axis, index)
struct RoadHit { float d = 1e9f, hw = 0, mid = 1e9f, al = 0; int paved = 0, kind = -1, ax = 0, i = 0; };
HD inline void roadNear(float x, float y, uint32_t sd, RoadHit& R) {
  for (int ax = 0; ax < 2; ax++) {
    const float c = ax == 0 ? x : y, al = ax == 0 ? y : x; const uint32_t s = sd ^ (ax ? 0xabcd01u : 0x5eed02u);
    const int i0 = (int)floorf(c / LAND_RS);
    for (int i = i0 - 1; i <= i0 + 1; i++) {
      if (!roadSeg(i, al, s)) continue;
      const int kd = roadKind(i, s); const float hw = roadHalfWidth(kd);
      const float m = fabsf(c - roadLine(i, al, s));
      if (m - hw < R.d) { R.d = m - hw; R.hw = hw; R.mid = m; R.paved = kd >= 1; R.kind = kd; R.al = al; R.ax = ax; R.i = i; }
    }
  }
}

// ----------------------------------------------------------------- fields ----
struct FieldHit { uint32_t id = 0; float edge = 1e9f; int crop = 0, rowsY = 0; };
// the field at (x, y): fields fill the cells between the road lines, 2-5 across and 1-3 deep
HD inline void fieldAt(float x, float y, uint32_t sd, FieldHit& F) {
  const uint32_t sx = sd ^ 0x5eed02u, sy = sd ^ 0xabcd01u;
  int ci = (int)floorf(x / LAND_RS); if (x < roadLine(ci, y, sx)) ci--;
  int cj = (int)floorf(y / LAND_RS); if (y < roadLine(cj, x, sy)) cj--;
  const float xa = roadLine(ci, y, sx), xb = roadLine(ci + 1, y, sx), ya = roadLine(cj, x, sy), yb = roadLine(cj + 1, x, sy);
  const float Wu = xb - xa, Wv = yb - ya, u = (x - xa) / Wu, v = (y - ya) / Wv;
  const uint32_t ch = thash((uint32_t)ci, (uint32_t)cj, sd ^ 0x2222u);
  const int nu = 2 + (int)(ch % 4u), nv = 1 + (int)((ch >> 4) % 3u);
  int fu = 0, fv = 0; float lo = 0, hi = 1;
  for (int k = 1; k < nu; k++) {
    const float b = (k + 0.5f * (hf(thash(ch, (uint32_t)k, 0x77u)) - 0.5f)) / nu;
    if (u >= b) { fu = k; lo = b; } else { hi = b; break; }
  }
  float eu = fminf(u - lo, hi - u) * Wu; lo = 0; hi = 1;
  for (int k = 1; k < nv; k++) {
    const float b = (k + 0.5f * (hf(thash(ch, (uint32_t)k, 0x99u)) - 0.5f)) / nv;
    if (v >= b) { fv = k; lo = b; } else { hi = b; break; }
  }
  const float ev = fminf(v - lo, hi - v) * Wv;
  F.id = thash((uint32_t)(ci * 8 + fu), (uint32_t)(cj * 8 + fv), sd ^ 0x3333u);
  F.edge = fminf(eu, ev);
  // pasture, wheat, corn, plowed, hay, meadow; some regions mostly grassland, some mostly crops
  const float reg = vnoise2(ci * (LAND_RS / 6000.f), cj * (LAND_RS / 6000.f), sd ^ 0x4321u), c = hf(F.id), g = 0.12f + 0.45f * reg;
  F.crop = c < g ? 0 : (c < g + 0.15f ? 2 : (c < g + 0.27f ? 1 : (c < g + 0.38f ? 3 : (c < g + 0.47f ? 4 : 5))));
  F.rowsY = (F.id >> 3) & 1;
}

// ------------------------------------------------------------------ water ----
// 1 in a river or pond; shore: 0..1 in the muddy bank around it
HD inline int waterAt(float x, float y, uint32_t sd, float& shore) {
  shore = 0;
  // rivers: a contour of slow noise, bent by faster noise, only where a very slow mask says so
  const float mask = vnoise2(x / 9000.f, y / 9000.f, sd ^ 0x6666u);
  int wet = 0;
  if (mask > 0.36f) {
    const float wx = 700.f * (vnoise2(x / 1500.f, y / 1500.f, sd ^ 0x4444u) - 0.5f), wy = 700.f * (vnoise2(x / 1500.f + 31.7f, y / 1500.f, sd ^ 0x4445u) - 0.5f);
    const float X = (x + wx) / 4200.f, Y = (y + wy) / 4200.f, e = 4.f / 4200.f;
    const float n = vnoise2(X, Y, sd ^ 0x5555u), gx = (vnoise2(X + e, Y, sd ^ 0x5555u) - n) / 4.f, gy = (vnoise2(X, Y + e, sd ^ 0x5555u) - n) / 4.f;
    const float d = fabsf(n - 0.5f) / fmaxf(sqrtf(gx * gx + gy * gy), 0.35f / 4200.f);
    const float w = (7.f + 12.f * vnoise2(x / 2500.f, y / 2500.f, sd ^ 0x7777u)) * smooth01(0.36f, 0.5f, mask);
    if (d < w) wet = 1; else if (d < w + 4.f) shore = fmaxf(shore, 1.f - (d - w) / 4.f);
  }
  // ponds: rare high spots of faster noise
  if (vnoise2(x / 3100.f, y / 3100.f, sd ^ 0xaaaau) > 0.72f) {
    const float pn = 0.75f * vnoise2(x / 260.f, y / 260.f, sd ^ 0x8888u) + 0.25f * vnoise2(x / 60.f, y / 60.f, sd ^ 0x9999u);
    if (pn > 0.84f) wet = 1; else if (pn > 0.82f) shore = fmaxf(shore, (pn - 0.82f) / 0.02f);
  }
  return wet;
}

// ------------------------------------------------------------------ towns ----
struct Town { float cx, cy, R, ca, sa, lu, lv, sw; int kind, n, sc; uint32_t h; };
// the town of town cell (ti, tj), if it has one. kind: 0 hamlet, 1 village, 2 town, 3 small city
HD inline bool townAt(float TC, uint32_t seed, int ti, int tj, Town& T) {
  const uint32_t h = thash((uint32_t)ti, (uint32_t)tj, seed ^ 0x70776eu);
  if (hf(h) > 0.62f) return false;
  T.h = h;
  const float k = hf(h * 747796405u + 1u), r2 = hf(h * 2891336453u + 7u);
  T.kind = k < 0.26f ? 0 : (k < 0.6f ? 1 : (k < 0.86f ? 2 : 3));
  float R = T.kind == 0 ? 100 + 80 * r2 : (T.kind == 1 ? 190 + 150 * r2 : (T.kind == 2 ? 330 + 180 * r2 : 480 + 240 * r2));
  T.R = fminf(R, 0.24f * TC);
  T.cx = (ti + 0.25f + 0.5f * hf(h * 0x9e3779b1u + 3u)) * TC; T.cy = (tj + 0.25f + 0.5f * hf(h * 0x85ebca6bu + 5u)) * TC;
  const float a = 1.5707963f * hf(h * 0xc2b2ae35u + 11u); T.ca = cosf(a); T.sa = sinf(a);
  T.lu = (T.kind == 3 ? 40.f : (T.kind == 2 ? 30.f : 26.f)) + 4.f * hf(h * 0x27d4eb2fu + 13u);
  T.lv = T.lu * (0.9f + 0.15f * hf(h * 0x165667b1u + 17u));
  T.sc = T.kind == 3 ? 4 : 5 + (int)(3 * hf(h * 0xd3a2646cu + 19u));   // every sc-th lot column is a street; every 3rd row
  T.sw = T.kind == 3 ? 9.f : (T.kind == 2 ? 6.5f : 4.5f);               // street half width
  T.n = (int)ceilf(1.2f * T.R / fminf(T.lu, T.lv)) + 1;
  return true;
}
HD inline int pmod(int a, int m) { const int r = a % m; return r < 0 ? r + m : r; }
HD inline void toTown(const Town& T, float x, float y, float& u, float& v) { const float X = x - T.cx, Y = y - T.cy; u = T.ca * X + T.sa * Y; v = -T.sa * X + T.ca * Y; }
HD inline void fromTown(const Town& T, float u, float v, float& x, float& y) { x = T.cx + T.ca * u - T.sa * v; y = T.cy + T.sa * u + T.ca * v; }

// a lot of a town: 0 outside the town, 1 street, 2 lot; rr: distance from the middle / town radius (ragged edge)
HD inline int lotKind(const Town& T, int Li, int Lj, float& rr) {
  const float u = (Li + 0.5f) * T.lu, v = (Lj + 0.5f) * T.lv;
  rr = sqrtf(u * u + v * v) / (T.R * (0.78f + 0.44f * vnoise2(u / 160.f, v / 160.f, T.h)));
  if (Li < -T.n || Lj < -T.n || Li >= T.n || Lj >= T.n || rr > 1.12f) return 0;
  if (pmod(Li, T.sc) == 0 || pmod(Lj, 3) == 0) return rr < 1.02f ? 1 : 0;
  return 2;
}

// a building: center (bu, bv) and half sizes (hu, hv) in the town frame, wall and ridge height,
// ridge along u (rv = 0) or v (rv = 1), flat roof, stories, strength, looks. Towers can step in:
// above tierH the footprint shrinks by tierS.
//   style: 0 house, 1 glass curtain wall, 2 office with ribbon windows, 3 parking garage,
//          4 big-box or strip retail, 5 apartments or hotel
struct Bldg { float bu, bv, hu, hv, hw, hr, strength, tierH, tierS, fh; int rv, flat, floors, wall, roof, style, glass, front; uint32_t h; };

// is there a building on this lot (before any damage)? the land: no buildings on water or country roads
HD inline bool lotBuilding(const Town& T, uint32_t seed, int fields, int Li, int Lj, Bldg& B) {
  float rr; if (lotKind(T, Li, Lj, rr) != 2) return false;
  const uint32_t h = thash((uint32_t)Li, (uint32_t)Lj, T.h ^ 0xb5297a4du);
  const float pres = (T.kind == 0 ? 0.55f : 0.9f) * smooth01(1.0f, 0.82f, rr);
  if (hf(h) >= pres) return false;
  const float lu = T.lu, lv = T.lv, u0 = (Li + 0.5f) * lu, v0 = (Lj + 0.5f) * lv;
  if (fields) {
    float x, y; fromTown(T, u0, v0, x, y);
    float sh; if (waterAt(x, y, seed, sh) || sh > 0.3f) return false;
    RoadHit R; roadNear(x, y, seed, R); if (R.d < 0.45f * fminf(lu, lv)) return false;
  }
  B.h = h; B.tierH = 0; B.tierS = 1;
  const float r1 = hf(h * 0x9e3779b1u + 1u), r2 = hf(h * 0x85ebca6bu + 2u), r3 = hf(h * 0xc2b2ae35u + 3u), r4 = hf(h * 0x27d4eb2fu + 4u);
  B.wall = (int)(hf(h * 0x165667b1u + 5u) * 6); B.roof = (int)(hf(h * 0xd3a2646cu + 6u) * 5); B.glass = (int)(hf(h * 0x2545f491u + 7u) * 6);
  B.front = pmod(Lj, 3) == 1 ? 3 : 2;   // the side facing the street
  // what stands here: downtown towers, offices, garages; retail and apartments; houses
  int style = 0;
  if (T.kind == 3) {
    if (rr < 0.22f && r2 < 0.8f) style = 1;
    else if (rr < 0.5f) style = r2 < 0.3f ? 2 : (r2 < 0.5f ? 3 : (r2 < 0.75f ? 1 : 5));
    else if (rr < 0.62f || r4 < 0.1f) style = r2 < 0.6f ? 4 : 5;
  } else if (T.kind == 2) {
    if (rr < 0.36f) style = r2 < 0.45f ? 4 : (r2 < 0.75f ? 2 : 5);
    else if (r4 < 0.06f) style = 4;
  } else if (T.kind == 1 && rr < 0.22f && r4 < 0.4f) style = 4;
  B.style = style; B.flat = style != 0; B.rv = 0;
  if (style == 0) {   // a ranch house: long, low roof, attached garage, front yard toward the street
    B.floors = r1 < (T.kind == 3 ? 0.25f : 0.15f) ? 2 : 1; B.fh = 2.9f;
    const float a = 7.f + 3.f * r2, b = 4.8f + 1.6f * r3;   // long and short half sizes
    B.rv = r1 > 0.85f ? 1 : 0;   // most face the street with the long side
    B.hu = B.rv ? b : a; B.hv = B.rv ? a : b;
    if (B.hu > 0.5f * lu - 2) B.hu = 0.5f * lu - 2; if (B.hv > 0.5f * lv - 4.f) B.hv = 0.5f * lv - 4.f;
    B.hw = B.floors == 1 ? 3.0f : 5.8f;
    B.hr = B.hw + 0.42f * (B.rv ? B.hu : B.hv);
    const float set = 6.f + 3.f * r4;   // front yard
    B.bv = B.front == 3 ? Lj * lv + set + B.hv : (Lj + 1) * lv - set - B.hv;
    B.bu = u0 + (0.5f * lu - B.hu - 1.5f) * (r4 - 0.5f);
    B.strength = 0.75f + 0.5f * r4;
    return true;
  }
  B.bu = u0; B.bv = v0;
  if (style == 1) {   // glass towers downtown; the odd landmark much taller; some step in near the top
    int fl = rr < 0.22f ? 10 + (int)(40 * powf(r1, 2.2f) * (1.2f - rr * 2.f)) : 5 + (int)(10 * r1 * r1);
    if (rr < 0.12f && r1 > 0.96f) fl = 52 + (int)(10 * r3);   // the landmark tower
    B.floors = fl; B.fh = 3.9f; B.hw = B.hr = fl * B.fh + 1.5f;
    B.hu = 0.5f * lu * (0.6f + 0.18f * r2); B.hv = 0.5f * lv * (0.6f + 0.18f * r3);
    if (fl > 20 && r3 < 0.6f) { B.tierH = B.hw * (0.62f + 0.2f * r4); B.tierS = 0.68f + 0.14f * r2; }
    B.strength = 3.f;
  } else if (style == 2) {   // offices with ribbon windows
    B.floors = T.kind == 3 ? 3 + (int)(9 * r1 * r1) : 2 + (int)(3 * r1); B.fh = 3.9f; B.hw = B.hr = B.floors * B.fh + 1.2f;
    B.hu = 0.5f * lu * (0.7f + 0.18f * r2); B.hv = 0.5f * lv * (0.66f + 0.2f * r3);
    B.strength = 2.f;
  } else if (style == 3) {   // parking garage: open decks
    B.floors = 3 + (int)(4 * r1); B.fh = 3.0f; B.hw = B.hr = B.floors * B.fh + 1.1f;
    B.hu = 0.5f * lu * 0.86f; B.hv = 0.5f * lv * 0.82f;
    B.strength = 3.f;
  } else if (style == 4) {   // big-box store or strip center: one tall story, a parking lot in front
    B.floors = 1; B.fh = 6.f + 1.5f * r1; B.hw = B.hr = B.fh;
    B.hu = 0.5f * lu * (0.78f + 0.12f * r2); B.hv = 0.5f * lv * (0.42f + 0.14f * r3);
    B.bv = B.front == 3 ? (Lj + 1) * lv - 2.5f - B.hv : Lj * lv + 2.5f + B.hv;   // at the back of the lot
    B.strength = 1.f + 0.3f * r4;
  } else {                   // apartments and hotels
    B.floors = T.kind == 3 ? 3 + (int)(8 * r1 * r1) : 2 + (int)(2 * r1); B.fh = 3.2f; B.hw = B.hr = B.floors * B.fh + 1.f;
    B.hu = 0.5f * lu * (0.62f + 0.2f * r2); B.hv = 0.5f * lv * (0.5f + 0.2f * r3);
    B.strength = 1.4f + 0.3f * r4;
  }
  return true;
}

// index of a lot in the building state array (-1: none)
HD inline long lotIndex(const LandView& L, int ti, int tj, const Town& T, int Li, int Lj) {
  const int a = ti - L.TI0, b = tj - L.TJ0;
  if (a < 0 || b < 0 || a >= L.TNW || b >= L.TNH) return -1;
  const int base = L.tbase[(long)b * L.TNW + a]; if (base < 0) return -1;
  if (Li < -T.n || Lj < -T.n || Li >= T.n || Lj >= T.n) return -1;
  return base + (long)(Lj + T.n) * (2 * T.n) + (Li + T.n);
}
HD inline unsigned char lotState(const LandView& L, int ti, int tj, const Town& T, int Li, int Lj) {
  const long e = lotIndex(L, ti, tj, T, Li, Lj); return e < 0 ? 0 : L.bst[e];
}

// the building as it stands now: torn-off roof (walls only), or a low heap of rubble
HD inline void damaged(Bldg& B, unsigned char s) {
  if (s == 2) { if (!B.flat) B.hr = B.hw; }
  else if (s == 3) {
    B.tierH = 0;
    if (B.flat && B.floors > 3) { B.hw = B.hr = B.hw * (0.35f + 0.3f * hf(B.h * 31u + 9u)); }
    else { B.hw = B.hr = 1.0f + 1.4f * hf(B.h * 31u + 9u); B.hu *= 1.15f; B.hv *= 1.15f; }
  }
}

// ---------------------------------------------------------- ray tracing ----
// ray (town frame origin ou, ov, oz; direction du, dv, dz) into the building's convex shape:
// a box with a gable roof. Returns the entry distance and the plane it came in through
// (0 +u, 1 -u, 2 +v, 3 -v, 4/5 the two roof slopes or the flat top)
HD inline bool bldgHit(const Bldg& B, float ou, float ov, float oz, float du, float dv, float dz, float tmax, float& t, int& face) {
  float tin = 0, tout = tmax; face = -1;
  // plane: nu*u + nv*v + nz*z <= d
  const float k = B.rv ? (B.hr - B.hw) / B.hu : (B.hr - B.hw) / B.hv;
  float pl[6][4] = { { 1, 0, 0, B.bu + B.hu }, { -1, 0, 0, -(B.bu - B.hu) }, { 0, 1, 0, B.bv + B.hv }, { 0, -1, 0, -(B.bv - B.hv) },
                     { 0, 0, 1, B.hr }, { 0, 0, 1, B.hr } };
  if (B.rv) { pl[4][0] = k; pl[4][3] += k * B.bu; pl[5][0] = -k; pl[5][3] -= k * B.bu; }
  else { pl[4][1] = k; pl[4][3] += k * B.bv; pl[5][1] = -k; pl[5][3] -= k * B.bv; }
  for (int p = 0; p < 6; p++) {
    const float den = pl[p][0] * du + pl[p][1] * dv + pl[p][2] * dz, num = pl[p][3] - (pl[p][0] * ou + pl[p][1] * ov + pl[p][2] * oz);
    if (fabsf(den) < 1e-12f) { if (num < 0) return false; continue; }
    const float tt = num / den;
    if (den < 0) { if (tt > tin) { tin = tt; face = p; } } else if (tt < tout) tout = tt;
    if (tin > tout) return false;
  }
  if (face < 0) return false;   // the ray starts inside
  t = tin; return true;
}

HD inline void wallColor(int w, float& r, float& g, float& b) {   // houses: brick, stone and siding
  const float c[6][3] = { { 142, 82, 64 }, { 162, 126, 98 }, { 198, 186, 162 }, { 152, 156, 154 }, { 208, 206, 198 }, { 174, 164, 146 } };
  r = c[w][0]; g = c[w][1]; b = c[w][2];
}
HD inline void roofColor(int w, float& r, float& g, float& b) {   // asphalt shingles
  const float c[5][3] = { { 58, 59, 62 }, { 100, 92, 82 }, { 88, 72, 60 }, { 82, 86, 92 }, { 46, 46, 48 } };
  r = c[w][0]; g = c[w][1]; b = c[w][2];
}
HD inline void glassColor(int w, float& r, float& g, float& b) {   // tinted curtain walls
  const float c[6][3] = { { 52, 86, 118 }, { 52, 98, 104 }, { 118, 128, 138 }, { 38, 46, 56 }, { 84, 74, 64 }, { 66, 98, 90 } };
  r = c[w][0]; g = c[w][1]; b = c[w][2];
}
HD inline void panelColor(int w, float& r, float& g, float& b) {   // precast, metal and stucco panels
  const float c[6][3] = { { 204, 202, 196 }, { 178, 178, 174 }, { 212, 204, 188 }, { 150, 152, 156 }, { 190, 180, 160 }, { 120, 124, 130 } };
  r = c[w][0]; g = c[w][1]; b = c[w][2];
}

// parked cars on a lot: stalls 2.6 m wide in double rows with 7 m aisles; (a, b) along and across the rows
HD inline bool carAt(float a, float b, uint32_t h, float pw, float& r, float& g, float& bl) {
  if (pw > 1.5f) return false;
  const float pb = b - 18.f * floorf(b / 18.f);
  if (pb > 5.5f && pb < 12.5f) return false;   // the aisle
  const float pa = a - 2.6f * floorf(a / 2.6f), sb = pb < 5.5f ? pb : pb - 12.5f;
  const uint32_t q = thash((uint32_t)(int)floorf(a / 2.6f), (uint32_t)(int)floorf(b / 9.f), h);
  if (hf(q) > 0.6f || fabsf(pa - 1.3f) > 0.9f || fabsf(sb - 2.75f) > 2.25f) return false;
  const float k = hf(q * 3u + 1u);
  const float pal[7][3] = { { 214, 214, 210 }, { 160, 164, 168 }, { 36, 38, 42 }, { 104, 108, 112 }, { 150, 40, 36 }, { 46, 70, 120 }, { 96, 30, 34 } };
  const int ci = (int)(k * 7); r = pal[ci][0]; g = pal[ci][1]; bl = pal[ci][2];
  if (fabsf(sb - 2.75f) < 0.9f && fabsf(pa - 1.3f) < 0.7f) { r = 0.55f * r + 20; g = 0.55f * g + 24; bl = 0.55f * bl + 30; }   // windshield and roof
  return true;
}

// shade a building hit: (u, v, z) in the town frame, face, state, pixel size pw (m), ray direction (rx, ry, rz)
HD inline void shadeBldg(const Town& T, const Bldg& B, unsigned char st, int face, float u, float v, float z, float pw,
                         float rx, float ry, float rz, float& cr, float& cg, float& cb) {
  float nx, ny, nz;   // world normal
  if (face < 4) {
    const float su = face == 0 ? 1.f : (face == 1 ? -1.f : 0.f), sv = face == 2 ? 1.f : (face == 3 ? -1.f : 0.f);
    nx = T.ca * su - T.sa * sv; ny = T.sa * su + T.ca * sv; nz = 0;
  } else {
    const float k = B.rv ? (B.hr - B.hw) / B.hu : (B.hr - B.hw) / B.hv, s = face == 4 ? k : -k;
    const float su = B.rv ? s : 0.f, sv = B.rv ? 0.f : s;
    nx = T.ca * su - T.sa * sv; ny = T.sa * su + T.ca * sv; nz = 1;
    const float il = 1 / sqrtf(nx * nx + ny * ny + nz * nz); nx *= il; ny *= il; nz *= il;
  }
  const float sun = fmaxf(0.f, 0.52f * nx - 0.45f * ny + 0.72f * nz), sky = 0.5f + 0.5f * nz;
  const float cosv = fabsf(nx * rx + ny * ry + nz * rz), fres = 0.1f + 0.7f * (1 - cosv) * (1 - cosv) * (1 - cosv);
  float r, g, b; bool mirror = false;   // glass: mostly reflected sky, not lit
  const uint32_t hs = B.h;
  if (st == 3) {   // rubble: splintered wood, bits of wall and roof, insulation
    const uint32_t q = thash((uint32_t)(int)floorf(u * 2.f), (uint32_t)(int)floorf(v * 2.f), hs ^ (uint32_t)(int)floorf(z * 2.f));
    const float s = hf(q);
    if (s < 0.4f) { r = 112; g = 92; b = 70; } else if (s < 0.6f) { if (B.style) panelColor(B.wall, r, g, b); else wallColor(B.wall, r, g, b); }
    else if (s < 0.9f) roofColor(B.roof, r, g, b); else { r = 170; g = 160; b = 136; }
    const float d = 0.6f + 0.5f * hf(q * 7u + 1u); r *= d; g *= d; b *= d;
  } else if (face >= 4) {
    if (B.flat) {   // flat roofs: white membrane, a darker tower top, or the top deck of a garage
      const float n = vnoise2(u / 3.f, v / 3.f, hs);
      if (B.style == 3) { r = 80 + 10 * n; g = 82 + 10 * n; b = 84 + 10 * n; float c1, c2, c3; if (carAt(u, v, hs, pw, c1, c2, c3)) { r = c1; g = c2; b = c3; } }
      else if (B.style == 1) { r = 96 + 18 * n; g = 98 + 18 * n; b = 100 + 18 * n; }
      else { r = 198 + 14 * n; g = 198 + 14 * n; b = 192 + 14 * n; }
      const float ed = fminf(B.hu - fabsf(u - B.bu), B.hv - fabsf(v - B.bv));   // the parapet around the edge
      if (ed < 0.6f) { r *= 0.7f; g *= 0.7f; b *= 0.7f; }
      else if (B.style != 3 && pw < 3 && hf(thash((uint32_t)(int)floorf((u - B.bu) / 6.f), (uint32_t)(int)floorf((v - B.bv) / 6.f), hs)) > 0.9f) { r = 150; g = 152; b = 150; }   // rooftop units
      if (st == 2) { const float q = vnoise2(u / 2.f, v / 2.f, hs ^ 9u); if (q < 0.5f) { r = 110 + 30 * q; g = 100 + 26 * q; b = 88 + 20 * q; } }   // membrane peeled off: deck and insulation
    } else if (st == 2) {   // roof torn off: the rooms seen from above, walls and splinters
      const float a = fminf(fabsf(u - B.bu + B.hu), fabsf(B.bu + B.hu - u)), c = fminf(fabsf(v - B.bv + B.hv), fabsf(B.bv + B.hv - v));
      const float wall = fminf(a, c) < 0.3f || fabsf(fmodf(fabsf(u - B.bu) + 0.15f, 4.f)) < 0.3f || fabsf(fmodf(fabsf(v - B.bv) + 0.15f, 3.6f)) < 0.3f ? 1.f : 0.f;
      const float n = hf(thash((uint32_t)(int)floorf(u * 3), (uint32_t)(int)floorf(v * 3), hs));
      r = 72 + 60 * wall + 20 * n; g = 60 + 52 * wall + 16 * n; b = 50 + 44 * wall + 12 * n;
    } else {   // shingles in rows down the slope
      roofColor(B.roof, r, g, b);
      const float along = B.rv ? fabsf(u - B.bu) : fabsf(v - B.bv), row = along / 0.38f;
      const float cv = smooth01(1.2f, 0.4f, pw / 0.38f);
      const float rw = 0.88f + 0.12f * (row - floorf(row));
      const float n = 0.92f + 0.16f * vnoise2(u / 1.5f, v / 1.5f, hs);
      const float m = (1 + cv * (rw - 1)) * n; r *= m; g *= m; b *= m;
    }
  } else {   // walls
    const float s = face < 2 ? v - (B.bv - B.hv) : u - (B.bu - B.hu), len = face < 2 ? 2 * B.hv : 2 * B.hu;
    const int fl = (int)floorf(z / B.fh); const float zf = z - fl * B.fh;
    float gr, gg, gb; glassColor(B.glass, gr, gg, gb);
    float gr0, gg0, gb0; glassColor(B.glass, gr0, gg0, gb0);
    gr = gr0; gg = gg0; gb = gb0;
    const float skr = 150, skg = 156, skb = 164;   // the overcast sky they reflect
    // what the glass reflects: looking down, mostly the ground and the buildings around (dark), the sky at grazing angles
    const float pane = hf(thash((uint32_t)(int)floorf(s / 1.5f), (uint32_t)fl, hs ^ 0x77u));
    gr = gr * 0.55f + 22 + 10 * pane; gg = gg * 0.55f + 26 + 10 * pane; gb = gb * 0.55f + 26 + 10 * pane;
    const bool broken = st == 2 && pane < 0.3f;   // blown-out panes
    if (broken) { gr = 48; gg = 44; gb = 40; }
    else { const float f = fres * (0.6f + 0.4f * pane); gr += f * (skr - gr); gg += f * (skg - gg); gb += f * (skb - gb); }
    const float mull = smooth01(0.6f, 0.15f, pw);   // mullions and floor lines only up close
    if (B.style == 1) {          // curtain wall: glass, thin mullions every 1.5 m, a spandrel at each floor
      r = gr; g = gg; b = gb; mirror = !broken;
      const float ms = s - 1.5f * floorf(s / 1.5f);
      if (ms < 0.08f || zf < 0.7f) { const float m = 1 - 0.18f * (zf < 0.7f ? 1.f : mull); r *= m; g *= m; b *= m; }
    } else if (B.style == 2) {   // ribbon windows between panel bands
      panelColor(B.wall, r, g, b);
      const bool win = fl < B.floors && zf > 1.1f && zf < 3.2f;
      const float cov = smooth01(2.5f, 1.0f, pw);
      const float a = win ? cov : (1 - cov) * 0.5f;
      r += a * (gr - r); g += a * (gg - g); b += a * (gb - b);
      if (win && s - 1.5f * floorf(s / 1.5f) < 0.08f) { r *= 1 - 0.15f * mull; g *= 1 - 0.15f * mull; b *= 1 - 0.15f * mull; }
    } else if (B.style == 3) {   // garage: concrete slabs, open decks, columns every 8.5 m
      r = 172; g = 170; b = 162;
      const bool open = fl < B.floors && zf > 1.1f && zf < 2.6f && s - 8.5f * floorf(s / 8.5f) > 0.7f;
      const float cov = smooth01(1.5f, 0.6f, pw), a = open ? 0.85f * cov : (1 - cov) * 0.4f;
      r += a * (40 - r); g += a * (40 - g); b += a * (44 - b);
    } else if (B.style == 4) {   // retail: stucco, a colored band along the top, storefront glass on the front
      r = 200; g = 186; b = 158; if (B.wall >= 3) { r = 176; g = 172; b = 162; }
      if (z > B.hw - 1.2f) { const float k = hf(hs * 13u + 5u); if (k < 0.3f) { r = 150; g = 42; b = 38; } else if (k < 0.55f) { r = 40; g = 70; b = 130; } else { r *= 0.7f; g *= 0.7f; b *= 0.7f; } }
      else if (face == B.front && z < 3.2f && s - 9.f * floorf(s / 9.f) > 1.2f) { r = gr; g = gg; b = gb; mirror = !broken; }
    } else if (B.style == 5) {   // apartments: punched windows on a panel grid
      panelColor(B.wall, r, g, b);
      const float bay = 3.2f, cb_ = s - bay * floorf(s / bay);
      const bool win = fl < B.floors && zf > 0.9f && zf < 2.5f && fabsf(cb_ - 0.5f * bay) < 0.8f;
      const float cov = smooth01(1.8f, 0.6f, pw), a = win ? cov : (1 - cov) * 0.3f;
      r += a * (gr - r); g += a * (gg - g); b += a * (gb - b);
    } else {                     // house: brick or siding, windows, a front door and a garage door
      wallColor(B.wall, r, g, b);
      const float bay = 4.f, sb = s - 0.5f * (len - bay * floorf(len / bay)), cb_ = sb - bay * floorf(sb / bay);
      const bool front = face == B.front;
      const bool gar = front && !B.rv && s > len - 6.8f && s < len - 1.2f && z < 2.4f;
      const bool door = front && fabsf(s - 0.42f * len) < 0.5f && z < 2.1f;
      const bool win = !gar && fl < B.floors && zf > 0.9f && zf < 2.2f && fabsf(cb_ - 0.5f * bay) < 0.9f && sb > 0 && sb < len - 0.3f && z < B.hw;
      const float cov = smooth01(1.8f, 0.6f, pw);
      if (gar) { const float m = 1 - 0.1f * mull * (fmodf(z, 0.55f) < 0.06f ? 1.f : 0.f); r = 206 * m; g = 204 * m; b = 196 * m; }
      else if (door) { r += cov * (70 - r); g += cov * (56 - g); b += cov * (46 - b); }
      else { const float a = win ? cov : (1 - cov) * 0.15f; r += a * (gr - r); g += a * (gg - g); b += a * (gb - b); }
      if (z > B.hw) { r *= 0.95f; g *= 0.95f; b *= 0.95f; }   // gable end
    }
  }
  const float ao = 0.72f + 0.28f * smooth01(0.f, 3.f, z);
  if (mirror) { const float l = (0.85f + 0.25f * sun) * ao; cr = r * l; cg = g * l; cb = b * l; return; }
  const float lit = (0.6f * sky + 0.62f * sun) * ao * 1.08f;
  cr = r * lit; cg = g * lit; cb = b * lit;
}

// the nearest hit on a building, with its upper tier if it has one; Bh: the part that was hit
HD inline bool bldgTrace(const Bldg& B, float ou, float ov, float oz, float du, float dv, float dz, float tmax, float& t, int& face, Bldg& Bh) {
  if (B.tierH <= 0) { Bh = B; return bldgHit(B, ou, ov, oz, du, dv, dz, tmax, t, face); }
  Bldg lo = B; lo.hw = lo.hr = B.tierH;
  Bldg up = B; up.hu *= B.tierS; up.hv *= B.tierS;
  float t1, t2; int f1, f2;
  const bool h1 = bldgHit(lo, ou, ov, oz, du, dv, dz, tmax, t1, f1), h2 = bldgHit(up, ou, ov, oz, du, dv, dz, tmax, t2, f2);
  if (!h1 && !h2) return false;
  if (h1 && (!h2 || t1 <= t2)) { t = t1; face = f1; Bh = lo; } else { t = t2; face = f2; Bh = up; }
  return true;
}

// A building as it is now (B0: as built, s: its state), damage under way included: a roof peeling off
// from the windward edge (the line moves downwind across it in BPEEL seconds), a destroyed building
// coming down (BCOLL seconds). Ray in the town frame; (rx, ry, rz): the ray direction in the world.
HD inline bool bldgNow(const LandView& L, const Town& T, long e, unsigned char s, const Bldg& B0, float ou, float ov, float oz,
                       float du, float dv, float dz, float tb, float pang, float rx, float ry, float rz, float& th, float& cr, float& cg, float& cb) {
  float tau = 1e30f; unsigned char from = 1;
  if (L.btm && e >= 0) { tau = L.tnow - L.btm[e]; from = L.bfrom[e]; if (tau < 0) tau = 1e30f; }
  int face; Bldg Bh;
  if (s == 2 && tau < BPEEL && from == 1) {
    if (!bldgTrace(B0, ou, ov, oz, du, dv, dz, tb, th, face, Bh)) return false;
    const float hu = ou + th * du, hv = ov + th * dv, hz = oz + th * dz, f = tau / BPEEL;
    const float wd = L.bdir[e], wx = cosf(wd), wy = sinf(wd), wu = T.ca * wx + T.sa * wy, wv = -T.sa * wx + T.ca * wy;
    const float sc = ((hu - B0.bu) * wu + (hv - B0.bv) * wv) / fmaxf(B0.hu * fabsf(wu) + B0.hv * fabsf(wv), 1e-3f), line = -1 + 2 * f;
    const bool roof = face >= 4;
    if (roof && sc < line) {   // gone here already: what is under the roof
      Bldg B2 = B0; damaged(B2, 2);
      if (!bldgTrace(B2, ou, ov, oz, du, dv, dz, tb, th, face, Bh)) return false;
      shadeBldg(T, Bh, 2, face, ou + th * du, ov + th * dv, oz + th * dz, th * pang, rx, ry, rz, cr, cg, cb);
      return true;
    }
    shadeBldg(T, Bh, roof ? 1 : (f > 0.4f ? 2 : 1), face, hu, hv, hz, th * pang, rx, ry, rz, cr, cg, cb);
    if (roof && sc < line + 0.15f) {   // the torn edge: shingles lifting, the deck showing through
      const float q = hf(thash((uint32_t)(int)floorf(hu * 1.5f), (uint32_t)(int)floorf(hv * 1.5f), B0.h ^ 0x77u));
      const float m = q < 0.5f ? 0.55f : 1.25f; cr *= m; cg *= m; cb *= m;
    }
    return true;
  }
  if (s == 3 && tau < BCOLL) {
    Bldg Bp = B0; damaged(Bp, from); Bldg B3 = B0; damaged(B3, 3);
    const float k = (tau / BCOLL) * (tau / BCOLL);
    Bldg Bc = Bp;
    Bc.hw = Bp.hw + k * (B3.hw - Bp.hw); Bc.hr = Bp.hr + k * (B3.hr - Bp.hr);
    Bc.hu = Bp.hu + k * (B3.hu - Bp.hu); Bc.hv = Bp.hv + k * (B3.hv - Bp.hv);
    if (Bp.tierH > 0) Bc.tierH = Bp.tierH * Bc.hw / Bp.hw;
    if (!bldgTrace(Bc, ou, ov, oz, du, dv, dz, tb, th, face, Bh)) return false;
    shadeBldg(T, Bh, k < 0.45f ? from : 3, face, ou + th * du, ov + th * dv, oz + th * dz, th * pang, rx, ry, rz, cr, cg, cb);
    if (k >= 0.45f) { const float d = 1.f - 0.25f * (1 - k); cr *= d; cg *= d; cb *= d; }
    return true;
  }
  Bldg Bd = B0; damaged(Bd, s);
  if (!bldgTrace(Bd, ou, ov, oz, du, dv, dz, tb, th, face, Bh)) return false;
  shadeBldg(T, Bh, s, face, ou + th * du, ov + th * dv, oz + th * dz, th * pang, rx, ry, rz, cr, cg, cb);
  return true;
}

// nearest building along the ray (ground-fixed origin O, unit direction D) closer than tmax
HD inline float traceBuildings(const LandView& L, float ox, float oy, float oz, float dx, float dy, float dz, float tmax, float pang,
                               float& cr, float& cg, float& cb) {
  if (!L.city || dz > -1e-4f) return tmax;
  float tE = oz > L.hmax ? (L.hmax - oz) / dz : 0.f; const float tX = fminf(-oz / dz, tmax);
  if (tE >= tX) return tmax;
  const float TC = L.TC;
  // walk the town cells along the ray
  int ti = (int)floorf((ox + tE * dx) / TC), tj = (int)floorf((oy + tE * dy) / TC);
  const int sxs = dx > 0 ? 1 : -1, sys = dy > 0 ? 1 : -1;
  const float tdx = fabsf(dx) > 1e-9f ? TC / fabsf(dx) : 1e30f, tdy = fabsf(dy) > 1e-9f ? TC / fabsf(dy) : 1e30f;
  float tmx = fabsf(dx) > 1e-9f ? ((ti + (dx > 0 ? 1 : 0)) * TC - ox) / dx : 1e30f;
  float tmy = fabsf(dy) > 1e-9f ? ((tj + (dy > 0 ? 1 : 0)) * TC - oy) / dy : 1e30f;
  for (int it = 0; it < 64; it++) {
    const float tcx = fminf(fminf(tmx, tmy), tX);
    Town T;
    const int a = ti - L.TI0, b = tj - L.TJ0;
    if (a >= 0 && b >= 0 && a < L.TNW && b < L.TNH && L.tbase[(long)b * L.TNW + a] >= 0 && townAt(TC, L.seed, ti, tj, T)) {
      // the part of the ray over the town's circle
      float ou, ov; toTown(T, ox, oy, ou, ov); const float du = T.ca * dx + T.sa * dy, dv = -T.sa * dx + T.ca * dy;
      const float Rc = 1.25f * T.R, A = du * du + dv * dv, Bq = ou * du + ov * dv, C = ou * ou + ov * ov - Rc * Rc, disc = Bq * Bq - A * C;
      if (disc > 0 && A > 1e-12f) {
        const float sq = sqrtf(disc);
        const float ta = fmaxf(tE, (-Bq - sq) / A), tb = fminf(tX, (-Bq + sq) / A);
        if (ta < tb) {   // walk the lots
          const float pu = ou + (ta + 1e-3f) * du, pv = ov + (ta + 1e-3f) * dv;
          int Li = (int)floorf(pu / T.lu), Lj = (int)floorf(pv / T.lv);
          const int su = du > 0 ? 1 : -1, sv = dv > 0 ? 1 : -1;
          const float tdu = fabsf(du) > 1e-9f ? T.lu / fabsf(du) : 1e30f, tdv = fabsf(dv) > 1e-9f ? T.lv / fabsf(dv) : 1e30f;
          float tmu = fabsf(du) > 1e-9f ? ((Li + (du > 0 ? 1 : 0)) * T.lu - ou) / du : 1e30f;
          float tmv = fabsf(dv) > 1e-9f ? ((Lj + (dv > 0 ? 1 : 0)) * T.lv - ov) / dv : 1e30f;
          for (int k = 0; k < 512; k++) {
            const unsigned char s = lotState(L, ti, tj, T, Li, Lj);
            Bldg Bd;
            if (s && lotBuilding(T, L.seed, L.fields, Li, Lj, Bd)) {
              float th;
              if (bldgNow(L, T, lotIndex(L, ti, tj, T, Li, Lj), s, Bd, ou, ov, oz, du, dv, dz, tb, pang, dx, dy, dz, th, cr, cg, cb)) return th;
            }
            const float tn = fminf(tmu, tmv);
            if (tn >= tb) break;
            if (tmu < tmv) { Li += su; tmu += tdu; } else { Lj += sv; tmv += tdv; }
          }
        }
      }
    }
    if (tcx >= tX) break;
    if (tmx < tmy) { ti += sxs; tmx += tdx; } else { tj += sys; tmy += tdy; }
  }
  return tmax;
}

// ------------------------------------------------------------ the ground ----
// Smooth noise in octaves from wl0 down to wlMin, each one faded out as it gets smaller than about
// three pixels (pw: pixel size in m), so the texture never turns into grain or shimmers as the
// camera moves. Octaves are turned against each other to hide the lattice. About -0.5..0.5.
HD inline float aaNoise(float x, float y, float pw, float wl0, float wlMin, float gain, uint32_t sd) {
  const float cr[6] = { 1.f, 0.8090f, 0.3090f, -0.3090f, -0.8090f, 0.5878f }, sr[6] = { 0.f, 0.5878f, 0.9511f, 0.9511f, 0.5878f, -0.8090f };
  float s = 0, a = 1, wl = wl0;
  for (int o = 0; o < 10 && wl >= wlMin; o++) {
    const float f = smooth01(0.7f, 0.3f, pw / wl);
    if (f <= 0) break;
    const float c = cr[o % 6], sn = sr[o % 6], X = (c * x - sn * y) / wl, Y = (sn * x + c * y) / wl;
    s += a * f * (vnoise2(X + 17.3f * o, Y - 9.1f * o, sd + 7919u * (uint32_t)o) - 0.5f);
    a *= gain; wl *= 0.5f;
  }
  return s;
}

// grass: drier and lusher stretches (~400 m), patches and clumps down to ~0.3 m in both
// brightness and color, a few worn spots of bare soil
HD inline void grassColor(float x, float y, float pw, uint32_t sd, float& r, float& g, float& b) {
  const float f1 = vnoise2(x / 420.f, y / 420.f, sd ^ 0x1234u);
  const float clump = aaNoise(x, y, pw, 48.f, 0.3f, 0.62f, sd ^ 0x5678u);   // light and shade
  const float hue = aaNoise(x, y, pw, 16.f, 0.4f, 0.58f, sd ^ 0x2468u);     // lush or dry
  const float fine = aaNoise(x * 0.6f, y * 2.2f, pw * 0.6f, 2.5f, 0.25f, 0.7f, sd ^ 0x1717u);   // tufts, combed one way
  float dry = 0.15f + 0.6f * smooth01(0.5f, 0.9f, f1) + 0.55f * hue; dry = dry < 0 ? 0.f : (dry > 1 ? 1.f : dry);
  const float bright = 0.92f + 0.32f * clump + 0.22f * fine;
  r = (62 + 40 * dry) * bright; g = (84 + 14 * dry) * bright; b = (46 + 14 * dry) * bright;
  const float worn = vnoise2(x / 23.f + 3.1f, y / 23.f - 7.7f, sd ^ 0x7531u);   // bare, trampled spots
  if (worn > 0.82f) { const float a = 0.55f * smooth01(0.82f, 0.95f, worn) * (0.8f + 0.4f * aaNoise(x, y, pw, 3.f, 0.3f, 0.6f, sd ^ 0x8642u));
    r += a * (104 - r); g += a * (90 - g); b += a * (66 - b); }
}

// ------------------------------------------------------------ road paint ----
// a painted stripe at distance c from the middle of the road (m: distance of the point), half width w,
// with pixel size pw: coverage 0..1 (thin lines fade instead of breaking up far away)
HD inline float stripe(float m, float c, float w, float pw) {
  const float h = fmaxf(w, 0.5f * pw);
  return fminf(1.f, w / h) * fminf(fmaxf((h - fabsf(m - c)) / fmaxf(pw, 1e-3f) + 0.5f, 0.f), 1.f);
}
// dashes along a road: on for 'on' meters of every 'period' (their average far away)
HD inline float dashes(float al, float on, float period, float pw) {
  const float p = al - period * floorf(al / period), sharp = p < on ? 1.f : 0.f;
  const float f = smooth01(0.15f * period, 0.05f * period, pw);
  return f * sharp + (1 - f) * on / period;
}
// asphalt: fine grain, darker patches of newer asphalt, thin cracks when seen close up (tone ~1)
HD inline void asphalt(float x, float y, float pw, uint32_t sd, float tone, float& r, float& g, float& b) {
  float v = tone * (1.f + 0.3f * aaNoise(x, y, pw, 8.f, 0.12f, 0.65f, sd ^ 0xa5a5u));
  const float pt = vnoise2(x / 11.f + 0.3f, y / 7.f - 0.6f, sd ^ 0xb6b6u);
  v *= 1 - 0.25f * smooth01(0.76f, 0.79f, pt);
  if (pw < 0.4f) {
    const float d = fabsf(2 * vnoise2(x / 3.2f, y / 3.2f, sd ^ 0xc7c7u) - 1) * 1.1f;
    const float msk = smooth01(0.45f, 0.6f, vnoise2(x / 9.f, y / 9.f, sd ^ 0xd8d8u));
    const float a = msk * fminf(1.f, 0.05f / fmaxf(pw, 0.01f)) * smooth01(0.025f + 0.5f * pw, 0.f, d);
    v *= 1 - 0.32f * a;
  }
  r = v * 62; g = v * 64; b = v * 67;
}
HD inline void mixc(float a, float cr, float cg, float cb, float& r, float& g, float& b) { r += a * (cr - r); g += a * (cg - g); b += a * (cb - b); }

// a country road over the ground color in r, g, b (R from roadNear at this point)
//   gravel: two packed wheel tracks, loose stones, sometimes grass down the middle, dust on the grass beside it
//   paved:  asphalt, double yellow center line (dashed where passing is allowed), white edge lines,
//           a gravel shoulder and a damp grassy ditch
//   highway: two carriageways around a grass median, yellow inner and white outer edge lines, dashed lane line
HD inline void paintRoad(const RoadHit& R, float x, float y, float pw, uint32_t sd, float& r, float& g, float& b) {
  if (R.kind < 0) return;
  const float m = R.mid, al = R.al, aa = 0.5f * pw;
  const uint32_t rh = thash((uint32_t)R.i, (uint32_t)R.ax, sd ^ 0x9191u);
  if (R.kind == 0) {
    if (R.d > 1.4f + aa) return;
    const float st = 1.f + 0.45f * aaNoise(x, y, pw, 1.6f, 0.05f, 0.7f, sd ^ 0x6161u);
    float gr = 142 * st, gg = 128 * st, gb = 106 * st;
    const float rut = stripe(m, 0.85f, 0.3f, pw);
    mixc(0.5f * rut, 116, 104, 86, gr, gg, gb);
    if (hf(rh) < 0.4f) mixc(0.65f * stripe(m, 0.f, 0.32f, pw) * (0.6f + 0.4f * aaNoise(x, y, pw, 2.f, 0.2f, 0.6f, rh)), 92, 104, 60, gr, gg, gb);
    const float cov = smooth01(aa, -aa, R.d), dust = R.d > 0 ? 0.35f * (1 - R.d / 1.4f) : 0.f;
    mixc(fmaxf(cov, dust), gr, gg, gb, r, g, b);
    return;
  }
  const float hw = R.hw;
  if (R.d > 0) {   // beside the road
    if (R.d < 1.f + aa) {
      const float st = 1.f + 0.4f * aaNoise(x, y, pw, 1.2f, 0.05f, 0.7f, sd ^ 0x6262u);
      mixc(0.85f * smooth01(1.f + aa, 1.f - aa, R.d), 134 * st, 124 * st, 104 * st, r, g, b);
    } else if (R.d < 7.f) { const float dch = 1 - 0.15f * sinf(3.14159f * (R.d - 1.f) / 6.f); r *= dch; g *= dch * 1.02f; b *= dch; }
  }
  float cov = smooth01(aa, -aa, R.d);
  if (R.kind == 2 && m < 10.f) {   // the median: grass in a shallow swale
    if (m < 9.f) { const float dch = 1 - 0.14f * sinf(3.14159f * m / 9.f * 0.5f + 1.5708f); r *= dch; g *= dch * 1.02f; b *= dch; }
    cov *= smooth01(9.f - aa, 9.f + aa, m);
  }
  if (cov <= 0) return;
  float ar, ag, ab; asphalt(x, y, pw, sd, (R.kind == 2 ? 1.02f : 0.95f) * (0.92f + 0.16f * hf(rh * 3u + 1u)), ar, ag, ab);
  const float yr = 190, yg = 156, yb = 60, wr = 212, wg = 212, wb = 204;
  if (R.kind == 2) {
    if (m > 17.6f) { ar *= 1.08f; ag *= 1.08f; ab *= 1.08f; }   // the outer shoulder
    mixc(0.08f * (stripe(m, 12.05f, 0.45f, pw) + stripe(m, 15.75f, 0.45f, pw)), 40, 40, 42, ar, ag, ab);   // oil down the middle of each lane
    mixc(0.9f * stripe(m, 9.35f, 0.08f, pw), yr, yg, yb, ar, ag, ab);
    mixc(0.9f * stripe(m, 13.9f, 0.08f, pw) * dashes(al, 3.f, 12.f, pw), wr, wg, wb, ar, ag, ab);
    mixc(0.9f * stripe(m, 17.6f, 0.08f, pw), wr, wg, wb, ar, ag, ab);
  } else {
    mixc(0.05f * (stripe(m, 1.f, 0.4f, pw) + stripe(m, 2.6f, 0.4f, pw)), 120, 120, 120, ar, ag, ab);   // polished wheel tracks
    const bool pass = hf(thash((uint32_t)R.i, (uint32_t)(int)floorf(al / 400.f), sd ^ 0x5a5au)) < 0.4f;   // passing zones
    mixc(0.85f * stripe(m, 0.13f, 0.05f, pw) * (pass ? dashes(al, 3.f, 12.f, pw) : 1.f), yr, yg, yb, ar, ag, ab);
    mixc(0.85f * stripe(m, hw - 0.3f, 0.06f, pw), wr, wg, wb, ar, ag, ab);
  }
  mixc(cov, ar, ag, ab, r, g, b);
}

// the countryside (fields, water, roads) at (x, y) over the grass color already in r, g, b.
// cosv: how steeply the view looks down (for the sky reflected on the water)
HD inline void landColor(const LandView& L, float x, float y, float pw, float cosv, float& r, float& g, float& b) {
  const uint32_t sd = L.seed;
  FieldHit F; fieldAt(x, y, sd, F);
  const float edgeGrass = smooth01(2.5f, 1.2f, F.edge);   // a grassy strip along every field edge
  const float tone = (0.88f + 0.2f * hf(F.id * 0x9e3779b1u + 5u)) * (0.92f + 0.16f * vnoise2(x / 90.f, y / 90.f, F.id));   // each field its own shade
  const float rc = F.rowsY ? y : x;   // rows run along x or y
  float fr = r, fg = g, fb = b;
  if (F.crop == 1) {          // wheat: golden, fine rows, tramlines
    const float ripe = hf(F.id * 0x85ebca6bu + 9u);   // from green-gold to ripe
    fr = (132 + 30 * ripe) * tone; fg = (128 + 12 * ripe) * tone; fb = (72 + 8 * ripe) * tone;
    const float row = 0.5f + 0.5f * sinf(rc * 25.1f), c = smooth01(0.15f, 0.06f, pw);
    const float tram = fabsf(fmodf(fabsf(F.rowsY ? x : y), 24.f) - 12.f) < 0.35f ? 1.f : 0.f;
    const float m = 1 - 0.12f * c * row - 0.25f * tram * smooth01(0.7f, 0.3f, pw); fr *= m; fg *= m; fb *= m;
  } else if (F.crop == 2) {   // corn: green rows over dark soil
    const float row = 0.5f + 0.5f * sinf(rc * 8.38f), c = smooth01(0.45f, 0.18f, pw);
    const float s = 0.62f + c * 0.38f * (row - 0.5f) * 2.f;
    fr = (58 + 18 * (1 - s)) * tone; fg = (96 - 30 * (1 - s)) * tone; fb = (38 + 6 * (1 - s)) * tone;
  } else if (F.crop == 3) {   // plowed: brown furrows
    const float row = 0.5f + 0.5f * sinf(rc * 6.98f), c = smooth01(0.55f, 0.22f, pw);
    const float m = (1 - 0.22f * c * row) * tone; fr = 92 * m; fg = 76 * m; fb = 60 * m;
    const float cl = aaNoise(x, y, pw, 6.f, 0.3f, 0.6f, sd ^ 0x99u); fr *= 1 + 0.4f * cl; fg *= 1 + 0.4f * cl; fb *= 1 + 0.4f * cl;   // clods
  } else if (F.crop == 4) {   // cut hay: pale, with mowing stripes
    const float st = fmodf(fabsf(rc), 12.f) < 6.f ? 1.f : 0.f, c = smooth01(5.f, 2.f, pw);
    const float m = tone * (1 + 0.06f * c * (st - 0.5f)); fr = 128 * m; fg = 128 * m; fb = 80 * m;
  } else if (F.crop == 0) {   // pasture: greener, mottled
    fr = r * 0.92f * tone; fg = g * 1.04f * tone; fb = b * 0.95f * tone;
  } else { fr = r * tone; fg = g * tone; fb = b * tone; }
  if (F.crop >= 1 && F.crop <= 4) {   // uneven growth, wheel marks, damp spots
    const float tx = 1 + 0.4f * aaNoise(x, y, pw, 24.f, 0.3f, 0.6f, F.id ^ 0x3c3cu); fr *= tx; fg *= tx; fb *= tx;
  }
  r = fr + edgeGrass * (r * 0.85f - fr); g = fg + edgeGrass * (g * 0.9f - fg); b = fb + edgeGrass * (b * 0.85f - fb);
  // rivers and ponds; roads cross them on bridges
  RoadHit R; roadNear(x, y, sd, R);
  float shore; const int wet = waterAt(x, y, sd, shore);
  if (wet) {
    const float fres = 0.08f + 0.85f * powf(1 - fminf(fmaxf(cosv, 0.f), 1.f), 4.f);
    const float rip = pw < 4 ? 0.06f * (vnoise2(x / 1.7f, y / 0.6f, sd ^ 0x1357u) - 0.5f) : 0.f;
    r = 44 + fres * (120 - 44) + 100 * rip; g = 54 + fres * (126 - 54) + 100 * rip; b = 58 + fres * (134 - 58) + 100 * rip;
    if (R.d < 1.2f) {   // a bridge: the deck, a concrete rail along each side
      const float rail = smooth01(0.5f * pw + 0.5f, 0.f, fabsf(R.d - 0.6f)) * smooth01(-0.2f, 0.2f, R.d), cov = smooth01(1.2f, 0.8f, R.d);
      r += cov * (128 - r); g += cov * (126 - g); b += cov * (120 - b);
      if (R.d < 0.5f * pw) paintRoad(R, x, y, pw, sd, r, g, b);
      r += rail * (176 - r); g += rail * (174 - g); b += rail * (166 - b);
    }
    return;
  }
  if (shore > 0) { const float a = shore * 0.8f; r += a * (96 - r); g += a * (86 - g); b += a * (64 - b); }
  paintRoad(R, x, y, pw, sd, r, g, b);
}

// a watered lawn: the grass texture, greener and more even
HD inline void lawnColor(float x, float y, float pw, uint32_t sd, float& r, float& g, float& b) {
  grassColor(x, y, pw, sd, r, g, b);
  const float l = 0.3f * r + 0.59f * g + 0.11f * b;
  r = 0.55f * (0.8f * l) + 0.45f * r * 0.8f; g = 0.55f * (1.22f * l) + 0.45f * g * 1.05f; b = 0.55f * (0.62f * l) + 0.45f * b * 0.8f;
}

// a town's ground at (x, y): streets with sidewalks, lawns and driveways, paved lots in the middle,
// rubble around destroyed buildings. Returns false outside towns.
HD inline bool townGround(const LandView& L, float x, float y, float pw, float& r, float& g, float& b) {
  const int ti = (int)floorf(x / L.TC), tj = (int)floorf(y / L.TC);
  const int a = ti - L.TI0, bb = tj - L.TJ0;
  if (a < 0 || bb < 0 || a >= L.TNW || bb >= L.TNH || L.tbase[(long)bb * L.TNW + a] < 0) return false;
  Town T; if (!townAt(L.TC, L.seed, ti, tj, T)) return false;
  float u, v; toTown(T, x, y, u, v);
  const int Li = (int)floorf(u / T.lu), Lj = (int)floorf(v / T.lv);
  float rr; const int lk = lotKind(T, Li, Lj, rr);
  if (lk == 0) return false;
  const float lu = u - Li * T.lu, lv = v - Lj * T.lv;   // position in the lot
  if (lk == 1) {   // street: asphalt with lane lines and crosswalks, curb, planting strip, sidewalk, lawn
    const bool sc = pmod(Li, T.sc) == 0, sr = pmod(Lj, 3) == 0;
    const float ou = lu - 0.5f * T.lu, ov = lv - 0.5f * T.lv;   // from the middle of the street along v (N-S) and along u (E-W)
    const float dU = sc ? fabsf(ou) : 1e9f, dV = sr ? fabsf(ov) : 1e9f, d = fminf(dU, dV), sw = T.sw, aa = 0.5f * pw;
    const bool onU = dU <= dV;
    const float m = onU ? dU : dV, other = onU ? dV : dU, al = onU ? v : u, acr = onU ? ou : ov;
    float sr_ = 0, sg_ = 0, sb_ = 0;
    // lawn, sidewalk with its joints, planting strip, curb (outside in)
    lawnColor(x, y, pw, L.seed, sr_, sg_, sb_);
    if (d < sw + 3.6f + aa) {
      const float c = 1.f + 0.12f * aaNoise(u, v, pw, 3.f, 0.1f, 0.6f, T.h ^ 0x51u);
      float cr = 160 * c, cg = 158 * c, cb = 150 * c;
      mixc(0.35f * stripe(al - 1.5f * floorf(al / 1.5f), 0.f, 0.02f, pw), 110, 108, 102, cr, cg, cb);
      mixc(smooth01(sw + 3.6f + aa, sw + 3.6f - aa, d), cr, cg, cb, sr_, sg_, sb_);
    }
    if (d < sw + 2.f + aa) {
      float lr, lg, lb; lawnColor(x, y, pw, L.seed ^ 0x99u, lr, lg, lb);
      mixc(smooth01(sw + 2.f + aa, sw + 2.f - aa, d), 0.92f * lr, 0.94f * lg, 0.9f * lb, sr_, sg_, sb_);
    }
    if (d < sw + 0.25f + aa) mixc(smooth01(sw + 0.25f + aa, sw + 0.25f - aa, d), 178, 176, 168, sr_, sg_, sb_);
    if (d < sw + aa) {
      float ar, ag, ab; asphalt(x, y, pw, T.h, 0.95f, ar, ag, ab);
      mixc(0.18f * stripe(d, sw - 0.3f, 0.3f, pw), 34, 34, 36, ar, ag, ab);   // the gutter
      const float yr = 190, yg = 156, yb = 60, wr = 212, wg = 212, wb = 204;
      if (T.kind >= 2 && other > sw + 4.3f) {   // lane lines, away from the corners
        mixc(0.85f * stripe(m, 0.13f, 0.05f, pw), yr, yg, yb, ar, ag, ab);
        if (T.kind == 3) mixc(0.85f * stripe(m, 3.3f, 0.06f, pw) * dashes(al, 3.f, 9.f, pw), wr, wg, wb, ar, ag, ab);
        mixc(0.7f * stripe(m, sw - 2.4f, 0.05f, pw), wr, wg, wb, ar, ag, ab);   // the parking lane
      }
      if (other < 1e8f && T.kind >= 1) {
        if (other > sw + 0.7f && other < sw + 3.3f) {   // a crosswalk just beyond the corner: zebra bars, or two lines in villages
          const float zb = T.kind >= 2 ? stripe(acr - floorf(acr) , 0.25f, 0.25f, pw) : stripe(other, sw + 0.85f, 0.1f, pw) + stripe(other, sw + 3.15f, 0.1f, pw);
          mixc(0.85f * fminf(zb, 1.f), wr, wg, wb, ar, ag, ab);
        }
        if (ou * ov * (onU ? -1.f : 1.f) > 0) mixc(0.85f * stripe(other, sw + 3.9f, 0.22f, pw), wr, wg, wb, ar, ag, ab);   // the stop bar, on the way in
      }
      mixc(smooth01(sw + aa, sw - aa, d), ar, ag, ab, sr_, sg_, sb_);
    }
    r = sr_; g = sg_; b = sb_;
    return true;
  }
  Bldg B;
  const bool has = lotBuilding(T, L.seed, L.fields, Li, Lj, B);
  if (!has) {   // a lot without a building: a garden or a little park
    if (rr > 0.9f) return false;   // the edge of town: the fields go on
    lawnColor(x, y, pw, L.seed, r, g, b); return true;
  }
  const unsigned char s = lotState(L, ti, tj, T, Li, Lj);
  if (B.flat) {   // a parking lot with stripes and cars, a strip of lawn along the street
    const float n = 0.94f + 0.08f * vnoise2(u / 4.f, v / 4.f, B.h);
    const float edge = fminf(fminf(lu, T.lu - lu), fminf(lv, T.lv - lv));
    if (edge < 2.f) lawnColor(x, y, pw, L.seed, r, g, b);
    else {
      r = 84 * n; g = 86 * n; b = 88 * n;
      const float pa = lu - 2.6f * floorf(lu / 2.6f), pb = (lv - 2.f) - 18.f * floorf((lv - 2.f) / 18.f);
      if (pw < 0.8f && pa < 0.12f && (pb < 5.5f || pb > 12.5f)) { r = 200; g = 198; b = 186; }
      float c1, c2, c3; if (carAt(lu, lv - 2.f, B.h ^ 0x51u, pw, c1, c2, c3)) { r = c1; g = c2; b = c3; }
    }
  } else {        // lawn with mowing stripes; a driveway to the street
    const float st = fmodf(lu, 3.f) < 1.5f ? 1.05f : 0.96f, c = smooth01(3.f, 1.f, pw);
    lawnColor(x, y, pw, L.seed, r, g, b); r *= 1 + c * (st - 1); g *= 1 + c * (st - 1); b *= 1 + c * (st - 1);
    const bool front = pmod(Lj, 3) == 1 ? v < B.bv - B.hv : v > B.bv + B.hv;
    if (front && fabsf(u - (B.bu + 0.55f * B.hu)) < 1.5f) { r = 128; g = 126; b = 120; }
  }
  // shade at the foot of the walls; rubble strewn around a destroyed house
  const float du = fmaxf(fabsf(u - B.bu) - B.hu, 0.f), dv = fmaxf(fabsf(v - B.bv) - B.hv, 0.f), d = sqrtf(du * du + dv * dv);
  if (s == 3 && d < 9.f) {
    const uint32_t q = thash((uint32_t)(int)floorf(u * 1.5f), (uint32_t)(int)floorf(v * 1.5f), B.h);
    if (hf(q) < 0.7f * (1 - d / 9.f)) { const float m = 0.6f + 0.5f * hf(q * 3u + 1u); r = 118 * m; g = 100 * m; b = 80 * m; }
  } else if (s == 2 && d < 5.f) {   // shingles and boards blown around
    const uint32_t q = thash((uint32_t)(int)floorf(u * 2), (uint32_t)(int)floorf(v * 2), B.h);
    if (hf(q) < 0.3f * (1 - d / 5.f)) { float rr2, rg2, rb2; roofColor(B.roof, rr2, rg2, rb2); r = rr2; g = rg2; b = rb2; }
  }
  if (d < 2.f) { const float m = 0.72f + 0.28f * d / 2.f; r *= m; g *= m; b *= m; }
  return true;
}

// how likely a tree grows at (x, y), given the forest's own density there
HD inline float landTreeDensity(const LandView& L, float x, float y, float forest) {
  const uint32_t sd = L.seed;
  if (L.fields) { RoadHit R; roadNear(x, y, sd, R); if (R.kind == 2 && R.d < 2.5f) return 0.f; }   // highways run through towns too
  if (L.city) {
    const int ti = (int)floorf(x / L.TC), tj = (int)floorf(y / L.TC);
    Town T;
    if (townAt(L.TC, sd, ti, tj, T)) {
      float u, v; toTown(T, x, y, u, v);
      const int Li = (int)floorf(u / T.lu), Lj = (int)floorf(v / T.lv);
      float rr; const int lk = lotKind(T, Li, Lj, rr);
      if (lk == 1) {   // street trees in the planting strip, not at the corners
        if (rr > 1.0f) return forest * 0.3f;
        const float lu = u - Li * T.lu, lv = v - Lj * T.lv;
        const float dU = pmod(Li, T.sc) == 0 ? fabsf(lu - 0.5f * T.lu) : 1e9f, dV = pmod(Lj, 3) == 0 ? fabsf(lv - 0.5f * T.lv) : 1e9f;
        const float d = fminf(dU, dV), other = fmaxf(dU, dV);
        return (d > T.sw + 0.7f && d < T.sw + 1.6f && other > T.sw + 6.f) ? (T.kind >= 1 ? 0.65f : 0.3f) : 0.f;
      }
      if (lk == 2) {
        Bldg B;
        if (!lotBuilding(T, sd, L.fields, Li, Lj, B)) return rr > 1.0f ? forest : 0.25f;   // parks
        const float du = fabsf(u - B.bu) - B.hu, dv = fabsf(v - B.bv) - B.hv;
        if (du < 2.5f && dv < 2.5f) return 0.f;
        return B.flat ? 0.02f : 0.12f;   // yard trees
      }
    }
  }
  if (L.fields) {
    float sh; if (waterAt(x, y, sd, sh) || sh > 0.2f) return 0.f;
    RoadHit R; roadNear(x, y, sd, R); if (R.d < 2.5f) return 0.f;
    FieldHit F; fieldAt(x, y, sd, F);
    if (F.edge < 2.5f && hf(F.id * 0x2545f491u + 77u) < 0.3f) return fmaxf(forest, 0.5f);   // hedgerows
  }
  return forest;
}

// ------------------------------------------------- the ground, all of it ----
// The ground at (x, y) (ground-fixed), seen with a pixel footprint of pw meters, looking down at
// cosv: grass (or the plain dark ground with its 250 m grid), the countryside, towns, forest
// floor, broken trees.
HD inline void groundColor(const TerrainView& T, float x, float y, float pw, float cosv, float& r, float& g, float& b) {
  if (!T.grass) {
    const float gx = x + 250000.f, gy = y + 250000.f;   // offset keeps fmodf positive
    const float mx = fmodf(gx, 250.f), my = fmodf(gy, 250.f);
    const float line = (mx < 4 || mx > 246 || my < 4 || my > 246) ? 1.f : 0.f;
    r = 24 + 14 * line; g = 27 + 16 * line; b = 32 + 20 * line;
  } else {
    grassColor(x, y, pw, T.seed, r, g, b);
    if (T.L.fields) landColor(T.L, x, y, pw, cosv, r, g, b);
  }
  if (T.L.city && townGround(T.L, x, y, pw, r, g, b) && T.L.fields) {   // a highway through town
    RoadHit R; roadNear(x, y, T.L.seed, R);
    if (R.kind == 2 && R.d < 7.f) paintRoad(R, x, y, pw, T.L.seed, r, g, b);
  }
  if (!T.trees) return;
  const float cs = T.cs; const int gi = (int)floorf(x / cs), gj = (int)floorf(y / cs);
  // forest floor and the shade of the trees around (bare trees shade less)
  int any = 0; float shade = 0;
  for (int bb = -1; bb <= 1; bb++) for (int aa = -1; aa <= 1; aa++) {
    const unsigned char s = treeState(T, gi + aa, gj + bb); any += s != 0;
    if ((s & 3) == 1) shade += (s & TS_LEAFLESS) ? ((s & TS_LIMBLESS) ? 0.1f : 0.4f) : 1.f;
  }
  if (any) { const float f = 0.55f * any / 9.f; r += f * (36 - r); g += f * (42 - g); b += f * (28 - b); }
  const float sh = 1 - 0.06f * shade; r *= sh; g *= sh; b *= sh;
  // broken trees lying on the ground: the trunk and the crown in a tangle near its top. Uprooted trees
  // lie from their base; a snapped top lies beyond its stump
  const int R = (int)ceilf(1.3f * T.th / cs) + 1;
  for (int bb = -R; bb <= R; bb++) for (int aa = -R; aa <= R; aa++) {
    const unsigned char s = treeState(T, gi + aa, gj + bb); const int form = s & 3;
    if (form != 2 && form != 3) continue;
    const long q = (long)(gj + bb - T.GJ0) * T.TW + (gi + aa - T.GI0);
    if (T.tbt && T.tnow - T.tbt[q] < TFALL && T.tnow >= T.tbt[q]) continue;   // still falling
    const TreeGeom tg = treeGeom(gi + aa, gj + bb, cs, T.th, T.seed);
    const float th = T.dir[q];
    const float hs = form == 3 ? snapHeight(gi + aa, gj + bb, T.seed, tg.h) : 0.f;
    const float a0 = form == 3 ? 0.3f * hs : 0.f, L = 0.92f * (tg.h - hs);   // the lying piece: a0 .. a0 + L along the fall
    const float ux = cosf(th), uy = sinf(th);
    const float rx = x - tg.x, ry = y - tg.y, al = rx * ux + ry * uy - a0, ac = -rx * uy + ry * ux;   // along / across the trunk
    if (al < -1.5f || al > L + tg.rc) continue;
    // crown: an elongated, ragged blob around the upper part of the trunk (thin and gray if it was bare)
    const float ccen = fmaxf(tg.zc + 0.1f * tg.h - hs, 0.45f * L), clen = tg.rz * 1.1f * fminf(1.f, L / (1.4f * tg.rz) + 0.3f);
    const float cc = (al - ccen) / clen, cw = ac / (tg.rc * 0.9f);
    const float rag = 0.75f + 0.5f * vnoise2(x * 0.9f, y * 0.9f, tg.conifer ? 77u : 91u);
    const float cd = cc * cc + cw * cw;
    const bool bare = (s & TS_LEAFLESS) != 0;
    if (cd < rag && !(s & TS_LIMBLESS)) {
      const float a = (bare ? 0.45f : 0.92f) * smooth01(rag, rag * 0.6f, cd);
      float cr0 = tg.conifer ? 38.f : 58.f, cg0 = tg.conifer ? 44.f : 52.f, cb0 = tg.conifer ? 28.f : 30.f;   // a dark tangle of branches and leaves
      if (bare) { cr0 = 92; cg0 = 84; cb0 = 74; }
      const float v = 0.8f + 0.4f * hf(thash((uint32_t)(int)floorf(x * 1.5f), (uint32_t)(int)floorf(y * 1.5f), 5u));
      r += a * (cr0 * v - r); g += a * (cg0 * v - g); b += a * (cb0 * v - b);
    }
    // trunk: bark, pale where it snapped, anti-aliased to the pixel size; the root plate of an uprooted tree
    const float w = (0.022f * tg.h + 0.15f) * (form == 3 ? 0.8f : 1.f);
    if (al >= 0 && al <= L) {
      const float d = fabsf(ac), half = fmaxf(w, 0.5f * pw);
      if (d < half) {
        const float a = fminf(1.f, 2 * w / pw) * smooth01(half, half * 0.5f, d);
        const float pale = form == 3 && al < 1.2f ? 1.f : 0.12f + 0.2f * hf(thash((uint32_t)(gi + aa), (uint32_t)(gj + bb), 41u));
        const float wr = 96 + pale * (200 - 96), wg = 84 + pale * (182 - 84), wb = 70 + pale * (140 - 70);
        r += a * (wr - r); g += a * (wg - g); b += a * (wb - b);
      }
    }
    if (form == 2 && al > -1.5f && al < 0.6f) {   // the root plate: torn-up soil standing on edge, a pit beside it
      const float d = sqrtf(al * al * 4.f + ac * ac), rp = 0.06f * tg.h + 0.6f;
      if (d < rp) { const float a = smooth01(rp, rp * 0.7f, d) * 0.85f; r += a * (84 - r); g += a * (70 - g); b += a * (54 - b); }
    }
  }
}
