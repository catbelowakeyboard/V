// ============================================================================
// Terrain: trees that slow the wind (canopy drag), break when the wind passes their
// strength (falling in the wind direction), and throw up debris that the 3D wind
// carries until it lands, can be picked up again, or leaves the box.
//   The tree grid is fixed to the ground and covers the domain (over the whole run when
//   the domain follows the storm) plus a margin for the view. Trees outside the domain
//   are scenery: they never break.
//   Debris: a pool of particles with inertia (they lag the wind and fall at their own
//   speed), a little turbulent wobble, lying on the ground once they land.
// ============================================================================
#pragma once
#include "backend.h"
#include "model.h"
#include "trees.h"
#include <algorithm>
#include <vector>

// what a restart file holds of the terrain
struct TerrainState {
  double cs = 0; int GI0 = 0, GJ0 = 0, TW = 0, TH = 0;
  std::vector<unsigned char> st; std::vector<float> dir;
  unsigned cnt = 0; long np = 0;
  std::vector<float> px, py, pz, pvx, pvy, pvz, pvt, psz; std::vector<unsigned char> pst, pk;
};

// periodic trilinear sample of a staggered field at fractional indices (gi, gj, gk) of its own points
HD inline float sampleStag(const real* F, int NX, int NY, int NZl, float gi, float gj, float gk) {
  int i0 = (int)floorf(gi), j0 = (int)floorf(gj), k0 = (int)floorf(gk);
  const float a = gi - i0, b = gj - j0; float c = gk - k0;
  if (k0 < 0) { k0 = 0; c = 0; }
  if (k0 >= NZl - 1) { k0 = NZl - 1; c = 0; }
  const int k1 = k0 + 1 < NZl ? k0 + 1 : k0;
  i0 %= NX; if (i0 < 0) i0 += NX; j0 %= NY; if (j0 < 0) j0 += NY;
  const int i1 = i0 + 1 < NX ? i0 + 1 : 0, j1 = j0 + 1 < NY ? j0 + 1 : 0;
  const long nh = (long)NX * NY;
  const real* L0 = F + k0 * nh; const real* L1 = F + k1 * nh;
  auto bil = [&](const real* L) {
    const float f00 = (float)L[(long)j0 * NX + i0], f10 = (float)L[(long)j0 * NX + i1], f01 = (float)L[(long)j1 * NX + i0], f11 = (float)L[(long)j1 * NX + i1];
    return (f00 + a * (f10 - f00)) + b * ((f01 + a * (f11 - f01)) - (f00 + a * (f10 - f00)));
  };
  const float l0 = bil(L0); return l0 + c * (bil(L1) - l0);
}

// ground-relative wind at the lowest level at (xg, yg) on the grid (bilinear)
HD inline void sfcWind(const real* U, const real* V, int NX, int NY, float idx, float um, float vm, float xg, float yg, float& uc, float& vc) {
  uc = sampleStag(U, NX, NY, 1, xg * idx, yg * idx - 0.5f, 0) + um;
  vc = sampleStag(V, NX, NY, 1, xg * idx - 0.5f, yg * idx, 0) + vm;
}

struct Terrain {
  static const long NP = 1L << 18;   // debris pool size (oldest pieces are reused)
  bool on = false;
  Params p;
  TerrainView view;
  int GI0 = 0, GJ0 = 0, TW = 0, TH = 0; double cs = 7; uint32_t seed = 1;
  unsigned char* st = nullptr; float* dir = nullptr;
  float *px = 0, *py = 0, *pz = 0, *pvx = 0, *pvy = 0, *pvz = 0, *pvt = 0, *psz = 0; unsigned char *pst = 0, *pk = 0; unsigned* cnt = 0;
  double nextCanopy = -1e30;

  // tEnd: end of the run (s), for the ground the domain covers when it follows the storm
  void init(const Params& prm, Model3D& m, double tEnd, const TerrainState* rs = nullptr) {
    p = prm; on = p.trees > 0.5;
    view = TerrainView(); view.grass = p.ground < 0.5;
    if (!on) return;
    seed = (uint32_t)llround(p.seed) * 2654435761u + 99991u;
    cs = 7;
    const double M = 1.5 * std::max(m.Lx, m.Ly), tr = m.umove * tEnd;   // scenery out to the horizon
    double xa = std::min(0.0, tr) - M, xb = m.Lx + std::max(0.0, tr) + M, ya = -M, yb = m.Ly + M;
    const double cells = (xb - xa) * (yb - ya) / (cs * cs);
    if (cells > 16e6) cs *= sqrt(cells / 16e6);   // very large domains: fewer, bigger tree cells
    GI0 = (int)floor(xa / cs); GJ0 = (int)floor(ya / cs); TW = (int)ceil(xb / cs) - GI0; TH = (int)ceil(yb / cs) - GJ0;
    const long nt = (long)TW * TH;
    // where the forest is: everywhere, or patches from smooth noise, with the cover fraction asked for
    std::vector<unsigned char> hs(nt, 0); std::vector<float> hd(nt, 0);
    const bool patches = p.tree_layout < 0.5;
    const double S = p.tree_patch_size * 1000;
    auto fbm = [&](double x, double y) {
      double s = 0, a = 0.5, f = 1;
      for (int o = 0; o < 4; o++) { s += a * vnoise2((float)(x * f), (float)(y * f), seed + 101u * o); a *= 0.5; f *= 2.03; }
      return s / 0.9375;
    };
    double thr = 0;
    if (patches) {   // the noise level that leaves tree_cover of the ground in forest (same sample every time)
      std::vector<double> sm(8192); Mulberry32 r(seed ^ 0xabcdefu);
      for (auto& v : sm) v = fbm((r.next() - 0.5) * 400, (r.next() - 0.5) * 400);
      std::sort(sm.begin(), sm.end());
      thr = sm[std::min((size_t)(sm.size() - 1), (size_t)((1 - p.tree_cover) * sm.size()))];
    }
    for (int cj = 0; cj < TH; cj++) for (int ci = 0; ci < TW; ci++) {
      const int gi = ci + GI0, gj = cj + GJ0;
      double dens = 0.93;
      if (patches) dens *= smooth01((float)(thr - 0.02), (float)(thr + 0.02), (float)fbm((gi + 0.5) * cs / S, (gj + 0.5) * cs / S));
      if (hf(thash((uint32_t)gi, (uint32_t)gj, seed ^ 0x3c6ef372u)) < dens) hs[(long)cj * TW + ci] = 1;
    }
    // continuing a run: the trees that were already down stay down (same cells)
    if (rs && fabs(rs->cs - cs) < 1e-9) {
      for (int cj = 0; cj < rs->TH; cj++) for (int ci = 0; ci < rs->TW; ci++) {
        const int a = ci + rs->GI0 - GI0, b = cj + rs->GJ0 - GJ0;
        if (a < 0 || b < 0 || a >= TW || b >= TH) continue;
        hs[(long)b * TW + a] = rs->st[(long)cj * rs->TW + ci]; hd[(long)b * TW + a] = rs->dir[(long)cj * rs->TW + ci];
      }
    }
    st = dalloc<unsigned char>(nt); dir = dalloc<float>(nt); to_dev(st, hs.data(), nt); to_dev(dir, hd.data(), nt);
    px = dalloc<float>(NP); py = dalloc<float>(NP); pz = dalloc<float>(NP); pvx = dalloc<float>(NP); pvy = dalloc<float>(NP);
    pvz = dalloc<float>(NP); pvt = dalloc<float>(NP); psz = dalloc<float>(NP); pst = dalloc<unsigned char>(NP); pk = dalloc<unsigned char>(NP);
    cnt = dalloc<unsigned>(1);
    if (rs && rs->np == NP && rs->pst.size() == (size_t)NP) {
      to_dev(px, rs->px.data(), NP); to_dev(py, rs->py.data(), NP); to_dev(pz, rs->pz.data(), NP); to_dev(pvx, rs->pvx.data(), NP);
      to_dev(pvy, rs->pvy.data(), NP); to_dev(pvz, rs->pvz.data(), NP); to_dev(pvt, rs->pvt.data(), NP); to_dev(psz, rs->psz.data(), NP);
      to_dev(pst, rs->pst.data(), NP); to_dev(pk, rs->pk.data(), NP); to_dev(cnt, &rs->cnt, 1);
    }
    // canopy drag: the fraction of each model level that is inside the canopy (typical tree height)
    if (p.tree_drag > 0) {
      std::vector<real> cz(m.NZ, 0);
      for (int k = 0; k < m.NZ; k++) {
        const double lo = m.zwH[k], hi = m.zwH[k + 1], top = p.tree_height;
        cz[k] = (real)(std::max(0.0, std::min(hi, top) - lo) / (hi - lo));
      }
      to_dev(m.caz, cz.data(), m.NZ); m.canopy = true;
    }
    nextCanopy = -1e30; canopyMap(m);
    view.trees = 1; view.GI0 = GI0; view.GJ0 = GJ0; view.TW = TW; view.TH = TH; view.cs = (float)cs; view.th = (float)p.tree_height;
    view.hmax = (float)(1.25 * p.tree_height + 1);   // tallest crown top: 1.3 x height x 0.96
    view.seed = seed; view.st = st; view.dir = dir;
    view.np = NP; view.px = px; view.py = py; view.pz = pz; view.psz = psz; view.pst = pst; view.pk = pk;
  }

  void release() {
    if (!on) return;
    dfree(st); dfree(dir); dfree(px); dfree(py); dfree(pz); dfree(pvx); dfree(pvy); dfree(pvz); dfree(pvt); dfree(psz); dfree(pst); dfree(pk); dfree(cnt);
    on = false;
  }

  // Per model column, refreshed every second of model time:
  //   canopy drag: Cd*a times the fraction of the column under standing crowns (broken trees count a quarter)
  //   surface drag: log law with the roughness of the ground there: grass (z0), forest floor, broken trees
  void canopyMap(Model3D& m) {
    if (!on || m.t < nextCanopy) return;
    nextCanopy = m.t + 1;
    const int NX = m.NX, TW_ = TW, TH_ = TH, GI0_ = GI0, GJ0_ = GJ0; const uint32_t sd = seed;
    const float dx = (float)m.dx, csf = (float)cs, th = (float)p.tree_height, sx = (float)(m.umove * m.t), sy = (float)(m.vmove * m.t);
    const float drag = (float)p.tree_drag, ia = 1 / (dx * dx);
    const bool rough = p.z0 > 0;
    const float lz0 = (float)log(std::max(p.z0, 1e-5)), lzf = (float)log(p.tree_drag > 0 ? 0.3 : 1.0), lzb = (float)log(0.2);   // ln z0: ground, forest floor, broken trees
    const float lz1 = (float)log(m.zcH[0]);
    const unsigned char* ST = st; real* CDA = m.cda; real* CDM = m.cdm;
    pfor(m.nh, LAMBDA(long q) {
      const int i = (int)(q % NX), j = (int)(q / NX);
      const float x0 = i * dx + sx, y0 = j * dx + sy;
      const int a0 = (int)floorf((x0 - csf) / csf) - GI0_, a1 = (int)floorf((x0 + dx) / csf) - GI0_;
      const int b0 = (int)floorf((y0 - csf) / csf) - GJ0_, b1 = (int)floorf((y0 + dx) / csf) - GJ0_;
      float area = 0, as = 0, ab = 0;
      for (int b = b0 < 0 ? 0 : b0; b <= b1 && b < TH_; b++) for (int a = a0 < 0 ? 0 : a0; a <= a1 && a < TW_; a++) {
        const unsigned char s = ST[(long)b * TW_ + a]; if (!s) continue;
        const TreeGeom g = treeGeom(a + GI0_, b + GJ0_, csf, th, sd);
        if (g.x < x0 || g.x >= x0 + dx || g.y < y0 || g.y >= y0 + dx) continue;   // count each tree in one column
        const float ar = 3.14159f * g.rc * g.rc;
        area += (s == 1 ? 1.f : 0.25f) * ar; if (s == 1) as += ar; else ab += ar;
      }
      CDA[q] = (real)(drag * fminf(area * ia, 1.f));
      if (rough) {
        float fs = fminf(as * ia, 1.f), fb = fminf(ab * ia, 1.f - fs);
        const float lz = lz0 + fs * (lzf - lz0) + fb * (lzb - lz0);
        const float a = 0.4f / fmaxf(lz1 - lz, 0.7f);
        CDM[q] = (real)(a * a);
      }
    });
  }

  // After each model step: break trees, throw up debris, move the debris
  void step(Model3D& m) {
    if (!on) return;
    canopyMap(m);
    const int NX = m.NX, NY = m.NY, NZ = m.NZ, TW_ = TW, GI0_ = GI0, GJ0_ = GJ0; const uint32_t sd = seed;
    const float dx = (float)m.dx, idx = (float)(1 / m.dx), Lx = (float)m.Lx, Ly = (float)m.Ly, Hm = (float)m.H;
    const float csf = (float)cs, th = (float)p.tree_height, sx = (float)(m.umove * m.t), sy = (float)(m.vmove * m.t);
    const float um = (float)m.umove, vm = (float)m.vmove, brk = (float)p.tree_break, dt = (float)m.dt, kt = (float)std::max(p.kconst, 1.0);
    const int nd = (int)p.tree_debris; const long NP_ = NP; const uint32_t stepId = (uint32_t)m.nstep;
    const real *U = m.u, *V = m.v, *W = m.w, *EG = m.edge; const float *ZLC = m.zlutC, *ZLW = m.zlutW;
    const int sec = (int)floor(m.t); const bool gusts = p.tree_gusts > 0.5;
    unsigned char* ST = st; float* DIR = dir; unsigned* CNT = cnt;
    float *PX = px, *PY = py, *PZ = pz, *PVX = pvx, *PVY = pvy, *PVZ = pvz, *PVT = pvt, *PSZ = psz; unsigned char *PST = pst, *PK = pk;
    (void)dx;
    // only the trees under the domain now can break
    const int ca = std::max(0, (int)floor(sx / cs) - GI0 - 1), cb = std::min(TW - 1, (int)floor((sx + m.Lx) / cs) - GI0 + 1);
    const int ra = std::max(0, (int)floor(sy / cs) - GJ0 - 1), rb = std::min(TH - 1, (int)floor((sy + m.Ly) / cs) - GJ0 + 1);
    const int sw = cb - ca + 1;
    if (sw > 0 && rb >= ra) pfor((long)sw * (rb - ra + 1), LAMBDA(long qq) {
      const int ci = ca + (int)(qq % sw), cj = ra + (int)(qq / sw); const long q = (long)cj * TW_ + ci;
      if (ST[q] != 1) return;
      const int gi = ci + GI0_, gj = cj + GJ0_;
      const TreeGeom g = treeGeom(gi, gj, csf, th, sd);
      const float xg = g.x - sx, yg = g.y - sy;
      if (xg < 0 || yg < 0 || xg >= Lx || yg >= Ly) return;   // scenery outside the domain
      int ii = (int)(xg * idx), jj = (int)(yg * idx); if (ii > NX - 1) ii = NX - 1; if (jj > NY - 1) jj = NY - 1;
      if (EG[(long)jj * NX + ii] > 0.5f) return;   // the open-side zone
      // the wind at the tree top, with gusts: u* from the log law over the forest (z0 ~ 1 m), and a
      // random gust each second (most small, a few up to ~1.8x the wind), the same after a restart
      const float kz = zIndex(ZLC, g.h, Hm);
      const float uc = sampleStag(U, NX, NY, NZ, xg * idx, yg * idx - 0.5f, kz) + um, vc = sampleStag(V, NX, NY, NZ, xg * idx - 0.5f, yg * idx, kz) + vm;
      const float spd = sqrtf(uc * uc + vc * vc);
      const float r = hf(thash((uint32_t)gi, (uint32_t)gj, sd ^ (0x2545f491u * (uint32_t)(sec + 1))));
      const float gust = gusts ? spd * (1.f + 0.4f / logf(fmaxf(g.h, 2.f)) * 2.4f * 2.5f * r * r) : spd;
      if (gust < brk * g.strength) return;
      ST[q] = 2;
      DIR[q] = atan2f(vc, uc) + 0.6f * (hf(thash((uint32_t)gi, (uint32_t)gj, sd ^ 0x7f4a7c15u)) - 0.5f);
      if (nd <= 0) return;
      const unsigned base = atomic_add_u(CNT, (unsigned)nd);
      for (int k = 0; k < nd; k++) {
        const unsigned id = base + (unsigned)k; const long s = (long)(id & (unsigned)(NP_ - 1));
        const uint32_t r1 = thash(id, 17u, sd), r2 = thash(id, 29u, sd), r3 = thash(id, 43u, sd);
        const float a = 6.2831853f * hf(r1), rr = g.rc * sqrtf(hf(r2));
        const bool leaf = hf(r1 * 7u + 3u) < 0.65f;
        PX[s] = g.x + rr * cosf(a); PY[s] = g.y + rr * sinf(a); PZ[s] = g.zc + 0.8f * g.rz * (2 * hf(r3) - 1);
        PK[s] = leaf ? 0 : 1;
        PVT[s] = leaf ? 0.8f + 1.7f * hf(r2 * 5u + 1u) : 3.f + 7.f * hf(r2 * 5u + 1u);   // fall speed (m/s)
        PSZ[s] = leaf ? 0.3f + 0.3f * hf(r3 * 3u + 1u) : 0.8f + 1.8f * hf(r3 * 3u + 1u);  // size (m)
        PVX[s] = uc; PVY[s] = vc; PVZ[s] = 3.f; PST[s] = 1;
      }
    });
    pfor(NP, LAMBDA(long s) {
      const unsigned char stt = PST[s]; if (!stt) return;
      float x = PX[s], y = PY[s], z = PZ[s];
      const float xg = x - sx, yg = y - sy;
      const bool inside = xg >= 0 && yg >= 0 && xg < Lx && yg < Ly;
      if (stt == 2) {   // lying on the ground: strong wind picks it up again now and then
        if (!inside) return;
        float uc, vc; sfcWind(U, V, NX, NY, idx, um, vm, xg, yg, uc, vc);
        const float spd = sqrtf(uc * uc + vc * vc);
        if (spd < 0.7f * brk || hf(thash((uint32_t)s, stepId, sd ^ 0x1b873593u)) > 0.4f * dt) return;
        PST[s] = 1; PVX[s] = uc; PVY[s] = vc; PVZ[s] = 0.3f * spd; PZ[s] = 0.5f;
        return;
      }
      if (!inside) { PST[s] = 0; return; }   // gone with the wind
      const float kc = zIndex(ZLC, z, Hm), kw = zIndex(ZLW, z, Hm);   // stretched levels
      const float ua = sampleStag(U, NX, NY, NZ, xg * idx, yg * idx - 0.5f, kc) + um;
      const float va = sampleStag(V, NX, NY, NZ, xg * idx - 0.5f, yg * idx, kc) + vm;
      const float wa = sampleStag(W, NX, NY, NZ + 1, xg * idx - 0.5f, yg * idx - 0.5f, kw);
      // inertia: the velocity relaxes to the wind (+ fall speed) with response time vt/g (exact for any dt)
      const float vt = PVT[s], e = expf(-dt * 9.81f / vt), wt = wa - vt;
      const float vx = ua + (PVX[s] - ua) * e, vy = va + (PVY[s] - va) * e, vz = wt + (PVZ[s] - wt) * e;
      // turbulent wobble (random walk with the eddy viscosity)
      const uint32_t h = thash((uint32_t)s, stepId, sd);
      const float sg = sqrtf(2 * kt * dt) * 2.f;
      x += vx * dt + sg * (hf(h) + hf(h * 3u + 1u) - 1.f);
      y += vy * dt + sg * (hf(h * 5u + 2u) + hf(h * 7u + 3u) - 1.f);
      z += vz * dt + 0.5f * sg * (hf(h * 11u + 4u) + hf(h * 13u + 5u) - 1.f);
      float nvx = vx, nvy = vy, nvz = vz; unsigned char ns = 1;
      if (z <= 0) { z = 0; nvx = nvy = nvz = 0; ns = 2; }
      if (z > Hm) { z = Hm; nvz = 0; }
      PX[s] = x; PY[s] = y; PZ[s] = z; PVX[s] = nvx; PVY[s] = nvy; PVZ[s] = nvz; PST[s] = ns;
      (void)PSZ; (void)PK;
    });
  }

  double treesDown() const {
    if (!on) return 0;
    const unsigned char* ST = st;
    return reduce((long)TW * TH, RSUM, LAMBDA(long q) { return (double)(ST[q] == 2); });
  }
  double debrisFlying() const {
    if (!on) return 0;
    const unsigned char* PST = pst;
    return reduce(NP, RSUM, LAMBDA(long q) { return (double)(PST[q] == 1); });
  }

  void saveState(TerrainState& s) const {
    s = TerrainState();
    if (!on) return;
    const long nt = (long)TW * TH;
    s.cs = cs; s.GI0 = GI0; s.GJ0 = GJ0; s.TW = TW; s.TH = TH; s.np = NP;
    s.st.resize(nt); s.dir.resize(nt); to_host(s.st.data(), st, nt); to_host(s.dir.data(), dir, nt);
    to_host(&s.cnt, cnt, 1);
    auto g = [&](std::vector<float>& h, const float* d) { h.resize(NP); to_host(h.data(), d, NP); };
    g(s.px, px); g(s.py, py); g(s.pz, pz); g(s.pvx, pvx); g(s.pvy, pvy); g(s.pvz, pvz); g(s.pvt, pvt); g(s.psz, psz);
    s.pst.resize(NP); s.pk.resize(NP); to_host(s.pst.data(), pst, NP); to_host(s.pk.data(), pk, NP);
  }
};
