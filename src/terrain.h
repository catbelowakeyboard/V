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
#include "land.h"
#include <algorithm>
#include <vector>
#include <map>

// what a restart file holds of the terrain
// power poles every 45 m along the paved country roads in [xa,xb] x [ya,yb], on one side, wired pole to pole
// (not in towns, water, crossings): where, the line's direction, the next pole on the line (-1: none)
inline void layPoles(const LandView& L, double xa, double xb, double ya, double yb, std::vector<float>& hx, std::vector<float>& hy,
                     std::vector<float>& ha, std::vector<int>& hn) {
  for (int ax = 0; ax < 2; ax++) {
    const uint32_t s = L.seed ^ (ax ? 0xabcd01u : 0x5eed02u);
    const double c0 = ax ? ya : xa, c1 = ax ? yb : xb, a0 = ax ? xa : ya, a1 = ax ? xb : yb;
    for (int i = (int)floor(c0 / LAND_RS) - 1; i <= (int)ceil(c1 / LAND_RS) + 1 && hx.size() < 400000; i++) {
      if (roadKind(i, s) != 1) continue;
      const float side = hf(thash((uint32_t)i, 3u, s ^ 0x9090u)) < 0.5f ? -1.f : 1.f;
      int prev = -1;
      for (double al = floor(a0 / 45) * 45; al < a1; al += 45) {
        const float alf = (float)al;
        if (!roadSeg(i, alf, s)) { prev = -1; continue; }
        const float c = roadLine(i, alf, s) + side * 7.5f, x = ax ? alf : c, y = ax ? c : alf;
        float sh; bool ok = !waterAt(x, y, L.seed, sh) && sh < 0.05f;
        if (ok) { RoadHit Rh; roadNear(x, y, L.seed, Rh); ok = Rh.d > 1.f; }
        if (ok && L.city) {
          const int ti = (int)floorf(x / L.TC), tj = (int)floorf(y / L.TC); Town Tn;
          if (townAt(L.TC, L.seed, ti, tj, Tn)) { float u, v, rr; toTown(Tn, x, y, u, v); ok = lotKind(Tn, (int)floorf(u / Tn.lu), (int)floorf(v / Tn.lv), rr) == 0 && rr > 1.15f; }
        }
        if (!ok) { prev = -1; continue; }
        const float dc = roadLine(i, alf + 5.f, s) - (c - side * 7.5f);
        const int idx = (int)hx.size();
        hx.push_back(x); hy.push_back(y); ha.push_back(ax ? atan2f(dc, 5.f) : atan2f(5.f, dc)); hn.push_back(-1);
        if (prev >= 0) hn[prev] = idx;
        prev = idx;
      }
    }
  }
}

struct TerrainState {
  double cs = 0; int GI0 = 0, GJ0 = 0, TW = 0, TH = 0;
  std::vector<unsigned char> st; std::vector<float> dir;
  unsigned cnt = 0; long np = 0;
  std::vector<float> px, py, pz, pvx, pvy, pvz, pvt, psz; std::vector<unsigned char> pst, pk;
  std::vector<unsigned char> bst;   // building states
  std::vector<float> plx, ply, pld; std::vector<unsigned char> pls;   // power poles: where, lean direction, state
  std::vector<real> dust;   // the dust cloud (model grid)
};

// smooth noise with 4 octaves, 0..1 (where the forest patches are)
HD inline float fbm4(float x, float y, uint32_t seed) {
  float s = 0, a = 0.5f, f = 1;
  for (int o = 0; o < 4; o++) { s += a * vnoise2(x * f, y * f, seed + 101u * o); a *= 0.5f; f *= 2.03f; }
  return s / 0.9375f;
}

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

// the debris pool on the device: put a piece in slot id (the oldest pieces are reused)
struct DebrisPool {
  float *x, *y, *z, *vx, *vy, *vz, *vt, *sz; unsigned char *st, *k; long NP;
  HD void put(unsigned id, float px, float py, float pz, float pvx, float pvy, float pvz, float pvt, float psz, unsigned char kind) const {
    const long s = (long)(id & (unsigned)(NP - 1));
    x[s] = px; y[s] = py; z[s] = pz; vx[s] = pvx; vy[s] = pvy; vz[s] = pvz; vt[s] = pvt; sz[s] = psz; k[s] = kind; st[s] = 1;
  }
};
// What a piece is, from two random numbers: its kind (0 leaves, 1 wood, 2 from buildings), fall speed (m/s)
// and size (m). The fall speed sets how closely it follows the wind (response time vt / g): leaves and
// insulation ride every gust and go far, boards and branches lag and come down sooner, beams and panels
// barely follow it.
//   what: 0 leaves, 1 a tree breaking (wood, some leaves if it had them), 2 bark, 3 from a building
HD inline void pieceOf(int what, bool leafy, float r1, float r2, unsigned char& k, float& vt, float& sz) {
  if (what == 0 || (what == 1 && leafy && r1 < 0.4f)) { k = 0; vt = 1.f + 2.f * r2; sz = 0.2f + 0.25f * r1; return; }
  if (what == 2) { k = 1; vt = 3.f + 4.f * r2; sz = 0.3f + 0.4f * r1; return; }
  if (what == 1) {
    k = 1;
    if (r1 < 0.7f) { vt = 4.f + 5.f * r2; sz = 0.5f + 0.7f * r2; }   // twigs
    else { vt = 10.f + 10.f * r2; sz = 1.f + 2.2f * r2; }             // limbs
    return;
  }
  k = 2;
  if (r1 < 0.45f) { vt = 2.f + 4.f * r2; sz = 0.3f + 0.5f * r2; }      // insulation, paper, shingles
  else if (r1 < 0.8f) { vt = 7.f + 7.f * r2; sz = 0.8f + 1.4f * r2; }  // boards and siding
  else { vt = 14.f + 10.f * r2; sz = 1.6f + 2.4f * r2; }               // beams, roof panels
}

struct Terrain {
  static const long NP = 1L << 18;   // debris pool size (oldest pieces are reused)
  bool on = false;
  Params p;
  TerrainView view;
  int GI0 = 0, GJ0 = 0, TW = 0, TH = 0; double cs = 7; uint32_t seed = 1;
  unsigned char* st = nullptr; float* dir = nullptr; float* tbt = nullptr; int* fown = nullptr;
  float *px = 0, *py = 0, *pz = 0, *pvx = 0, *pvy = 0, *pvz = 0, *pvt = 0, *psz = 0; unsigned char *pst = 0, *pk = 0; unsigned* cnt = 0;
  double nextCanopy = -1e30;
  // towns: per town cell the first entry of its lots (or -1); per entry its town cell and building state
  int* tbase = nullptr; int* bown = nullptr; unsigned char* bst = nullptr; long nB = 0, nBuild = 0;
  float* btm = nullptr; float* bdir = nullptr; unsigned char* bfrom = nullptr;   // building damage animations
  // power poles along the paved country roads: where, line direction, lean direction, when hit; next on the line; state, state before
  long npl = 0; float *plx = nullptr, *ply = nullptr, *pla = nullptr, *pld = nullptr, *plt = nullptr; int* pln = nullptr; unsigned char *pls = nullptr, *plp = nullptr;
  // the dust cloud: fine dirt and shredded material the strong wind lifts off the ground, as a light-extinction
  // field on the model grid (per km), carried by the wind (semi-Lagrangian), settling and thinning out
  real *dust = nullptr, *dust2 = nullptr; long ndust = 0;
  DebrisPool pool() const { DebrisPool d = { px, py, pz, pvx, pvy, pvz, pvt, psz, pst, pk, NP }; return d; }

  // tEnd: end of the run (s), for the ground the domain covers when it follows the storm
  void init(const Params& prm, Model3D& m, double tEnd, const TerrainState* rs = nullptr) {
    p = prm; on = p.trees > 0.5 || p.city > 0.5;
    view = TerrainView(); view.grass = fabs(p.ground - 1) > 0.5;   // 'grass' (countryside) or 'plain'; not 'grid'
    seed = (uint32_t)llround(p.seed) * 2654435761u + 99991u;
    view.seed = seed; view.L.fields = p.ground < 0.5; view.L.seed = seed ^ 0x1a2b3c4du;
    if (!on) return;
    cs = 7;
    const double M = 1.5 * std::max(m.Lx, m.Ly), tr = m.umove * tEnd;   // scenery out to the horizon
    double xa = std::min(0.0, tr) - M, xb = m.Lx + std::max(0.0, tr) + M, ya = -M, yb = m.Ly + M;
    const double cells = (xb - xa) * (yb - ya) / (cs * cs);
    if (cells > 16e6) cs *= sqrt(cells / 16e6);   // very large domains: fewer, bigger tree cells
    GI0 = (int)floor(xa / cs); GJ0 = (int)floor(ya / cs); TW = (int)ceil(xb / cs) - GI0; TH = (int)ceil(yb / cs) - GJ0;
    const long nt = (long)TW * TH;
    // towns: the town cells over the same ground, and an entry for every lot of every town
    LandView& L = view.L;
    if (p.city > 0.5) {
      const double TC = p.town_spacing * 1000;
      L.TC = (float)TC; L.TI0 = (int)floor(xa / TC); L.TJ0 = (int)floor(ya / TC);
      L.TNW = (int)ceil(xb / TC) - L.TI0; L.TNH = (int)ceil(yb / TC) - L.TJ0;
      std::vector<int> tb((size_t)L.TNW * L.TNH, -1), own; long nb = 0;
      for (int b = 0; b < L.TNH; b++) for (int a = 0; a < L.TNW; a++) {
        Town T; if (!townAt(L.TC, L.seed, a + L.TI0, b + L.TJ0, T)) continue;
        const long cntL = 4L * T.n * T.n; if (nb + cntL > 50000000L) continue;
        tb[(size_t)b * L.TNW + a] = (int)nb; own.insert(own.end(), (size_t)cntL, b * L.TNW + a); nb += cntL;
      }
      nB = nb;
      tbase = dalloc<int>(tb.size()); to_dev(tbase, tb.data(), tb.size());
      bown = dalloc<int>(std::max(nB, 1L)); bst = dalloc<unsigned char>(std::max(nB, 1L));
      if (nB) to_dev(bown, own.data(), nB);
      L.city = 1; L.tbase = tbase; L.bst = bst; L.hmax = 250;
      const LandView LV = L; const int* OWN = bown; unsigned char* BST = bst;
      if (nB) pfor(nB, LAMBDA(long e) {
        const int q = OWN[e]; Town T; townAt(LV.TC, LV.seed, q % LV.TNW + LV.TI0, q / LV.TNW + LV.TJ0, T);
        const long loc = e - LV.tbase[q]; const int w2 = 2 * T.n;
        Bldg B; BST[e] = lotBuilding(T, LV.seed, LV.fields, (int)(loc % w2) - T.n, (int)(loc / w2) - T.n, B) ? 1 : 0;
      });
      if (rs && rs->bst.size() == (size_t)nB && nB) to_dev(bst, rs->bst.data(), nB);   // continuing: the damage stays
      nBuild = nB ? (long)reduce(nB, RSUM, LAMBDA(long e) { return (double)(BST[e] != 0); }) : 0;
      btm = dalloc<float>(std::max(nB, 1L)); bdir = dalloc<float>(std::max(nB, 1L)); bfrom = dalloc<unsigned char>(std::max(nB, 1L));
      { float* BT = btm; float* BD = bdir; unsigned char* BF = bfrom; pfor(std::max(nB, 1L), LAMBDA(long e) { BT[e] = -1e9f; BD[e] = 0; BF[e] = 0; }); }
      L.btm = btm; L.bdir = bdir; L.bfrom = bfrom;
      m.bldg = true;
    }
    // power poles every 45 m along the paved country roads, on one side, wired pole to pole (not in towns, water, crossings)
    if (L.fields) {
      std::vector<float> hx, hy, ha; std::vector<int> hn;
      layPoles(L, xa, xb, ya, yb, hx, hy, ha, hn);
      npl = (long)hx.size();
      if (npl) {
        plx = dalloc<float>(npl); ply = dalloc<float>(npl); pla = dalloc<float>(npl); pld = dalloc<float>(npl); plt = dalloc<float>(npl);
        pln = dalloc<int>(npl); pls = dalloc<unsigned char>(npl); plp = dalloc<unsigned char>(npl);
        std::vector<float> hd(npl, 0.f), ht(npl, -1e9f); std::vector<unsigned char> hs(npl, 0);
        if (rs && !rs->plx.empty()) {   // continuing: the poles that were down stay down (same places)
          std::map<std::pair<long, long>, size_t> at;
          for (size_t k = 0; k < rs->plx.size(); k++) at[{ lround(rs->plx[k] * 10), lround(rs->ply[k] * 10) }] = k;
          for (long k = 0; k < npl; k++) {
            auto it = at.find({ lround(hx[k] * 10), lround(hy[k] * 10) });
            if (it != at.end()) { hs[k] = rs->pls[it->second]; hd[k] = rs->pld[it->second]; }
          }
        }
        to_dev(plx, hx.data(), npl); to_dev(ply, hy.data(), npl); to_dev(pla, ha.data(), npl); to_dev(pld, hd.data(), npl); to_dev(plt, ht.data(), npl);
        to_dev(pln, hn.data(), npl); to_dev(pls, hs.data(), npl); to_dev(plp, hs.data(), npl);
      }
    }
    // where the forest is: everywhere, or patches from smooth noise, with the cover fraction asked for;
    // no trees on roads, water, streets and buildings; hedgerows along some fields, trees in yards
    const bool patches = p.tree_layout < 0.5, trees = p.trees > 0.5;
    const float S = (float)(p.tree_patch_size * 1000);
    float thr = 0;
    if (patches) {   // the noise level that leaves tree_cover of the ground in forest (same sample every time)
      std::vector<float> sm(8192); Mulberry32 r(seed ^ 0xabcdefu);
      for (auto& v : sm) { const float a = (float)((r.next() - 0.5) * 400); v = fbm4(a, (float)((r.next() - 0.5) * 400), seed); }
      std::sort(sm.begin(), sm.end());
      thr = sm[std::min((size_t)(sm.size() - 1), (size_t)((1 - p.tree_cover) * sm.size()))];
    }
    st = dalloc<unsigned char>(nt); dir = dalloc<float>(nt); tbt = dalloc<float>(nt); fown = dalloc<int>(nt);
    { float* TB = tbt; int* FO = fown; pfor(nt, LAMBDA(long q) { TB[q] = -1e9f; FO[q] = -1; }); }
    {
      const LandView LV = L; const int TW_ = TW, GI0_ = GI0, GJ0_ = GJ0; const uint32_t sd = seed;
      const float csf = (float)cs, th = (float)p.tree_height; unsigned char* ST = st; float* DIR = dir;
      const bool land = LV.fields || LV.city;
      pfor(nt, LAMBDA(long q) {
        const int gi = (int)(q % TW_) + GI0_, gj = (int)(q / TW_) + GJ0_;
        unsigned char v = 0;
        if (trees) {
          float dens = 0.93f;
          if (patches) dens *= smooth01(thr - 0.02f, thr + 0.02f, fbm4((gi + 0.5f) * csf / S, (gj + 0.5f) * csf / S, sd));
          if (land) { const TreeGeom g = treeGeom(gi, gj, csf, th, sd); dens = landTreeDensity(LV, g.x, g.y, dens); }
          v = hf(thash((uint32_t)gi, (uint32_t)gj, sd ^ 0x3c6ef372u)) < dens ? 1 : 0;
        }
        ST[q] = v; DIR[q] = 0;
      });
    }
    // continuing a run: the trees that were already down stay down (same cells)
    if (rs && fabs(rs->cs - cs) < 1e-9 && !rs->st.empty()) {
      std::vector<unsigned char> hs(nt); std::vector<float> hd(nt);
      to_host(hs.data(), st, nt); to_host(hd.data(), dir, nt);
      for (int cj = 0; cj < rs->TH; cj++) for (int ci = 0; ci < rs->TW; ci++) {
        const int a = ci + rs->GI0 - GI0, b = cj + rs->GJ0 - GJ0;
        if (a < 0 || b < 0 || a >= TW || b >= TH) continue;
        hs[(long)b * TW + a] = rs->st[(long)cj * rs->TW + ci]; hd[(long)b * TW + a] = rs->dir[(long)cj * rs->TW + ci];
      }
      to_dev(st, hs.data(), nt); to_dev(dir, hd.data(), nt);
    }
    px = dalloc<float>(NP); py = dalloc<float>(NP); pz = dalloc<float>(NP); pvx = dalloc<float>(NP); pvy = dalloc<float>(NP);
    pvz = dalloc<float>(NP); pvt = dalloc<float>(NP); psz = dalloc<float>(NP); pst = dalloc<unsigned char>(NP); pk = dalloc<unsigned char>(NP);
    cnt = dalloc<unsigned>(1);
    ndust = (long)m.NX * m.NY * m.NZ; dust = dalloc<real>(ndust); dust2 = dalloc<real>(ndust);
    { real* D = dust; pfor(ndust, LAMBDA(long q) { D[q] = 0; }); }
    if (rs && rs->dust.size() == (size_t)ndust) to_dev(dust, rs->dust.data(), ndust);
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
    view.trees = p.trees > 0.5; view.GI0 = GI0; view.GJ0 = GJ0; view.TW = TW; view.TH = TH; view.cs = (float)cs; view.th = (float)p.tree_height;
    view.hmax = (float)(1.25 * p.tree_height + 1);   // tallest crown top: 1.3 x height x 0.96
    view.st = st; view.dir = dir; view.tbt = tbt; view.fown = fown; view.tnow = view.L.tnow = (float)m.t;
    view.flashes = p.power_flashes > 0.5; view.fdur = (float)std::max(1.5, 4 * p.movie_frq); view.fstep = (float)std::max(0.12, p.movie_frq);
    view.nB = nB; view.bown = bown;
    view.npl = npl; view.plx = plx; view.ply = ply; view.pla = pla; view.pld = pld; view.plt = plt; view.pln = pln; view.pls = pls; view.plp = plp;
    view.np = NP; view.px = px; view.py = py; view.pz = pz; view.psz = psz; view.pst = pst; view.pk = pk;
  }

  void release() {
    if (!on) return;
    if (tbase) { dfree(tbase); dfree(bown); dfree(bst); dfree(btm); dfree(bdir); dfree(bfrom); tbase = nullptr; bown = nullptr; bst = nullptr; nB = 0; }
    if (npl) { dfree(plx); dfree(ply); dfree(pla); dfree(pld); dfree(plt); dfree(pln); dfree(pls); dfree(plp); npl = 0; }
    dfree(st); dfree(dir); dfree(tbt); dfree(fown); dfree(px); dfree(py); dfree(pz); dfree(pvx); dfree(pvy); dfree(pvz); dfree(pvt); dfree(psz); dfree(pst); dfree(pk); dfree(cnt);
    if (dust) { dfree(dust); dfree(dust2); dust = dust2 = nullptr; ndust = 0; }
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
    const unsigned char* ST = st; real* CDA = m.cda; real* CDM = m.cdm; real* CDB = m.cdb; real* CBH = m.cbh;
    const LandView LV = view.L; const bool city = LV.city != 0;
    const float lzw = (float)log(2e-4);   // ln z0 of water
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
        // leafy crowns catch the wind; bare ones much less, stubbed poles and stumps hardly; trees on the ground a little
        const int f = s & 3; const bool full = f == 1 && !(s & TS_LEAFLESS);
        const float w = full ? 1.f : (f == 1 ? ((s & TS_LIMBLESS) ? 0.1f : 0.35f) : (f == 3 ? 0.08f : 0.25f));
        area += w * ar; if (full) as += ar; else ab += ar;
      }
      CDA[q] = (real)(drag * fminf(area * ia, 1.f));
      // buildings whose middle is in this column: frontal area, footprint, height
      float Af = 0, Ap = 0, Hs = 0;
      if (city) {
        const float TC = LV.TC;
        for (int tj = (int)floorf(y0 / TC); tj <= (int)floorf((y0 + dx) / TC); tj++)
          for (int ti = (int)floorf(x0 / TC); ti <= (int)floorf((x0 + dx) / TC); ti++) {
            const int ta = ti - LV.TI0, tb = tj - LV.TJ0;
            if (ta < 0 || tb < 0 || ta >= LV.TNW || tb >= LV.TNH || LV.tbase[(long)tb * LV.TNW + ta] < 0) continue;
            Town T; if (!townAt(TC, LV.seed, ti, tj, T)) continue;
            float umin = 1e30f, umax = -1e30f, vmin = 1e30f, vmax = -1e30f;
            for (int c = 0; c < 4; c++) {
              float uu, vv; toTown(T, x0 + (c & 1) * dx, y0 + (c >> 1) * dx, uu, vv);
              umin = fminf(umin, uu); umax = fmaxf(umax, uu); vmin = fminf(vmin, vv); vmax = fmaxf(vmax, vv);
            }
            const int la = (int)floorf(umin / T.lu), lb = (int)floorf(umax / T.lu), ma = (int)floorf(vmin / T.lv), mb = (int)floorf(vmax / T.lv);
            for (int Lj = ma < -T.n ? -T.n : ma; Lj <= mb && Lj < T.n; Lj++) for (int Li = la < -T.n ? -T.n : la; Li <= lb && Li < T.n; Li++) {
              const unsigned char sb = lotState(LV, ti, tj, T, Li, Lj); if (!sb) continue;
              Bldg B; if (!lotBuilding(T, LV.seed, LV.fields, Li, Lj, B)) continue;
              damaged(B, sb);
              float bx, by; fromTown(T, B.bu, B.bv, bx, by);
              if (bx < x0 || bx >= x0 + dx || by < y0 || by >= y0 + dx) continue;   // count each building in one column
              const float hg = 0.5f * (B.hw + B.hr), fa = 1.27f * (B.hu + B.hv) * hg * (sb == 3 ? 0.5f : 1.f);
              Af += fa; Hs += fa * hg; Ap += 4 * B.hu * B.hv;
            }
          }
      }
      const float Hb = Af > 0 ? Hs / Af : 0;
      CDB[q] = (real)(Af > 0 ? fminf(0.8f * Af * ia / Hb, 0.3f) : 0.f); CBH[q] = (real)Hb;
      if (rough) {
        float fs = fminf(as * ia, 1.f), fb = fminf(ab * ia, 1.f - fs);
        float lz = lz0 + fs * (lzf - lz0) + fb * (lzb - lz0);
        if (Af > 0) { const float fu = fminf(2.5f * Ap * ia, 1.f); lz += fu * (logf(fmaxf(0.1f * Hb, 0.05f)) - lz); }   // town: z0 ~ 0.1 x building height
        if (LV.fields) { float sh; if (waterAt(x0 + 0.5f * dx, y0 + 0.5f * dx, LV.seed, sh)) lz = lzw; }   // smooth water
        const float a = 0.4f / fmaxf(lz1 - lz, 0.7f);
        CDM[q] = (real)(a * a);
      }
    });
  }

  // After each model step: damage trees and buildings, throw up debris, move the debris
  void step(Model3D& m) {
    if (!on) return;
    canopyMap(m);
    const int NX = m.NX, NY = m.NY, NZ = m.NZ, TW_ = TW, TH_ = TH, GI0_ = GI0, GJ0_ = GJ0; const uint32_t sd = seed;
    const float idx = (float)(1 / m.dx), Lx = (float)m.Lx, Ly = (float)m.Ly, Hm = (float)m.H;
    const float csf = (float)cs, th = (float)p.tree_height, sx = (float)(m.umove * m.t), sy = (float)(m.vmove * m.t);
    const float um = (float)m.umove, vm = (float)m.vmove, brk = (float)p.tree_break, dt = (float)m.dt, kt = (float)std::max(p.kconst, 1.0);
    const float tnow = (float)m.t;
    const int nd = (int)p.tree_debris; const uint32_t stepId = (uint32_t)m.nstep;
    const real *U = m.u, *V = m.v, *W = m.w, *EG = m.edge; const float *ZLC = m.zlutC, *ZLW = m.zlutW;
    const int sec = (int)floor(m.t); const bool gusts = p.tree_gusts > 0.5;
    unsigned char* ST = st; float* DIR = dir; float* TBT = tbt; int* FOWN = fown; unsigned* CNT = cnt;
    const DebrisPool DP = pool();
    view.tnow = view.L.tnow = tnow;
    // trees under the domain now: stripped of their leaves at 0.7 x their strength, broken at their strength
    // (uprooted, snapped, or left standing without limbs), debarked at 1.5 x. Trees outside the domain are scenery.
    const int ca = std::max(0, (int)floor(sx / cs) - GI0 - 1), cb = std::min(TW - 1, (int)floor((sx + m.Lx) / cs) - GI0 + 1);
    const int ra = std::max(0, (int)floor(sy / cs) - GJ0 - 1), rb = std::min(TH - 1, (int)floor((sy + m.Ly) / cs) - GJ0 + 1);
    const int sw = cb - ca + 1;
    // no damage until damage_delay into the run: the vortex starts at full strength, so this lets it settle first
    const bool dmg = m.t >= p.damage_delay;
    if (dmg && sw > 0 && rb >= ra) pfor((long)sw * (rb - ra + 1), LAMBDA(long qq) {
      const int ci = ca + (int)(qq % sw), cj = ra + (int)(qq / sw); const long q = (long)cj * TW_ + ci;
      const unsigned char s0 = ST[q]; const int form = s0 & 3;
      if ((form != 1 && form != 3) || (s0 & TS_DEBARK)) return;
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
      const float lim = brk * g.strength;
      if (gust < 0.7f * lim) return;
      const bool leafy = !(s0 & TS_LEAFLESS);
      unsigned char s = s0; int nl = 0, nw = 0, nb = 0;   // leaves, wood and bark thrown up
      if (form == 1 && !(s & TS_LIMBLESS) && gust >= lim) {   // it breaks
        const int fate = treeFate(g.conifer, gi, gj, sd);
        nw = nd - nd / 4;
        if (fate == 1) s |= TS_LIMBLESS | TS_LEAFLESS;   // stands, its limbs torn off
        else {
          s = (unsigned char)((s & ~3) | fate);
          const float d = atan2f(vc, uc) + 0.6f * (hf(thash((uint32_t)gi, (uint32_t)gj, sd ^ 0x7f4a7c15u)) - 0.5f);
          DIR[q] = d; TBT[q] = tnow;
          // the cells it falls over, so the renderer finds it while it falls
          const float hs = fate == 3 ? snapHeight(gi, gj, sd, g.h) : 0.f, Lf = 0.3f * hs + g.h - hs + g.rc + csf;
          const float ux = cosf(d), uy = sinf(d);
          const int nA = (int)(Lf / (0.5f * csf)) + 1, nC = (int)(g.rc / csf) + 1;
          for (int k = -1; k <= nA; k++) for (int c = -nC; c <= nC; c++) {
            const float fx = g.x + ux * k * 0.5f * csf - uy * c * csf, fy = g.y + uy * k * 0.5f * csf + ux * c * csf;
            const int a = (int)floorf(fx / csf) - GI0_, b = (int)floorf(fy / csf) - GJ0_;
            if (a >= 0 && b >= 0 && a < TW_ && b < TH_) FOWN[(long)b * TW_ + a] = (int)q;
          }
        }
      } else if (form == 1 && leafy) { s |= TS_LEAFLESS; nl = nd / 2; }   // stripped bare
      const int f2 = s & 3;
      if (gust >= 1.5f * lim && ((f2 == 1 && (s & TS_LIMBLESS)) || f2 == 3)) {   // what still stands loses its bark
        s |= TS_DEBARK; nb = nd / 3;
      }
      if (s == s0) return;
      ST[q] = s;
      const unsigned tot = (unsigned)(nl + nw + nb); if (!tot) return;
      const unsigned base = atomic_add_u(CNT, tot);
      const float hs = f2 == 3 ? snapHeight(gi, gj, sd, g.h) : 0.8f * g.h;
      for (unsigned k = 0; k < tot; k++) {
        const unsigned id = base + k;
        const uint32_t r1 = thash(id, 17u, sd), r2 = thash(id, 29u, sd), r3 = thash(id, 43u, sd);
        const int what = (int)k < nl ? 0 : ((int)k < nl + nw ? 1 : 2);
        unsigned char kind; float vt, sz; pieceOf(what, leafy, hf(r1 * 7u + 3u), hf(r2 * 5u + 1u), kind, vt, sz);
        float x, y, z;
        if (what == 2) { const float a = 6.2831853f * hf(r1); x = g.x + 0.4f * cosf(a); y = g.y + 0.4f * sinf(a); z = hs * hf(r3); }
        else {
          const float a = 6.2831853f * hf(r1), rr = g.rc * sqrtf(hf(r2));
          x = g.x + rr * cosf(a); y = g.y + rr * sinf(a); z = g.zc + 0.8f * g.rz * (2 * hf(r3) - 1);
        }
        DP.put(id, x, y, z, 0.35f * uc, 0.35f * vc, 1.f + 2.f * hf(r3 * 3u + 2u), vt, sz, kind);
      }
    });
    // buildings under the domain now: the roof goes at city_break (x strength), the building at 1.7 x that.
    // Damage takes a few seconds: the roof peels off from the windward edge (BPEEL), a destroyed building
    // comes down (BCOLL), and the pieces fly off from where it is happening, step by step.
    if (dmg && nB > 0) {
      const LandView LV = view.L; const int* OWN = bown; unsigned char* BST = bst; float* BTM = btm; float* BDIR = bdir; unsigned char* BFR = bfrom;
      const float cbk = (float)p.city_break; const int ndb = (int)p.city_debris;
      pfor(nB, LAMBDA(long e) {
        const unsigned char s0 = BST[e]; if (s0 == 0) return;
        const float tau0 = tnow - BTM[e];
        if (s0 == 3 && !(tau0 >= 0 && tau0 < BCOLL)) return;
        const int q = OWN[e]; const int ti = q % LV.TNW + LV.TI0, tj = q / LV.TNW + LV.TJ0;
        Town T; townAt(LV.TC, LV.seed, ti, tj, T);
        const long loc = e - LV.tbase[q]; const int w2 = 2 * T.n, Li = (int)(loc % w2) - T.n, Lj = (int)(loc / w2) - T.n;
        float x, y; fromTown(T, (Li + 0.5f) * T.lu, (Lj + 0.5f) * T.lv, x, y);
        if (x - sx < -50 || y - sy < -50 || x - sx > Lx + 50 || y - sy > Ly + 50) return;
        Bldg B; if (!lotBuilding(T, LV.seed, LV.fields, Li, Lj, B)) return;
        fromTown(T, B.bu, B.bv, x, y);
        const float xg = x - sx, yg = y - sy;
        if (xg < 0 || yg < 0 || xg >= Lx || yg >= Ly) return;
        int ii = (int)(xg * idx), jj = (int)(yg * idx); if (ii > NX - 1) ii = NX - 1; if (jj > NY - 1) jj = NY - 1;
        if (EG[(long)jj * NX + ii] > 0.5f) return;
        const float hz = fminf(B.hr, 60.f), kz = zIndex(ZLC, hz, Hm);
        const float uc = sampleStag(U, NX, NY, NZ, xg * idx, yg * idx - 0.5f, kz) + um, vc = sampleStag(V, NX, NY, NZ, xg * idx - 0.5f, yg * idx, kz) + vm;
        unsigned char ns = s0;
        if (s0 != 3) {
          const float spd = sqrtf(uc * uc + vc * vc);
          const float r = hf(thash((uint32_t)e, 0x6b43a9b5u, sd ^ (0x2545f491u * (uint32_t)(sec + 1))));
          const float gust = gusts ? spd * (1.f + 0.4f / logf(fmaxf(hz, 2.f)) * 2.4f * 2.5f * r * r) : spd;
          const float lim = cbk * B.strength;
          if (gust >= 1.7f * lim) ns = 3; else if (gust >= lim) ns = 2;
          if (ns < s0) ns = s0;
        }
        float t0 = BTM[e]; unsigned char from = BFR[e]; float wd = BDIR[e];
        if (ns != s0) { BST[e] = ns; t0 = BTM[e] = tnow; from = BFR[e] = s0; wd = BDIR[e] = atan2f(vc, uc); }
        const float Ta = ns == 3 ? BCOLL : BPEEL, tau = tnow - t0;
        if (!(tau >= 0 && tau < Ta)) return;
        // this step's share of the pieces: shingles and boards from the roof, then everything
        const int total = ns == 3 ? ndb - (from == 2 ? ndb / 3 : 0) : ndb / 3;
        const int n = (int)floorf(total * fminf(dt, Ta - tau) / Ta + hf(thash((uint32_t)e, stepId, sd ^ 0x31415u)));
        if (n <= 0) return;
        const unsigned base = atomic_add_u(CNT, (unsigned)n);
        const float wx = cosf(wd), wy = sinf(wd), wu = T.ca * wx + T.sa * wy, wv = -T.sa * wx + T.ca * wy;
        const float ext = B.hu * fabsf(wu) + B.hv * fabsf(wv), f = tau / Ta;
        Bldg Bn = B; damaged(Bn, from);
        const float ztop = Bn.hr + (1.2f - Bn.hr) * f * f;   // a collapsing building's top, coming down
        for (int k = 0; k < n; k++) {
          const unsigned id = base + (unsigned)k;
          const uint32_t r1 = thash(id, 53u, sd), r2 = thash(id, 59u, sd), r3 = thash(id, 61u, sd);
          float pu = B.hu * (2 * hf(r1) - 1), pv = B.hv * (2 * hf(r1 * 3u + 1u) - 1), pz;
          if (ns == 2) {   // along the peel line, moving downwind across the roof
            const float sh = (-1 + 2 * f) * ext - (pu * wu + pv * wv);
            pu = fminf(fmaxf(pu + sh * wu, -B.hu), B.hu); pv = fminf(fmaxf(pv + sh * wv, -B.hv), B.hv);
            pz = B.hw + (B.hr - B.hw + 0.4f) * hf(r3);
          } else pz = 0.5f + fmaxf(ztop - 0.5f, 0.5f) * hf(r3);
          float pxp, pyp; fromTown(T, B.bu + pu, B.bv + pv, pxp, pyp);
          unsigned char kind; float vt, sz; pieceOf(3, false, hf(r2), hf(r2 * 5u + 1u), kind, vt, sz);
          DP.put(id, pxp, pyp, pz, 0.25f * uc, 0.25f * vc, 2.f + 3.f * hf(r3 * 3u + 1u), vt, sz, kind);
        }
      });
    }
    // power poles: lean over at 1.25 x tree_break (x their strength) at 9 m, go down at 1.4 x
    if (dmg && npl > 0) {
      const float *PLX = plx, *PLY = ply; float *PLD = pld, *PLT = plt; unsigned char *PLS = pls, *PLP = plp;
      pfor(npl, LAMBDA(long k) {
        const unsigned char s0 = PLS[k]; if (s0 == 2) return;
        const float xg = PLX[k] - sx, yg = PLY[k] - sy;
        if (xg < 0 || yg < 0 || xg >= Lx || yg >= Ly) return;
        int ii = (int)(xg * idx), jj = (int)(yg * idx); if (ii > NX - 1) ii = NX - 1; if (jj > NY - 1) jj = NY - 1;
        if (EG[(long)jj * NX + ii] > 0.5f) return;
        const float kz = zIndex(ZLC, 9.f, Hm);
        const float uc = sampleStag(U, NX, NY, NZ, xg * idx, yg * idx - 0.5f, kz) + um, vc = sampleStag(V, NX, NY, NZ, xg * idx - 0.5f, yg * idx, kz) + vm;
        const float spd = sqrtf(uc * uc + vc * vc);
        const float r = hf(thash((uint32_t)k, 0x51ed2u, sd ^ (0x2545f491u * (uint32_t)(sec + 1))));
        const float gust = gusts ? spd * (1.f + 0.4f / logf(9.f) * 2.4f * 2.5f * r * r) : spd;
        const float lim = 1.25f * brk * (0.85f + 0.3f * hf(thash((uint32_t)k, 77u, sd ^ 0x9e37u)));
        unsigned char ns = s0;
        if (gust >= 1.4f * lim) ns = 2; else if (gust >= lim) ns = 1;
        if (ns <= s0) return;
        PLP[k] = s0; PLS[k] = ns; PLT[k] = tnow;
        if (s0 == 0) PLD[k] = atan2f(vc, uc);
      });
    }
    // the pieces in the air: they lag the wind by their response time (vt / g) and fall at vt; each also
    // feels its own slowly changing gusts (the eddies of the model's turbulence, ~4 s long), so they swirl
    // smoothly instead of jittering. Out of the domain they ride the wind at its edge until they land or
    // are 2 km away. On the ground, strong wind picks them up again now and then.
    const float TL = 4.f, sig = fminf(sqrtf(kt / TL), 6.f) * 3.4f;
    unsigned char *PST = pst; float *PX = px, *PY = py, *PZ = pz, *PVX = pvx, *PVY = pvy, *PVZ = pvz, *PVT = pvt;
    pfor(NP, LAMBDA(long s) {
      const unsigned char stt = PST[s]; if (!stt) return;
      float x = PX[s], y = PY[s], z = PZ[s];
      const float xg = x - sx, yg = y - sy;
      const bool inside = xg >= 0 && yg >= 0 && xg < Lx && yg < Ly;
      if (stt == 2) {   // lying on the ground
        if (!inside) return;
        float uc, vc; sfcWind(U, V, NX, NY, idx, um, vm, xg, yg, uc, vc);
        const float spd = sqrtf(uc * uc + vc * vc);
        if (spd < 0.7f * brk || hf(thash((uint32_t)s, stepId, sd ^ 0x1b873593u)) > 0.4f * dt) return;
        PST[s] = 1; PVX[s] = 0.3f * uc; PVY[s] = 0.3f * vc; PVZ[s] = 0.15f * spd; PZ[s] = 0.5f;
        return;
      }
      const float out = fmaxf(fmaxf(-xg, xg - Lx), fmaxf(-yg, yg - Ly));
      if (out > 2000.f) { PST[s] = 0; return; }   // gone with the wind
      const float xs = fminf(fmaxf(xg, 0.f), Lx - 1.f), ys = fminf(fmaxf(yg, 0.f), Ly - 1.f);
      const float kc = zIndex(ZLC, z, Hm), kw = zIndex(ZLW, z, Hm);   // stretched levels
      float ua = sampleStag(U, NX, NY, NZ, xs * idx, ys * idx - 0.5f, kc) + um;
      float va = sampleStag(V, NX, NY, NZ, xs * idx - 0.5f, ys * idx, kc) + vm;
      float wa = sampleStag(W, NX, NY, NZ + 1, xs * idx - 0.5f, ys * idx - 0.5f, kw) * (out > 0 ? expf(-out / 300.f) : 1.f);
      const float ph = (float)(s & 8191) * 1.37f, tl = tnow / TL;
      ua += sig * (vnoise2(tl, ph, sd ^ 0x101u) - 0.5f); va += sig * (vnoise2(tl, ph, sd ^ 0x202u) - 0.5f); wa += 0.5f * sig * (vnoise2(tl, ph, sd ^ 0x303u) - 0.5f);
      // inertia: the velocity relaxes to the wind (+ fall speed) with response time vt/g (exact for any dt)
      const float vt = PVT[s], e = expf(-dt * 9.81f / vt), wt = wa - vt;
      const float vx = ua + (PVX[s] - ua) * e, vy = va + (PVY[s] - va) * e, vz = wt + (PVZ[s] - wt) * e;
      x += vx * dt; y += vy * dt; z += vz * dt;
      float nvx = vx, nvy = vy, nvz = vz; unsigned char ns = 1;
      if (z <= 0) { z = 0; nvx = nvy = nvz = 0; ns = 2; }
      if (z > Hm) { z = Hm; nvz = 0; }
      PX[s] = x; PY[s] = y; PZ[s] = z; PVX[s] = nvx; PVY[s] = nvy; PVZ[s] = nvz; PST[s] = ns;
    });
    // the dust cloud: each cell takes the dust from where its air came from this step (the wind's path back,
    // falling at 1 m/s); the wind near the ground lifts more where it passes 0.65 x tree_break, and the dust
    // thins out within a minute or so (mixing into clear air), fast above 250 m where the coarse dirt falls out, and leaves
    // through the open sides
    if (dust) {
      const real *D0 = dust, *ZC = m.zcen; real* D1 = dust2; const long nh = (long)NX * NY;
      const float dxm = (float)m.dx, s0 = 0.65f * brk, eg = fminf(1.f, dt / 8.f);
      pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long q) {
        const long rem = q - k * nh, r = k * nh + (long)j * NX;
        const int ie = i + 1 < NX ? i + 1 : i, jn = j + 1 < NY ? j + 1 : j;
        const float ua = 0.5f * (U[q] + U[r + ie]), va = 0.5f * (V[q] + V[k * nh + (long)jn * NX + i]), wa = 0.5f * (W[q] + W[q + nh]);
        float gi = i - ua * dt / dxm, gj = j - va * dt / dxm, gk = zIndex(ZLC, (float)ZC[k] - (wa - 1.f) * dt, Hm);
        gi = fminf(fmaxf(gi, 0.f), (float)(NX - 1)); gj = fminf(fmaxf(gj, 0.f), (float)(NY - 1)); gk = fminf(fmaxf(gk, 0.f), (float)(NZ - 1));
        const int i0 = (int)gi, j0 = (int)gj, k0 = (int)gk, i1 = i0 + 1 < NX ? i0 + 1 : i0, j1 = j0 + 1 < NY ? j0 + 1 : j0, k1 = k0 + 1 < NZ ? k0 + 1 : k0;
        const float a = gi - i0, b = gj - j0, c = gk - k0;
        auto bil = [&](int kk) {
          const real* L = D0 + kk * nh;
          const float f0 = L[(long)j0 * NX + i0] + a * (L[(long)j0 * NX + i1] - L[(long)j0 * NX + i0]);
          const float f1 = L[(long)j1 * NX + i0] + a * (L[(long)j1 * NX + i1] - L[(long)j1 * NX + i0]);
          return f0 + b * (f1 - f0);
        };
        const float f0 = bil(k0);
        float d = (f0 + c * (bil(k1) - f0)) * expf(-dt * (1.f / 60.f + fmaxf((float)ZC[k] - 250.f, 0.f) / 3000.f));
        if (k == 0) {   // lifted off the ground by the ground-relative wind
          const float ug = ua + um, vg = va + vm, e = sqrtf(ug * ug + vg * vg) / s0 - 1.f;
          if (e > 0) d += 4.f * fminf(e, 1.f) * dt;
        }
        d *= 1.f - EG[rem] * eg;
        D1[q] = d > 40.f ? 40.f : d;
      });
      dust2 = dust; dust = D1;
    }
  }

  double treesDown() const {
    if (!on) return 0;
    const unsigned char* ST = st;
    return reduce((long)TW * TH, RSUM, LAMBDA(long q) { return (double)((ST[q] & 3) >= 2); });
  }
  double treesDebarked() const {
    if (!on) return 0;
    const unsigned char* ST = st;
    return reduce((long)TW * TH, RSUM, LAMBDA(long q) { return (double)((ST[q] & TS_DEBARK) != 0); });
  }
  double debrisFlying() const {
    if (!on) return 0;
    const unsigned char* PST = pst;
    return reduce(NP, RSUM, LAMBDA(long q) { return (double)(PST[q] == 1); });
  }

  double buildingsHit() const {   // roof torn off or destroyed
    if (!nB) return 0;
    const unsigned char* B = bst; return reduce(nB, RSUM, LAMBDA(long q) { return (double)(B[q] >= 2); });
  }
  double buildingsDestroyed() const {
    if (!nB) return 0;
    const unsigned char* B = bst; return reduce(nB, RSUM, LAMBDA(long q) { return (double)(B[q] == 3); });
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
    s.bst.resize(nB); if (nB) to_host(s.bst.data(), bst, nB);
    s.plx.resize(npl); s.ply.resize(npl); s.pld.resize(npl); s.pls.resize(npl);
    s.dust.resize(ndust); if (ndust) to_host(s.dust.data(), dust, ndust);
    if (npl) { to_host(s.plx.data(), plx, npl); to_host(s.ply.data(), ply, npl); to_host(s.pld.data(), pld, npl); to_host(s.pls.data(), pls, npl); }
  }
};
