// ============================================================================
// VortexLab 3D model: dry Boussinesq, incompressible flow on an Arakawa C-grid
// (staggered like CM1). Open sides, rigid ground and lid.
// Prognostic: u, v, w, buoyancy b, ground fog (a tracer that is refilled near the
// ground). Sides (sides = open, the default): truly open. The last grid column and
// row are outside the domain (they hold the boundary values), the wind normal to a
// side and everything else has zero gradient across it (outflow leaves, inflow
// carries the air at the edge in), the total in- and outflow is kept in balance,
// and the pressure solve has no flow through the sides' faces (a cosine transform,
// done with one real 2D FFT, fft.h). sides = wrap: periodic, with
// an optional edge zone where the flow is relaxed to the background state.
//   * RK3 (Wicker-Skamarock) with an adaptive time step (CFL target)
//   * 5th/3rd-order upwind advection (CM1 default), 6th-order hyperdiffusion
//   * constant-K or Smagorinsky turbulence, free/no-slip/semi-slip ground
//   * pressure projection at every RK stage: FFT in x and y, tridiagonal in z
//   * "slow" tendencies (turbulence, numerical diffusion, drag, damping) are
//     computed at the first RK stage and held for the other two, as in CM1
// Port of the browser model that preceded this program (same equations).
// ============================================================================
#pragma once
#include "backend.h"
#include "fft.h"
#include "params.h"

const double G_ = 9.81, TH0 = 300, RHO = 1.1;

// ---------------------------------------------------------------- stencils ----
// neighbor index for i in [-n, 2n): periodic for n > 0 (any grid size); n < 0: open sides, the index
// clamped to [0, -n - 1] (zero gradient beyond the boundary)
HD inline int wrp(int i, int n) {
  if (n < 0) return i < 0 ? 0 : (i >= -n ? -n - 1 : i);
  return i < 0 ? i + n : (i >= n ? i - n : i);
}
// periodic upwind derivative (undivided) from 7 values centered on q0
HD inline real upP(real m3, real m2, real m1, real q0, real p1, real p2, real p3, real c, int ord) {
  switch (ord) {
    case 5: return c >= 0 ? (-2 * m3 + 15 * m2 - 60 * m1 + 20 * q0 + 30 * p1 - 3 * p2) / 60
                          : (3 * m2 - 30 * m1 - 20 * q0 + 60 * p1 - 15 * p2 + 2 * p3) / 60;
    case 3: return c >= 0 ? (m2 - 6 * m1 + 3 * q0 + 2 * p1) / 6 : (-2 * m1 - 3 * q0 + 6 * p1 - p2) / 6;
    case 1: return c >= 0 ? q0 - m1 : p1 - q0;
    default: return R(0.5) * (p1 - m1);
  }
}
// x-derivative along a row (row points at the start of the row), y-derivative within a level (pl = level start)
HD inline real dXf(const real* row, int i, int pX, real c, int ord) {
  return upP(row[wrp(i - 3, pX)], row[wrp(i - 2, pX)], row[wrp(i - 1, pX)], row[i], row[wrp(i + 1, pX)], row[wrp(i + 2, pX)], row[wrp(i + 3, pX)], c, ord);
}
HD inline real dYf(const real* pl, int j, int i, int NX, int pY, real c, int ord) {
  return upP(pl[(long)(wrp(j - 3, pY)) * NX + i], pl[(long)(wrp(j - 2, pY)) * NX + i], pl[(long)(wrp(j - 1, pY)) * NX + i], pl[(long)j * NX + i],
             pl[(long)(wrp(j + 1, pY)) * NX + i], pl[(long)(wrp(j + 2, pY)) * NX + i], pl[(long)(wrp(j + 3, pY)) * NX + i], c, ord);
}
// horizontal 6th-order hyperdiffusion (x and y), normalized like CM1's kdiff6
HD inline real h6f(const real* pl, int j, int i, int NX, int pX, int pY) {
  const real* row = pl + (long)j * NX; const real c0 = row[i];
  const real x6 = row[wrp(i + 3, pX)] + row[wrp(i - 3, pX)] - 6 * (row[wrp(i + 2, pX)] + row[wrp(i - 2, pX)]) + 15 * (row[wrp(i + 1, pX)] + row[wrp(i - 1, pX)]) - 20 * c0;
  const real y6 = pl[(long)(wrp(j + 3, pY)) * NX + i] + pl[(long)(wrp(j - 3, pY)) * NX + i] - 6 * (pl[(long)(wrp(j + 2, pY)) * NX + i] + pl[(long)(wrp(j - 2, pY)) * NX + i])
                + 15 * (pl[(long)(wrp(j + 1, pY)) * NX + i] + pl[(long)(wrp(j - 1, pY)) * NX + i]) - 20 * c0;
  return (x6 + y6) / 64;
}
HD inline real lapHf(const real* pl, int j, int i, int NX, int pX, int pY, real idx2) {
  const real* row = pl + (long)j * NX;
  return (row[wrp(i + 1, pX)] + row[wrp(i - 1, pX)] + pl[(long)(wrp(j + 1, pY)) * NX + i] + pl[(long)(wrp(j - 1, pY)) * NX + i] - 4 * row[i]) * idx2;
}
// bounded (vertical) upwind derivative; falls back to lower order near the ground and lid
HD inline real upB(const real* q, long c, long s, int i, int N, real cc, int ord) {
  if (ord == 5) {
    if (cc >= 0) { if (i >= 3 && i + 2 <= N) return (-2 * q[c - 3 * s] + 15 * q[c - 2 * s] - 60 * q[c - s] + 20 * q[c] + 30 * q[c + s] - 3 * q[c + 2 * s]) / 60; }
    else { if (i >= 2 && i + 3 <= N) return (3 * q[c - 2 * s] - 30 * q[c - s] - 20 * q[c] + 60 * q[c + s] - 15 * q[c + 2 * s] + 2 * q[c + 3 * s]) / 60; }
  }
  if (ord >= 3) {
    if (cc >= 0) { if (i >= 2) return (q[c - 2 * s] - 6 * q[c - s] + 3 * q[c] + 2 * q[c + s]) / 6; }
    else { if (i + 2 <= N) return (-2 * q[c - s] - 3 * q[c] + 6 * q[c + s] - q[c + 2 * s]) / 6; }
  }
  if (ord == 2) return R(0.5) * (q[c + s] - q[c - s]);
  return cc >= 0 ? q[c] - q[c - s] : q[c + s] - q[c];
}
HD inline real zDeriv(const real* q, long idx, long s, int k, int kmax, real c, int ord) {
  if (k == 0) return c >= 0 ? R(0) : q[idx + s] - q[idx];
  if (k == kmax) return c >= 0 ? q[idx] - q[idx - s] : R(0);
  return upB(q, idx, s, k, kmax, c, ord);
}
// vertical hyperdiffusion: highest even order that fits, zero on the boundary levels
HD inline real hyperZ(const real* q, long c, long s, int i, int N) {
  if (i <= 0 || i >= N) return 0;
  if (i - 3 >= 0 && i + 3 <= N) return (q[c + 3 * s] + q[c - 3 * s] - 6 * (q[c + 2 * s] + q[c - 2 * s]) + 15 * (q[c + s] + q[c - s]) - 20 * q[c]) / 64;
  if (i - 2 >= 0 && i + 2 <= N) return -(q[c + 2 * s] + q[c - 2 * s] - 4 * (q[c + s] + q[c - s]) + 6 * q[c]) / 16;
  return (q[c + s] + q[c - s] - 2 * q[c]) / 4;
}

// Open sides: face e (0 .. 2 (NXp + NYp) - 1) of level k: west faces (u at i = 0), east (u at i = NXp),
// south (v at j = 0), north (v at j = NYp). Returns its outflow (m/s); d != 0: lowers the outflow by d.
HD inline real sideFace(real* U, real* V, int k, long e, int NX, int NXp, int NYp, long nh, real d) {
  const long pl = k * nh;
  if (e < NYp) { real& u = U[pl + e * NX]; u += d; return -u; }
  e -= NYp; if (e < NYp) { real& u = U[pl + e * NX + NXp]; u -= d; return u; }
  e -= NYp; if (e < NXp) { real& v = V[pl + e]; v += d; return -v; }
  e -= NXp; { real& v = V[pl + (long)NYp * NX + e]; v -= d; return v; }
}

// Inflow turbulence (the cell perturbation method of Munoz-Esparza et al.): the buoyancy is pushed by a
// steady random amount in blocks of blk x blk cells (and about as tall) in a strip 3 blocks wide along the
// sides (starting b0 cells in), below ztop; new values every period. Returns -1..1, or 0 outside the strip.
// The value comes from a hash of the block, the period number and the seed: the same on every machine and
// after a restart, with no state to keep.
HD inline real turbBlock(int i, int j, real z, int NXp, int NYp, int b0, int blk, real bz, real ztop, uint32_t period, uint32_t seed) {
  if (z >= ztop) return 0;
  int d = i < NXp - 1 - i ? i : NXp - 1 - i; const int dj = j < NYp - 1 - j ? j : NYp - 1 - j; if (dj < d) d = dj;   // cells from the nearest side
  if (d < b0 || d >= b0 + 3 * blk) return 0;   // open sides: the column and row outside the domain have d < 0
  const uint32_t h = thash(thash((uint32_t)(i / blk), (uint32_t)(j / blk), (uint32_t)(z / bz)), period, seed);
  return 2 * (real)hf(h) - 1;
}

// Seeded PRNG (mulberry32), so a seed gives the same noise on every machine
struct Mulberry32 {
  uint32_t a;
  explicit Mulberry32(uint32_t s) : a(s) {}
  double next() {
    a += 0x6D2B79F5u; uint32_t t = a;
    t = (t ^ (t >> 15)) * (1u | t);
    t = (t + ((t ^ (t >> 7)) * (61u | t))) ^ t;
    return (double)(t ^ (t >> 14)) / 4294967296.0;
  }
};

// Vortex tracker (host side): finds the strongest compact vortex in a field of low-level vertical
// vorticity (cyclonic positive) and follows it from one call to the next.
//  1. the vorticity smoothed over ~100 m, so one noisy cell does not count as a vortex;
//  2. the strongest smoothed peak within 800 m of the last center, unless one elsewhere is more than
//     twice as strong (then the old vortex has died or a stronger one took over);
//  3. the center: vorticity-weighted mean position, only within ~250 m of that peak, of the points above
//     30% of the peak, so other vortices and vorticity along the gust fronts do not pull it away.
// The grid is periodic, so all distances wrap around.
struct VortexTracker {
  double cx = std::nan(""), cy = std::nan("");   // the last center on the grid (m), or NaN
  void reset() { cx = cy = std::nan(""); }
  // z: nx * ny values; zmin: the weakest smoothed vorticity that counts as a vortex (1/s). False: none
  // (cx, cy keep the last center).
  bool update(const float* z, int nx, int ny, double dx, double zmin) {
    const int r = std::max(1, std::min(4, (int)lround(50 / dx)));   // box half-width: ~100 m across
    auto wrap = [](int i, int n) { return ((i % n) + n) % n; };
    std::vector<float> rows((size_t)nx * ny), sm((size_t)nx * ny);   // box mean: along x, then along y
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
      float a = 0; for (int o = -r; o <= r; o++) a += z[(long)j * nx + wrap(i + o, nx)]; rows[(long)j * nx + i] = a;
    }
    const float inv = 1.f / ((2 * r + 1) * (2 * r + 1));
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
      float a = 0; for (int o = -r; o <= r; o++) a += rows[(long)wrap(j + o, ny) * nx + i]; sm[(long)j * nx + i] = a * inv;
    }
    const bool have = cx == cx && cy == cy;
    const double ci0 = have ? cx / dx - 0.5 : 0, cj0 = have ? cy / dx - 0.5 : 0, Rs = 800 / dx;
    long gq = 0, lq = -1;
    for (long q = 0; q < (long)nx * ny; q++) {
      if (sm[q] > sm[gq]) gq = q;
      if (have) {
        double di = fabs((q % nx) - ci0), dj = fabs((q / nx) - cj0); di = std::min(di, nx - di); dj = std::min(dj, ny - dj);
        if (di * di + dj * dj <= Rs * Rs && (lq < 0 || sm[q] > sm[lq])) lq = q;
      }
    }
    const long pq = (lq >= 0 && sm[lq] >= 0.5f * sm[gq]) ? lq : gq;
    if (!(sm[pq] > zmin)) return false;
    // the center: around the peak only
    const int pi = (int)(pq % nx), pj = (int)(pq / nx), rc = std::max(2, (int)lround(250 / dx));
    float zp = 0;
    for (int b = -r; b <= r; b++) for (int a = -r; a <= r; a++) zp = std::max(zp, z[(long)wrap(pj + b, ny) * nx + wrap(pi + a, nx)]);
    const double thr = 0.3 * zp; double sw = 0, si = 0, sj = 0;
    for (int b = -rc; b <= rc; b++) for (int a = -rc; a <= rc; a++) {
      if (a * a + b * b > rc * rc) continue;
      const double w = z[(long)wrap(pj + b, ny) * nx + wrap(pi + a, nx)] - thr; if (w <= 0) continue;
      sw += w; si += w * a; sj += w * b;
    }
    const double fi = pi + (sw > 0 ? si / sw : 0), fj = pj + (sw > 0 ? sj / sw : 0);
    cx = (fmod(fi + nx, nx) + 0.5) * dx; cy = (fmod(fj + ny, ny) + 0.5) * dx;
    return true;
  }
};

// a fog patch (host side): grows, lives and fades at its own place; (x, y) is its position at time tref
struct FogPatch { double x, y, r, t0, life, tref; };
// what a restart file holds of the model (host copies)
struct ModelState {
  double t = 0, dt = 0, umove = 0, vmove = 0; long nstep = 0; uint32_t prng = 1;
  std::vector<FogPatch> patches;
  std::vector<float> u, v, w, b, tr, phi;
};

struct Diag { double t, dt; long step; double sfcmax, smax, zvsfc, zvmax, pmin, wmax, wmin, ke, cx, cy; };

// Vertical grid: level thickness grows linearly from dz_bot at the ground to 2 H/nz - dz_bot at
// the top (so the top levels are never more than twice the even spacing). dz_bot = 0: 0.4 x H/nz.
// Returns "" or what is wrong.
inline double dzBottom(const Params& p) { return p.dz_bot > 0 ? p.dz_bot : 0.4 * p.H * 1000 / p.nz; }
inline std::string verticalGrid(const Params& p, std::vector<double>& zw) {
  const int NZ = (int)p.nz; const double H = p.H * 1000, even = H / NZ, b = dzBottom(p);
  if (b >= 2 * even) { char e[200]; snprintf(e, sizeof e, "dz_bot (%g m) must be less than 2 H / nz = %g m (0 = automatic)", b, 2 * even); return e; }
  const double t = 2 * even - b;
  zw.assign(NZ + 1, 0);
  for (int k = 0; k < NZ; k++) zw[k + 1] = zw[k] + (NZ > 1 ? b + (t - b) * k / (NZ - 1.0) : H);
  for (int k = 0; k <= NZ; k++) zw[k] *= H / zw[NZ];   // exactly H
  return "";
}
struct Model3D {
  Params p;
  int NX = 0, NY = 0, NZ = 0; long nh = 0, n = 0, nw = 0, nq = 0;   // nq: half-spectrum values per level
  // open sides: cells 0..NXp-1, 0..NYp-1 are the domain (the last column and row hold boundary values);
  // PX, PY: the period passed to the stencils (negative: open); FX, FY: 2 NXp, 2 NYp with open sides (the cosine modes are those of a grid twice as wide), else NX, NY
  bool open = false; int NXp = 0, NYp = 0, PX = 0, PY = 0, FX = 0, FY = 0; real* mir = 0; float* lsd = 0;
  double dx = 0, dz = 0, Lx = 0, Ly = 0, H = 0;
  int ord = 5;
  // device arrays
  real *u = 0, *v = 0, *w = 0, *b = 0, *tr = 0, *u1 = 0, *v1 = 0, *w1 = 0, *b1 = 0, *tr1 = 0;
  real *u2 = 0, *v2 = 0, *w2 = 0, *b2 = 0, *tr2 = 0, *su = 0, *sv = 0, *sw = 0, *sb = 0, *st = 0;
  real *uc = 0, *vc = 0, *wc = 0, *K = 0, *phi = 0, *bf = 0, *cpz = 0;
  real *Ub = 0, *Vbg = 0, *rdc = 0, *rdw = 0, *lamH = 0, *fogz = 0, *fogev = 0, *edge = 0, *fogxy = 0;
  real *idzc = 0, *idzw = 0, *zcen = 0, *alz = 0, *auz = 0, *cdm = 0;   // 1/thickness at centers and w levels, center heights, tridiagonal, drag per column
  float *zlutC = 0, *zlutW = 0;                                        // height -> fractional level index (centers, w levels)
  std::vector<double> zcH, zwH, dzcH;                                  // the vertical grid (host)
  double dzmin = 0;
  real *cda = 0, *caz = 0;   // canopy drag: Cd*a*cover per column (1/m), and the fraction of each level inside the canopy
  bool canopy = false;       // set by the terrain when there is canopy drag
  real *cdb = 0, *cbh = 0;   // buildings: Cd * frontal area density per column (1/m), and their mean height (m)
  bool bldg = false;         // set by the terrain when there are buildings
  typedef FogPatch Patch;
  VortexTracker vtrack;   // the vortex center for the time series
  std::vector<Patch> patches; std::vector<real> edgeH, fogxyH; Mulberry32 prng{ 1 }; double fogUpdated = -1e30;
  cplx* ft = 0; float* lev = 0; float* fbuf = 0;
  FFT2Batch fft; DCT2Batch dct;   // the pressure solve's transforms: periodic (wrap sides) or cosine (open sides)
  // state
  double umove = 0, vmove = 0;   // grid motion over the ground (follow_domain), m/s
  double t = 0, dt = 0, maxU = 0, maxW = 0, maxWr = 0, maxK = 0, dtLimit = 0; long nstep = 0; bool blown = false;
  uint32_t turbPeriod = 0;   // inflow turbulence: which set of random values is in use (from t)

  // memory needed on the device (bytes): model arrays, output buffer, cuFFT work area
  static double deviceBytes(const Params& set) {
    const Params q = withSurface(set);   // no tree cells when the surface is off
    const double c = q.nx * q.ny * q.nz, cw = q.nx * q.ny * (q.nz + 1);
    const double cells = q.trees > 0.5 || q.city > 0.5 ? std::min(16e6, pow(4000 * q.L / 7.0, 2) * std::max(1.0, q.ny / q.nx)) : 0;   // tree cells (the domain and its scenery), 5 bytes each
    const bool op = q.sides < 0.5; const int fx = op ? 2 * ((int)q.nx - 1) : (int)q.nx, fy = op ? 2 * ((int)q.ny - 1) : (int)q.ny;
    // open sides: the cosine modes' spectrum is twice as large (cpz + ft: 3 reals per value), plus the transform's work array
    const double extra = op ? 3 * ((double)(q.nx - 1) * (q.ny - 1) - q.ny * (q.nx / 2 + 1)) * q.nz + (double)(q.nx - 1) * (q.ny - 1) * q.nz : 0;
    return (24 * c + 5 * cw + 2 * q.nx * q.ny + extra) * sizeof(real) + 9 * c * 4
           + (op ? 0.0 : FFT2Batch::workBytes((int)q.nx, (int)q.ny, (int)q.nz)) + cells * 5 + (1 << 18) * 33.0;
  }

  // rs: continue from a restart (the state replaces the initial conditions)
  void init(const Params& prm, const ModelState* rs = nullptr) {
    p = prm;
    NX = (int)p.nx; NY = (int)p.ny; NZ = (int)p.nz;
    Lx = p.L * 1000; dx = Lx / NX; Ly = NY * dx; H = p.H * 1000; dz = H / NZ;   // dz: the mean spacing
    verticalGrid(p, zwH);
    zcH.resize(NZ); dzcH.resize(NZ);
    for (int k = 0; k < NZ; k++) { zcH[k] = 0.5 * (zwH[k] + zwH[k + 1]); dzcH[k] = zwH[k + 1] - zwH[k]; }
    dzmin = *std::min_element(dzcH.begin(), dzcH.end());
    open = p.sides < 0.5; NXp = open ? NX - 1 : NX; NYp = open ? NY - 1 : NY;
    PX = open ? -NX : NX; PY = open ? -NY : NY; FX = open ? 2 * NXp : NX; FY = open ? 2 * NYp : NY;
    nh = (long)NX * NY; n = nh * NZ; nw = nh * (NZ + 1); nq = open ? (long)NXp * NYp : (long)NY * (NX / 2 + 1);   // spectrum values per level
    static const int orders[4] = { 5, 3, 2, 1 }; ord = orders[(int)p.adv];
    umove = p.follow_domain > 0.5 ? 0.5 * (p.usfc + p.utop) : 0; vmove = 0;
    if (rs) { umove = rs->umove; vmove = rs->vmove; }   // the grid keeps moving as it did
    u = dalloc<real>(n); v = dalloc<real>(n); w = dalloc<real>(nw); b = dalloc<real>(n); tr = dalloc<real>(n);
    u1 = dalloc<real>(n); v1 = dalloc<real>(n); w1 = dalloc<real>(nw); b1 = dalloc<real>(n); tr1 = dalloc<real>(n);
    u2 = dalloc<real>(n); v2 = dalloc<real>(n); w2 = dalloc<real>(nw); b2 = dalloc<real>(n); tr2 = dalloc<real>(n);
    su = dalloc<real>(n); sv = dalloc<real>(n); sw = dalloc<real>(nw); sb = dalloc<real>(n); st = dalloc<real>(n);
    uc = dalloc<real>(n); vc = dalloc<real>(n); wc = dalloc<real>(n); K = dalloc<real>(n); phi = dalloc<real>(n);
    bf = dalloc<real>(nw); cpz = dalloc<real>(nq * NZ); ft = dalloc<cplx>(nq * NZ); lev = dalloc<float>(NZ + 1);
    fbuf = dalloc<float>(9 * n);
    Ub = dalloc<real>(NZ); Vbg = dalloc<real>((long)NZ * NX); rdc = dalloc<real>(NZ); rdw = dalloc<real>(NZ + 1); lamH = dalloc<real>(nq);
    fogz = dalloc<real>(NZ); fogev = dalloc<real>(NZ); edge = dalloc<real>(nh); fogxy = dalloc<real>(nh);
    cda = dalloc<real>(nh); caz = dalloc<real>(NZ); canopy = false; cdb = dalloc<real>(nh); cbh = dalloc<real>(nh); bldg = false;
    idzc = dalloc<real>(NZ); idzw = dalloc<real>(NZ + 1); zcen = dalloc<real>(NZ); alz = dalloc<real>(NZ); auz = dalloc<real>(NZ); cdm = dalloc<real>(nh);
    zlutC = dalloc<float>(1025); zlutW = dalloc<float>(1025);
    if (open) { mir = dalloc<real>(nq * NZ); lsd = dalloc<float>(NZ + 1); dct.init(NXp, NYp, NZ, mir, ft); }
    else fft.init(NX, NY, NZ);
    hostSetup();
    t = 0; nstep = 0; dt = std::min(1.0, p.dtmax); blown = false;
    maxU = 0; maxW = 0; maxK = p.kconst;
    if (rs) loadState(*rs);
    else { applySides(u, v, w, b, tr); project(u, v, w, 1); real* ph = phi; pfor(n, LAMBDA(long i) { ph[i] = 0; }); }
    maxima(u, v, w);
  }

  // drag coefficient of the lowest level over roughness z0 (m): (kappa / ln(z1 / z0))^2; z0 = 0: the cd setting
  double surfaceCd(double z0) const {
    if (z0 <= 0) return p.cd;
    const double z1 = std::max(zcH[0], 2 * z0); const double a = 0.4 / log(z1 / z0); return a * a;
  }

  // ---- restart: copy the state to the host, or back ----
  template <class T> static void fromDev(std::vector<float>& h, const T* d, long cnt) {
    std::vector<T> tmp(cnt); to_host(tmp.data(), d, cnt); h.assign(tmp.begin(), tmp.end());
  }
  template <class T> static void toDev(T* d, const std::vector<float>& h) {
    std::vector<T> tmp(h.begin(), h.end()); to_dev(d, tmp.data(), tmp.size());
  }
  void saveState(ModelState& s) const {
    s.t = t; s.dt = dt; s.umove = umove; s.vmove = vmove; s.nstep = nstep; s.prng = prng.a; s.patches = patches;
    fromDev(s.u, u, n); fromDev(s.v, v, n); fromDev(s.w, w, nw); fromDev(s.b, b, n); fromDev(s.tr, tr, n); fromDev(s.phi, phi, n);
  }
  void loadState(const ModelState& s) {
    toDev(u, s.u); toDev(v, s.v); toDev(w, s.w); toDev(b, s.b); toDev(tr, s.tr); toDev(phi, s.phi);
    t = s.t; nstep = s.nstep; dt = s.dt > 0 ? s.dt : dt;
    // fog patches carry on where they were (unless their number changed: then new ones form)
    if (p.fog_mode > 0.5 && s.patches.size() == patches.size()) { patches = s.patches; prng.a = s.prng; }
    fogUpdated = -1e30; updateFogSources(t, false);
  }

  void release() {
    real** a[] = { &u, &v, &w, &b, &tr, &u1, &v1, &w1, &b1, &tr1, &u2, &v2, &w2, &b2, &tr2, &su, &sv, &sw, &sb, &st,
                   &uc, &vc, &wc, &K, &phi, &bf, &cpz, &Ub, &Vbg, &rdc, &rdw, &lamH, &fogz, &fogev, &edge, &fogxy, &cda, &caz, &cdb, &cbh,
                   &idzc, &idzw, &zcen, &alz, &auz, &cdm };
    for (auto q : a) dfree(*q);
    dfree(zlutC); dfree(zlutW);
    dfree(ft); dfree(lev); dfree(fbuf); if (mir) { dfree(mir); dfree(lsd); dct.release(); }
  }

  // Base state, forcing, damping, eigenvalues and initial conditions (computed on the host)
  void hostSetup() {
    // eigenvalues of the horizontal Laplacian on the half spectrum (kx <= NX/2)
    // (open sides: of the cosine modes, kx < NXp, ky < NYp; sin(pi k / 2N) instead of sin(pi k / N))
    const int NXh = open ? NXp : NX / 2 + 1, nyk = open ? NYp : NY; std::vector<real> h(nq);
    for (int ky = 0; ky < nyk; ky++) for (int kx = 0; kx < NXh; kx++) {
      const double sx = sin(VL_PI * kx / FX), sy = sin(VL_PI * ky / FY);
      h[(long)ky * NXh + kx] = (real)(-4 / (dx * dx) * (sx * sx + sy * sy));
    }
    to_dev(lamH, h.data(), nq);
    const std::vector<double>& zc = zcH; const std::vector<double>& zw = zwH;
    {   // vertical metrics: 1/thickness of each cell and of the spacing between centers (ghost spacing at the ends)
      std::vector<real> ic(NZ), iw(NZ + 1), zz(NZ), al(NZ, 0), au(NZ, 0);
      for (int k = 0; k < NZ; k++) { ic[k] = (real)(1 / dzcH[k]); zz[k] = (real)zc[k]; }
      iw[0] = (real)(1 / dzcH[0]); iw[NZ] = (real)(1 / dzcH[NZ - 1]);
      for (int k = 1; k < NZ; k++) iw[k] = (real)(1 / (zc[k] - zc[k - 1]));
      for (int k = 0; k < NZ; k++) { if (k > 0) al[k] = ic[k] * iw[k]; if (k < NZ - 1) au[k] = ic[k] * iw[k + 1]; }   // d/dz(dphi/dz) stencil
      to_dev(idzc, ic.data(), NZ); to_dev(idzw, iw.data(), NZ + 1); to_dev(zcen, zz.data(), NZ); to_dev(alz, al.data(), NZ); to_dev(auz, au.data(), NZ);
      // lookup tables: height -> fractional index of centers / w levels
      std::vector<float> lc(1025), lw(1025);
      for (int q = 0; q <= 1024; q++) {
        const double z = H * q / 1024.0;
        int k = 0; while (k < NZ - 1 && zc[k + 1] <= z) k++;
        lc[q] = (float)(z < zc[0] ? (z - zc[0]) / dzcH[0] : (k < NZ - 1 ? k + (z - zc[k]) / (zc[k + 1] - zc[k]) : NZ - 1 + (z - zc[NZ - 1]) / dzcH[NZ - 1]));
        int kw = 0; while (kw < NZ - 1 && zw[kw + 1] <= z) kw++;
        lw[q] = (float)(kw + (z - zw[kw]) / dzcH[kw]);
      }
      to_dev(zlutC, lc.data(), 1025); to_dev(zlutW, lw.data(), 1025);
      // surface drag coefficient per column: log law with the roughness z0 at the lowest level (or cd)
      std::vector<real> c(nh, (real)surfaceCd(p.z0));
      to_dev(cdm, c.data(), nh);
    }
    // base wind U(z), Rayleigh damping
    std::vector<real> ub(NZ), rc(NZ), rw(NZ + 1);
    // base wind relative to the grid (the grid moves at umove, vmove; CM1 imove)
    for (int k = 0; k < NZ; k++) ub[k] = (real)(p.usfc + (p.utop - p.usfc) * zc[k] / H - umove);
    const double zd = p.zd * 1000;
    auto rdf = [&](double z) { return (p.irdamp > 0.5 && zd < H && z > zd) ? p.rdalpha * 0.5 * (1 - cos(VL_PI * (z - zd) / (H - zd))) : 0.0; };
    for (int k = 0; k < NZ; k++) rc[k] = (real)rdf(zc[k]);
    for (int k = 0; k <= NZ; k++) rw[k] = (real)rdf(zw[k]);
    // shear line: background v(x, z) on the v faces (x = (i + 1/2) dx), apart from the grid motion.
    // Open sides: a tanh step across the middle. Wrap sides: the wind turns back across the sides
    // (where the edge zone is), so the profile repeats smoothly.
    std::vector<real> vg((long)NZ * NX, 0);
    if (p.shear_dv != 0) {
      const double hw = std::max(p.shear_width * 1000, dx) / 2, dep = p.shear_depth * 1000, x0 = Lx / 2;
      for (int k = 0; k < NZ; k++) {
        double fz = 1;
        if (dep > 0) { const double a = (zc[k] - 0.8 * dep) / (0.4 * dep); fz = a <= 0 ? 1 : a >= 1 ? 0 : 0.5 * (1 + cos(VL_PI * a)); }
        for (int i = 0; i < NX; i++) {
          const double x = (i + 0.5) * dx - x0;
          const double s = open ? tanh(x / hw) : tanh(x / hw) - tanh((x - Lx / 2) / hw) - tanh((x + Lx / 2) / hw);
          vg[(long)k * NX + i] = (real)(0.5 * p.shear_dv * s * fz);
        }
      }
    }
    to_dev(Vbg, vg.data(), (long)NZ * NX);
    to_dev(Ub, ub.data(), NZ); to_dev(rdc, rc.data(), NZ); to_dev(rdw, rw.data(), NZ + 1);
    // steady buoyancy forcing on w levels
    std::vector<real> hb(nw, 0);
    if (p.forcing > 0.5) {
      const double rf = p.frad * 1000, z1 = (p.fzc - p.fdep / 2) * 1000, z2 = (p.fzc + p.fdep / 2) * 1000, xc = Lx / 2, yc = Ly / 2;
      for (int k = 0; k <= NZ; k++) {
        const double z = zw[k]; if (z <= z1 || z >= z2) continue;
        const double fz = pow(sin(VL_PI * (z - z1) / (z2 - z1)), 2);
        for (int j = 0; j < NY; j++) for (int i = 0; i < NX; i++) {
          const double x = (i + 0.5) * dx - xc, y = (j + 0.5) * dx - yc;
          hb[k * nh + (long)j * NX + i] = (real)(p.fB * fz * exp(-(x * x + y * y) / (rf * rf)));
        }
      }
    }
    to_dev(bf, hb.data(), nw);
    // ground fog source profile; open-side edge zone (1 at the boundary, 0 inside the domain)
    std::vector<real> fz(NZ), eg(nh);
    const double fd = std::max(p.fog_depth * 1000, 1e-3);
    for (int k = 0; k < NZ; k++) fz[k] = (real)(0.5 * (1 - tanh((zc[k] - fd) / (0.3 * fd))));
    fz[0] = 1;   // the fog always fills at least the lowest grid level
    // evaporation rate of lifted fog: ramps up over 300 m above fog_top (to 1/20 s)
    std::vector<real> fe(NZ, 0);
    if (p.fog_top > 0) for (int k = 0; k < NZ; k++) { const double a = (zc[k] - p.fog_top * 1000) / 300; fe[k] = (real)(a <= 0 ? 0 : (a >= 1 ? 1 : a * a) / 20.0); }
    to_dev(fogev, fe.data(), NZ);
    const double band = open ? 0 : p.edge * std::min(Lx, Ly);   // the edge zone: wrap-around sides only
    for (int j = 0; j < NY; j++) for (int i = 0; i < NX; i++) {
      const double x = (i + 0.5) * dx, y = (j + 0.5) * dx, dd = std::min(std::min(x, Lx - x), std::min(y, Ly - y));
      // smooth ramp: barely felt where the zone starts, full strength at the boundary (cos^4), so
      // outgoing flow is absorbed gradually instead of hitting a wall and bouncing back
      const double s = band > 0 && dd < band ? 0.5 * (1 + cos(VL_PI * dd / band)) : 0;
      eg[(long)j * NX + i] = (real)(s * s);
    }
    to_dev(fogz, fz.data(), NZ); to_dev(edge, eg.data(), nh);
    edgeH = eg; fogxyH.assign(nh, 0);
    prng = Mulberry32((uint32_t)llround(p.seed) * 7919u + 17u); patches.clear();
    updateFogSources(0, true);
    // initial vortex, warm bubble, noise, fog
    std::vector<real> hu(n), hv(n), hbb(n), ht(n);
    Mulberry32 rnd((uint32_t)llround(p.seed) ? (uint32_t)llround(p.seed) : 1u);
    const double Rm = p.rmax * 1000, Vm = p.vmax, L = std::min(Lx, Ly), xc = Lx / 2, yc = Ly / 2;
    const int vt = (int)p.vtype;
    auto vtan = [&](double r) -> double {
      if (vt == 1) return r < Rm ? Vm * r / Rm : Vm * Rm / r;
      if (vt == 2) return r > 0 ? Vm * (Rm / r) * (1 - exp(-1.2564 * (r / Rm) * (r / Rm))) / (1 - exp(-1.2564)) : 0;
      return 0;
    };
    auto taper = [&](double r) -> double { return r < 0.35 * L ? 1 : r < 0.5 * L ? pow(cos(0.5 * VL_PI * (r - 0.35 * L) / (0.15 * L)), 2) : 0; };
    auto swirl = [&](double x, double y) -> double { const double r = hypot(x, y); return r > 1e-9 ? vtan(r) * taper(r) / r : 0; };
    for (int k = 0; k < NZ; k++) {
      const double z = zc[k];
      for (int j = 0; j < NY; j++) for (int i = 0; i < NX; i++) {
        const long idx = k * nh + (long)j * NX + i;
        { const double x = i * dx - xc, y = (j + 0.5) * dx - yc; hu[idx] = (real)(ub[k] - swirl(x, y) * y); }
        { const double x = (i + 0.5) * dx - xc, y = j * dx - yc; hv[idx] = (real)(swirl(x, y) * x + vg[(long)k * NX + i] - vmove); }
        const double x = (i + 0.5) * dx - xc, y = (j + 0.5) * dx - yc;
        double bb = 0;
        if (p.bub_dt > 0) {
          const double d = sqrt((x * x + y * y) / pow(p.bub_rh * 1000, 2) + pow((z - p.bub_zc * 1000) / (p.bub_rv * 1000), 2));
          if (d < 1) bb = G_ * p.bub_dt / TH0 * pow(cos(0.5 * VL_PI * d), 2);
        }
        if (p.pert > 0 && z < 0.5 * H) bb += G_ * p.pert / TH0 * (2 * rnd.next() - 1);
        hbb[idx] = (real)bb;
        ht[idx] = fz[k] * fogxyH[(long)j * NX + i];
      }
    }
    to_dev(u, hu.data(), n); to_dev(v, hv.data(), n); to_dev(b, hbb.data(), n); to_dev(tr, ht.data(), n);
  }

  // Open sides, before each projection: the boundary values (zero gradient across the sides: the face
  // normal to a side and the column and row outside the domain copy their inner neighbors), then the
  // in- and outflow balanced (rigid ground and lid: what comes in must go out) by a uniform change of
  // the normal wind on all the sides' faces.
  void applySides(real* U, real* V, real* W, real* B, real* TR) {
    if (!open) return;
    const int NX_ = NX, NY_ = NY, NXp_ = NXp, NYp_ = NYp; const long nh_ = nh, ne = (long)NX + NY;
    // only the cells along the sides: e < NY: (0, e) and (NX - 1, e); else (e - NY, 0) and (e - NY, NY - 1).
    // Every value is copied from a cell strictly inside, so the order does not matter.
    pfor(ne * NZ, LAMBDA(long q) {
      const long e = q % ne; const int k = (int)(q / ne); const long pl = k * nh_;
      for (int s2 = 0; s2 < 2; s2++) {
        const int i = e < NY_ ? (s2 ? NX_ - 1 : 0) : (int)(e - NY_), j = e < NY_ ? (int)e : (s2 ? NY_ - 1 : 0);
        const long idx = pl + (long)j * NX_ + i;
        { const int si = i == 0 ? 1 : (i == NX_ - 1 ? NX_ - 2 : i), sj = j == NY_ - 1 ? NY_ - 2 : j; if (si != i || sj != j) U[idx] = U[pl + (long)sj * NX_ + si]; }
        { const int sj = j == 0 ? 1 : (j == NY_ - 1 ? NY_ - 2 : j), si = i == NX_ - 1 ? NX_ - 2 : i; if (si != i || sj != j) V[idx] = V[pl + (long)sj * NX_ + si]; }
        const int si = i == NX_ - 1 ? NX_ - 2 : i, sj = j == NY_ - 1 ? NY_ - 2 : j;
        if (si != i || sj != j) {
          const long src = pl + (long)sj * NX_ + si; B[idx] = B[src]; TR[idx] = TR[src];
          if (k > 0) W[idx] = W[src];   // w levels 1..NZ-1 (ground and lid stay 0)
        }
      }
    });
    // the net outflow through the sides (m/s summed over the faces, times the level thickness)
    const long nb = 2L * (NXp + NYp); const real* IZC = idzc;
    const double out = reduce(nb * NZ, RSUM, LAMBDA(long q) {
      const int k = (int)(q / nb); return (double)(sideFace(U, V, k, q % nb, NX_, NXp_, NYp_, nh_, R(0)) / IZC[k]); });
    const real d = (real)(out / (2.0 * (NXp + NYp) * H));   // the mean outflow speed through the sides
    pfor(nb * NZ, LAMBDA(long q) { const int k = (int)(q / nb); sideFace(U, V, k, q % nb, NX_, NXp_, NYp_, nh_, d); });
  }

  // Make (u,v,w) non-divergent: solve lap(phi) = div(u)/cdt, then u -= cdt grad(phi)
  void project(real* U, real* V, real* W, double cdt_) {
    const int NX_ = NX, NZ_ = NZ, pX = PX, pY = PY; const long nh_ = nh, nq_ = nq;
    const real idx1 = (real)(1 / dx), icdt = (real)(1 / cdt_), cdt = (real)cdt_;
    cplx* F = ft; real* PH = phi; real* CP = cpz; const real* LH = lamH; float* LV = lev;
    const real *IZC = idzc, *IZW = idzw, *AL = alz, *AU = auz;
    pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {
      const long rem = idx - k * nh_; (void)rem;
      const long r = k * nh_ + (long)j * NX_, rp = k * nh_ + (long)(wrp(j + 1, pY)) * NX_;
      PH[idx] = ((U[r + (wrp(i + 1, pX))] - U[idx]) * idx1 + (V[rp + i] - V[idx]) * idx1 + (W[idx + nh_] - W[idx]) * IZC[k]) * icdt;
    });
    const int NXp_ = NXp, NYp_ = NYp;
    if (open) {   // cosine modes (no flow through the sides' faces): the coefficients in PH (compact), solved level by level
      dct.forward(PH, NX, nh, PH);
      const real scl = (real)(1.0 / ((double)NXp * NYp));
      pfor(nq, LAMBDA(long m) {
        if (m == 0) { for (int k = 0; k < NZ_; k++) PH[k * nq_] = 0; return; }
        const real lam = LH[m]; real d = 0;
        for (int k = 0; k < NZ_; k++) {   // Thomas algorithm (real modes)
          const real bk = -(AL[k] + AU[k]) + lam, fr = PH[k * nq_ + m] * scl;
          if (k == 0) { CP[m] = AU[0] / bk; d = fr / bk; }
          else { const real mm = bk - AL[k] * CP[(k - 1) * nq_ + m]; CP[k * nq_ + m] = AU[k] / mm; d = (fr - AL[k] * d) / mm; }
          PH[k * nq_ + m] = d;
        }
        for (int k = NZ_ - 2; k >= 0; k--) PH[k * nq_ + m] -= CP[k * nq_ + m] * PH[(k + 1) * nq_ + m];
      });
      dct.inverse(PH, PH, NX, nh);
      pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {   // the boundary column and row copy their neighbors
        if (i < NXp_ && j < NYp_) return;
        PH[idx] = PH[k * nh_ + (long)(j < NYp_ ? j : NYp_ - 1) * NX_ + (i < NXp_ ? i : NXp_ - 1)];
      });
    } else {
    fft.forward(PH, F);
    const real scale = (real)(1.0 / ((double)NX * NY));
    pfor(nq, LAMBDA(long m) {
      if (m == 0) { for (int k = 0; k < NZ_; k++) { F[k * nq_].re = 0; F[k * nq_].im = 0; } return; }
      const real lam = LH[m];
      real dr = 0, di = 0;
      for (int k = 0; k < NZ_; k++) {   // Thomas algorithm, forward sweep (in place); lower AL, upper AU
        const real bk = -(AL[k] + AU[k]) + lam;
        const real fr = F[k * nq_ + m].re * scale, fi = F[k * nq_ + m].im * scale;
        if (k == 0) { CP[m] = AU[0] / bk; dr = fr / bk; di = fi / bk; }
        else { const real mm = bk - AL[k] * CP[(k - 1) * nq_ + m]; CP[k * nq_ + m] = AU[k] / mm; dr = (fr - AL[k] * dr) / mm; di = (fi - AL[k] * di) / mm; }
        F[k * nq_ + m].re = dr; F[k * nq_ + m].im = di;
      }
      for (int k = NZ_ - 2; k >= 0; k--) {
        F[k * nq_ + m].re -= CP[k * nq_ + m] * F[(k + 1) * nq_ + m].re;
        F[k * nq_ + m].im -= CP[k * nq_ + m] * F[(k + 1) * nq_ + m].im;
      }
    });
    fft.inverse(F, PH);
    }
    // all three gradients in one pass
    pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {
      const long r = k * nh_ + (long)j * NX_, rm = k * nh_ + (long)(wrp(j - 1, pY)) * NX_;
      const real ph = PH[idx];
      U[idx] -= cdt * (ph - PH[r + (wrp(i - 1, pX))]) * idx1;
      V[idx] -= cdt * (ph - PH[rm + i]) * idx1;
      if (k > 0) W[idx] -= cdt * (ph - PH[idx - nh_]) * IZW[k];
    });
    if (NZ > 1 && !open) {   // remove any level-mean w (the m = 0 mode is not touched by the solve)
      level_sum(NZ - 1, nh, LAMBDA(int k, long q) { return W[(k + 1) * nh_ + q]; }, LV);
      const real inh = (real)(1.0 / nh);
      pfor3(NX, NY, NZ - 1, LAMBDA(int i, int j, int k, long q) { W[q + nh_] -= LV[k] * inh; });
    }
    if (NZ > 1 && open) {
      // the level-mean w (not touched by the solve) from what flows in and out through the sides: the mean w at
      // the top of level k = at its bottom minus its net outflow per area (0 at the top: the flows are balanced)
      float* LO = lsd;
      level_sum(NZ, 2L * (NXp + NYp), LAMBDA(int k, long e) { return (float)sideFace(U, V, k, e, NX_, NXp_, NYp_, nh_, R(0)); }, LO);
      level_sum(NZ - 1, nh, LAMBDA(int k, long q) {
        const int i = (int)(q % NX_), j = (int)(q / NX_); return i < NXp_ && j < NYp_ ? (float)W[(k + 1) * nh_ + q] : 0.f; }, LV);
      const real inA = (real)(1.0 / ((double)NXp * NYp)), dxr = (real)dx; const int NZ_ = NZ; const real* IZC = idzc;
      pfor(1, LAMBDA(long) {   // LO[k] becomes the change of the level-mean w that level k + 1 needs
        real wb = 0;
        for (int k = 0; k < NZ_ - 1; k++) { wb -= (real)LO[k] * inA / (dxr * IZC[k]); LO[k] = (float)(wb - LV[k] * inA); }   // outflow * dx * dz / area
      });
      pfor3(NX, NY, NZ - 1, LAMBDA(int i, int j, int k, long q) { W[q + nh_] += LO[k]; });
    }
  }

  // cell-centered winds (for the turbulence model and the output)
  void centers(const real* U, const real* V, const real* W) {
    const int NX_ = NX, pX = PX, pY = PY; const long nh_ = nh;
    real* UC = uc; real* VC = vc; real* WC = wc;
    pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {
      const long rem = idx - k * nh_; (void)rem;
      const long r = k * nh_ + (long)j * NX_, rp = k * nh_ + (long)(wrp(j + 1, pY)) * NX_;
      UC[idx] = R(0.5) * (U[idx] + U[r + (wrp(i + 1, pX))]); VC[idx] = R(0.5) * (V[idx] + V[rp + i]); WC[idx] = R(0.5) * (W[idx] + W[idx + nh_]);
    });
  }
  // max |u|, |v| and |w| for the time step (NaN counts as huge, so a blow-up is caught)
  void maxima(const real* U, const real* V, const real* W) {
    maxU = reduce(n, RMAX, LAMBDA(long i) { const float a = fmaxf(fabsf((float)U[i]), fabsf((float)V[i])); return a == a ? a : 1e30f; });
    maxW = reduce(n, RMAX, LAMBDA(long i) { const float a = fabsf((float)W[i]); return a == a ? a : 1e30f; });
    const real* IZW = idzw; const long nh_ = nh;   // vertical CFL: |w| / spacing, level by level
    maxWr = reduce(nw, RMAX, LAMBDA(long i) { const float a = fabsf((float)W[i]) * (float)IZW[i / nh_]; return a == a ? a : 1e30f; });
  }

  void computeK(const real* B) {
    const real kc = (real)p.kconst;
    real* KK = K;
    if (p.sgs < 0.5) { pfor(n, LAMBDA(long i) { KK[i] = kc; }); maxK = p.kconst; return; }
    const int NX_ = NX, NZ_ = NZ, pX = PX, pY = PY; const long nh_ = nh;
    const real dx_ = (real)dx, cs2 = (real)(p.cs * p.cs), Pr = (real)p.pr, n2 = (real)p.n2;
    const real* UC = uc; const real* VC = vc; const real* WC = wc; const real *ZC = zcen, *IZC = idzc;
    pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {
      const long rem = idx - k * nh_; (void)rem;
      const long ku = k < NZ_ - 1 ? nh_ : 0, kd = k > 0 ? nh_ : 0;
      real dzz = ZC[k + (ku ? 1 : 0)] - ZC[k - (kd ? 1 : 0)]; if (dzz == 0) dzz = 1 / IZC[k];
      const real dzk = 1 / IZC[k], L2 = cs2 * (real)cbrt((double)(dx_ * dx_ * dzk)) * (real)cbrt((double)(dx_ * dx_ * dzk));
      const real Kcap = R(7.5) * (dx_ < dzk ? dx_ * dx_ : dzk * dzk);   // 0.15 min(dx, dz)^2 / 0.02
      const long r = k * nh_ + (long)j * NX_, rp = k * nh_ + (long)(wrp(j + 1, pY)) * NX_, rm = k * nh_ + (long)(wrp(j - 1, pY)) * NX_;
      const long e = r + (wrp(i + 1, pX)), wv = r + (wrp(i - 1, pX)), nn = rp + i, s = rm + i;
      const real ux = (UC[e] - UC[wv]) / (2 * dx_), uy = (UC[nn] - UC[s]) / (2 * dx_), uz = (UC[idx + ku] - UC[idx - kd]) / dzz;
      const real vx = (VC[e] - VC[wv]) / (2 * dx_), vy = (VC[nn] - VC[s]) / (2 * dx_), vz = (VC[idx + ku] - VC[idx - kd]) / dzz;
      const real wx = (WC[e] - WC[wv]) / (2 * dx_), wy = (WC[nn] - WC[s]) / (2 * dx_), wz = (WC[idx + ku] - WC[idx - kd]) / dzz;
      const real S2 = 2 * (ux * ux + vy * vy + wz * wz) + (uy + vx) * (uy + vx) + (uz + wx) * (uz + wx) + (vz + wy) * (vz + wy);
      const real N2 = n2 + (B[idx + ku] - B[idx - kd]) / dzz;
      real arg = S2 - N2 / Pr; if (arg < 0) arg = 0;
      real kk = kc + L2 * std::sqrt(arg); if (kk > Kcap) kk = Kcap;
      KK[idx] = kk;
    });
    maxK = reduce(n, RMAX, LAMBDA(long i) { return (float)KK[i]; });
  }

  // One RK stage: from the stage state (U, V, W, B, TR) compute the tendencies T and write
  // D = (u, v, w, b, tr at the start of the step) + c * T into (DU, DV, DW, DB, DTR).
  // D must not be the stage state (neighbors are read from it); it may be the start state.
  // `slow`: recompute the slow terms. `red`: refresh the max winds. `clampFog`: no negative fog.
  void stage(const real* U, const real* V, const real* W, const real* B, const real* TR, double dt_, bool slow, bool red,
             double c_, real* DU, real* DV, real* DW, real* DB, real* DTR, bool clampFog) {
    if (red) maxima(U, V, W);
    if (slow) { centers(U, V, W); computeK(B); }
    const real c = (real)c_; const bool clampF = clampFog;
    const real *U0 = u, *V0 = v, *W0 = w, *B0 = b, *TR0 = tr;
    const int NX_ = NX, NZ_ = NZ, pX = PX, pY = PY; const long nh_ = nh;
    const int o = ord; const real f = (real)p.fcor, N2 = (real)p.n2, iPr = (real)(1 / p.pr);
    const real *IZC = idzc, *IZW = idzw, *CDM = cdm;
    const real k6 = dt_ > 0 ? (real)(p.kdiff6 / dt_) : R(0);
    const bool semi = p.bbc > 1.5; const real gs = (p.bbc > 0.5 && p.bbc < 1.5) ? R(-1) : R(1);
    // grid motion: the ground moves at (-um, -vm) relative to the grid; vb is the background v on the grid
    const real um = (real)umove, vm = (real)vmove, vb = (real)(-vmove);
    const real idx2 = (real)(1 / (dx * dx)), idx1 = (real)(1 / dx);
    const real *KK = K, *BF = bf, *UB = Ub, *VBG = Vbg, *RDC = rdc, *RDW = rdw, *FZ = fogz, *FE = fogev, *EG = edge, *FXY = fogxy;
    const real itau = (real)(1 / p.fog_time), iedge = (real)(dt_ > 0 ? std::min(1.0 / 8, 0.5 / dt_) : 1.0 / 8), iburn = p.fog_mode > 0.5 ? (real)(1 / p.fog_patch_life) : R(0);
    real *SU = su, *SV = sv, *SW = sw, *SB = sb, *ST = st;
    // inflow turbulence: the push (m/s3) that adds up to +-turb_amp in a block over one period; it starts where the wrap sides' edge zone ends
    const real tpush = (real)(G_ / TH0 * p.turb_amp / p.turb_time), tbz = (real)(p.turb_block * dx), tztop = (real)(0.5 * H);
    const int tblk = (int)p.turb_block, tb0 = open ? 0 : (int)ceil(p.edge * std::min(Lx, Ly) / dx - 0.5), NXp_ = NXp, NYp_ = NYp;
    const uint32_t tper = turbPeriod, tseed = (uint32_t)llround(p.seed) * 0x9e3779b9u ^ 0x7a3b1c5du;
    const real *CDA = canopy ? cda : nullptr, *CAZ = caz, *CDB = bldg ? cdb : nullptr, *CBH = cbh, *ZCN = zcen;
    const real rlim = dt_ > 0 ? (real)(0.8 / dt_) : R(1e30);   // canopy drag can't more than stop the wind in a step
    // ---- u (west face), v (south face), scalars (center) ----
    pfor3_big(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {
      const long rem = idx - k * nh_; (void)rem;
      const long pl = k * nh_, r = pl + (long)j * NX_, rp = pl + (long)(wrp(j + 1, pY)) * NX_, rm = pl + (long)(wrp(j - 1, pY)) * NX_;
      const int iw = wrp(i - 1, pX), ie = wrp(i + 1, pX);
      const real Ubk = UB[k], rdk = RDC[k];
      const real vbv = vb + VBG[(long)k * NX_ + i], vbu = vb + R(0.5) * (VBG[(long)k * NX_ + iw] + VBG[(long)k * NX_ + i]);   // background v at the v and u faces
      // --- u ---
      const real uu = U[idx];
      const real vu = R(0.25) * (V[r + iw] + V[idx] + V[rp + iw] + V[rp + i]);
      const real wu = R(0.25) * (W[r + iw] + W[idx] + W[r + iw + nh_] + W[idx + nh_]);
      const real izc = IZC[k], izu = IZW[k + 1], izd = IZW[k];   // stretched levels: metric at this level, spacing above / below
      real adv = (uu * dXf(U + r, i, pX, uu, o) + vu * dYf(U + pl, j, i, NX_, pY, vu, o)) * idx1 + wu * zDeriv(U, idx, nh_, k, NZ_ - 1, wu, o) * izc;
      if (slow) {
        const real uUp = k < NZ_ - 1 ? U[idx + nh_] : uu, uDn = k > 0 ? U[idx - nh_] : gs * (uu + um) - um;   // no-slip: ground-relative u = 0
        const real Ku = R(0.5) * (KK[idx] + KK[r + iw]);
        real s = Ku * (lapHf(U + pl, j, i, NX_, pX, pY, idx2) + ((uUp - uu) * izu - (uu - uDn) * izd) * izc) - rdk * (uu - Ubk);
        if (k6 != 0) s += k6 * (h6f(U + pl, j, i, NX_, pX, pY) + hyperZ(U, idx, nh_, k, NZ_ - 1));
        if (semi && k == 0) { const real ug = uu + um, vg = vu + vm; s -= R(0.5) * (CDM[rem] + CDM[(long)j * NX_ + iw]) * std::sqrt(ug * ug + vg * vg) * ug * izc; }   // drag on ground-relative wind
        s -= EG[rem] * (uu - Ubk) * iedge;   // open sides: relax to the background state
        if (CDA && CAZ[k] > 0) {   // canopy drag on the ground-relative wind, -Cd a |U| U
          const real ug = uu + um, vg = vu + vm, cdk = R(0.5) * (CDA[rem] + CDA[(long)j * NX_ + iw]) * CAZ[k];
          real rt = cdk * std::sqrt(ug * ug + vg * vg); if (rt > rlim) rt = rlim; s -= rt * ug;
        }
        if (CDB) {   // buildings: form drag up to their height
          const long c2 = (long)j * NX_ + iw; const real cb = R(0.5) * (CDB[rem] + CDB[c2]);
          if (cb > 0) {
            real fr = (R(0.5) * (CBH[rem] + CBH[c2]) - (ZCN[k] - R(0.5) / izc)) * izc; fr = fr < 0 ? R(0) : (fr > 1 ? R(1) : fr);
            const real ug = uu + um, vg = vu + vm; real rt = cb * fr * std::sqrt(ug * ug + vg * vg); if (rt > rlim) rt = rlim; s -= rt * ug;
          }
        }
        SU[idx] = s;
      }
      DU[idx] = U0[idx] + c * (-adv + f * (vu - vbu) + SU[idx]);
      // --- v ---
      const real vv = V[idx];
      const real uv = R(0.25) * (U[rm + i] + U[rm + ie] + U[idx] + U[r + ie]);
      const real wv = R(0.25) * (W[rm + i] + W[idx] + W[rm + i + nh_] + W[idx + nh_]);
      adv = (uv * dXf(V + r, i, pX, uv, o) + vv * dYf(V + pl, j, i, NX_, pY, vv, o)) * idx1 + wv * zDeriv(V, idx, nh_, k, NZ_ - 1, wv, o) * izc;
      if (slow) {
        const real vUp = k < NZ_ - 1 ? V[idx + nh_] : vv, vDn = k > 0 ? V[idx - nh_] : gs * (vv + vm) - vm;
        const real Kv = R(0.5) * (KK[idx] + KK[rm + i]);
        real s = Kv * (lapHf(V + pl, j, i, NX_, pX, pY, idx2) + ((vUp - vv) * izu - (vv - vDn) * izd) * izc) - rdk * (vv - vbv);
        if (k6 != 0) s += k6 * (h6f(V + pl, j, i, NX_, pX, pY) + hyperZ(V, idx, nh_, k, NZ_ - 1));
        if (semi && k == 0) { const real ug = uv + um, vg = vv + vm; s -= R(0.5) * (CDM[rem] + CDM[(long)(wrp(j - 1, pY)) * NX_ + i]) * std::sqrt(ug * ug + vg * vg) * vg * izc; }
        s -= EG[rem] * (vv - vbv) * iedge;
        if (CDA && CAZ[k] > 0) {
          const real ug = uv + um, vg = vv + vm, cdk = R(0.5) * (CDA[rem] + CDA[(long)(wrp(j - 1, pY)) * NX_ + i]) * CAZ[k];
          real rt = cdk * std::sqrt(ug * ug + vg * vg); if (rt > rlim) rt = rlim; s -= rt * vg;
        }
        if (CDB) {
          const long c2 = (long)(wrp(j - 1, pY)) * NX_ + i; const real cb = R(0.5) * (CDB[rem] + CDB[c2]);
          if (cb > 0) {
            real fr = (R(0.5) * (CBH[rem] + CBH[c2]) - (ZCN[k] - R(0.5) / izc)) * izc; fr = fr < 0 ? R(0) : (fr > 1 ? R(1) : fr);
            const real ug = uv + um, vg = vv + vm; real rt = cb * fr * std::sqrt(ug * ug + vg * vg); if (rt > rlim) rt = rlim; s -= rt * vg;
          }
        }
        SV[idx] = s;
      }
      DV[idx] = V0[idx] + c * (-adv - f * (uv - Ubk) + SV[idx]);
      // --- scalars at the cell center ---
      const real ua = R(0.5) * (uu + U[r + ie]), va = R(0.5) * (vv + V[rp + i]), wa = R(0.5) * (W[idx] + W[idx + nh_]);   // cell-center winds
      for (int sc = 0; sc < 2; sc++) {
        const real* q = sc == 0 ? B : TR; const real q0 = q[idx];
        const real a2 = (ua * dXf(q + r, i, pX, ua, o) + va * dYf(q + pl, j, i, NX_, pY, va, o)) * idx1 + wa * zDeriv(q, idx, nh_, k, NZ_ - 1, wa, o) * izc;
        real* sa = sc == 0 ? SB : ST;
        if (slow) {
          const real qUp = k < NZ_ - 1 ? q[idx + nh_] : q0, qDn = k > 0 ? q[idx - nh_] : q0;
          real ss = KK[idx] * iPr * (lapHf(q + pl, j, i, NX_, pX, pY, idx2) + ((qUp - q0) * izu - (q0 - qDn) * izd) * izc);
          if (k6 != 0) ss += k6 * (h6f(q + pl, j, i, NX_, pX, pY) + hyperZ(q, idx, nh_, k, NZ_ - 1));
          if (sc == 0) {
            ss -= (rdk + EG[rem] * iedge) * q0;
            if (tpush != 0) ss += tpush * turbBlock(i, j, ZCN[k], NXp_, NYp_, tb0, tblk, tbz, tztop, tper, tseed);
          }
          else { const real e = EG[rem]; ss += FZ[k] * FXY[rem] * (1 - q0) * itau - (e * iedge + FE[k] + iburn) * q0; }   // fog forming, edge removal, evaporation aloft, burn-off
          sa[idx] = ss;
        }
        if (sc == 0) DB[idx] = B0[idx] + c * (-a2 - N2 * wa + sa[idx]);
        else { const real fq = TR0[idx] + c * (-a2 + sa[idx]); DTR[idx] = clampF && fq < 0 ? R(0) : fq; }
      }
    });
    // ---- w (bottom face of cell k), interior levels 1..NZ-1 (top and bottom stay 0) ----
    if (NZ > 1) pfor3(NX, NY, NZ - 1, LAMBDA(int i, int j, int km, long q) {
      const long idx = q + nh_; const int k = km + 1; const long rem = idx - k * nh_;
      const long pl = k * nh_, pd = pl - nh_, r = pl + (long)j * NX_, rd = pd + (long)j * NX_;
      const long rpu = pl + (long)(wrp(j + 1, pY)) * NX_, rpd = pd + (long)(wrp(j + 1, pY)) * NX_;
      const int ie = wrp(i + 1, pX); const real ww = W[idx];
      const real uw = R(0.25) * (U[rd + i] + U[rd + ie] + U[idx] + U[r + ie]);
      const real vw = R(0.25) * (V[rd + i] + V[rpd + i] + V[idx] + V[rpu + i]);
      const real adv = (uw * dXf(W + r, i, pX, uw, o) + vw * dYf(W + pl, j, i, NX_, pY, vw, o)) * idx1 + ww * zDeriv(W, idx, nh_, k, NZ_, ww, o) * IZW[k];
      if (slow) {
        const real Kw = R(0.5) * (KK[idx] + KK[idx - nh_]);
        real s = Kw * (lapHf(W + pl, j, i, NX_, pX, pY, idx2) + ((W[idx + nh_] - ww) * IZC[k] - (ww - W[idx - nh_]) * IZC[k - 1]) * IZW[k]) - RDW[k] * ww;
        if (k6 != 0) s += k6 * (h6f(W + pl, j, i, NX_, pX, pY) + hyperZ(W, idx, nh_, k, NZ_));
        s -= EG[rem] * ww * iedge;
        SW[idx] = s;
      }
      DW[idx] = W0[idx] + c * (-adv + R(0.5) * (B[idx] + B[idx - nh_]) + BF[idx] + SW[idx]);
    });
  }

  double computeDt() const {
    const double dmin = std::min(dx, dzmin);
    double d = p.dtmax;
    if (maxU > 0) d = std::min(d, p.cfl * dx / maxU);
    if (maxWr > 0) d = std::min(d, p.cfl / maxWr);   // |w| / dz, level by level
    if (maxK > 0) d = std::min(d, 0.15 * dmin * dmin / maxK);
    if (p.n2 > 0) d = std::min(d, 1 / sqrt(p.n2));
    if (dtLimit > 0) d = std::min(d, dtLimit);
    return std::max(d, 1e-4);
  }

  // Where fog forms on the ground (0..1 map, zero in the open-side zone).
  // Layer: everywhere. Patches: soft round patches that fade in and out over their
  // lifetime; a finished patch is replaced by a new one somewhere else.
  void updateFogSources(double tnow, bool first) {
    if (!first && (p.fog_mode < 0.5 || tnow - fogUpdated < 1.0)) return;
    fogUpdated = tnow;
    if (p.fog_mode < 0.5) { for (long q = 0; q < nh; q++) fogxyH[q] = 1 - edgeH[q]; to_dev(fogxy, fogxyH.data(), nh); return; }
    const double band = open ? 0 : p.edge * std::min(Lx, Ly);
    auto spawn = [&](double t0) {
      Patch a; a.r = p.fog_patch_size * 1000 * (0.6 + 0.8 * prng.next()); a.life = p.fog_patch_life * (0.6 + 0.8 * prng.next());
      const double mxp = std::max(0.0, Lx - 2 * band - 2 * a.r), myp = std::max(0.0, Ly - 2 * band - 2 * a.r);
      a.x = (Lx - mxp) / 2 + mxp * prng.next(); a.y = (Ly - myp) / 2 + myp * prng.next(); a.t0 = t0; a.tref = tnow; return a;
    };
    auto pos = [&](const Patch& a, double& x, double& y) { x = a.x - umove * (tnow - a.tref); y = a.y - vmove * (tnow - a.tref); };
    if (first) { const int np = (int)p.fog_patches; for (int i = 0; i < np; i++) { Patch a = spawn(0); a.t0 = tnow - a.life * prng.next(); patches.push_back(a); } }
    for (auto& a : patches) {   // replace patches that have faded, or drifted out with the ground
      double x, y; pos(a, x, y);
      if (tnow >= a.t0 + a.life || x < band - a.r || x > Lx - band + a.r || y < band - a.r || y > Ly - band + a.r) a = spawn(tnow);
    }
    std::fill(fogxyH.begin(), fogxyH.end(), (real)0);
    for (auto& a : patches) {
      const double s = sin(VL_PI * (tnow - a.t0) / a.life), env = s * s;
      double ax, ay; pos(a, ax, ay);
      const int i0 = std::max(0, (int)((ax - 2 * a.r) / dx)), i1 = std::min(NX - 1, (int)((ax + 2 * a.r) / dx));
      const int j0 = std::max(0, (int)((ay - 2 * a.r) / dx)), j1 = std::min(NY - 1, (int)((ay + 2 * a.r) / dx));
      for (int j = j0; j <= j1; j++) for (int i = i0; i <= i1; i++) {
        const double ddx = (i + 0.5) * dx - ax, ddy = (j + 0.5) * dx - ay;
        real& f = fogxyH[(long)j * NX + i]; f = (real)std::min(1.0, f + env * exp(-(ddx * ddx + ddy * ddy) / (a.r * a.r)));
      }
    }
    for (long q = 0; q < nh; q++) fogxyH[q] *= (1 - edgeH[q]);
    to_dev(fogxy, fogxyH.data(), nh);
  }

  void step() {
    updateFogSources(t, false);
    dt = computeDt();
    turbPeriod = (uint32_t)floor(t / p.turb_time);
    // RK3 (Wicker-Skamarock): q1 = q + dt/3 T(q), q2 = q + dt/2 T(q1), q = q + dt T(q2)
    stage(u, v, w, b, tr, dt, true, false, dt / 3, u1, v1, w1, b1, tr1, false);    applySides(u1, v1, w1, b1, tr1); project(u1, v1, w1, dt / 3);
    stage(u1, v1, w1, b1, tr1, dt, false, false, dt / 2, u2, v2, w2, b2, tr2, false); applySides(u2, v2, w2, b2, tr2); project(u2, v2, w2, dt / 2);
    stage(u2, v2, w2, b2, tr2, dt, false, true, dt, u, v, w, b, tr, true);          applySides(u, v, w, b, tr);      project(u, v, w, dt);
    t += dt; nstep++;
    if (!(maxU < 1e6 && maxW < 1e6)) blown = true;
  }

  // Cell-centered vertical vorticity (1/s) of the current state, in v2 (u2 is scratch). Both are RK
  // buffers, free between steps, so the result is valid until the next step.
  const real* centerVorticity() {
    const int NX_ = NX, pX = PX, pY = PY; const long nh_ = nh;
    const real idx1 = (real)(1 / dx); const real *U = u, *V = v; real* CZ = u2; real* ZC = v2;
    pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {   // at the cell corners
      const long r = k * nh_ + (long)j * NX_, rm = k * nh_ + (long)(wrp(j - 1, pY)) * NX_;
      CZ[idx] = (V[idx] - V[r + (wrp(i - 1, pX))] - U[idx] + U[rm + i]) * idx1;
    });
    pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {   // averaged to the centers
      const long r = k * nh_ + (long)j * NX_, rp = k * nh_ + (long)(wrp(j + 1, pY)) * NX_; const int ip = wrp(i + 1, pX);
      ZC[idx] = R(0.25) * (CZ[idx] + CZ[r + ip] + CZ[rp + i] + CZ[rp + ip]);
    });
    return v2;
  }

  // Cell-centered output fields in fbuf (device), in the order of outVars():
  // zvort, winterp, wspd, uinterp, vinterp, prspert, thpert, fog, kmh
  void makeFrame() {
    centers(u, v, w); maxima(u, v, w);
    const int NX_ = NX, pX = PX, pY = PY; const long nh_ = nh, n_ = n;
    const real idx1 = (real)(1 / dx), um = (real)umove, vm = (real)vmove;   // output winds are ground-relative
    const real *U = u, *V = v, *UC = uc, *VC = vc, *WC = wc, *B = b, *BF = bf, *TR = tr, *KK = K, *PH = phi;
    real* CZ = u2;   // scratch: the second RK buffer is free between steps
    float* FB = fbuf; float* LV = lev;
    pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {   // vorticity at cell corners
      const long rem = idx - k * nh_; (void)rem;
      const long r = k * nh_ + (long)j * NX_, rm = k * nh_ + (long)(wrp(j - 1, pY)) * NX_;
      CZ[idx] = (V[idx] - V[r + (wrp(i - 1, pX))] - U[idx] + U[rm + i]) * idx1;
    });
    const real thf = (real)(TH0 / G_);
    pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) {
      const long rem = idx - k * nh_; (void)rem;
      const long r = k * nh_ + (long)j * NX_, rp = k * nh_ + (long)(wrp(j + 1, pY)) * NX_; const int ip = wrp(i + 1, pX);
      const real uu = UC[idx] + um, vv = VC[idx] + vm;
      FB[idx] = (float)(R(0.25) * (CZ[idx] + CZ[r + ip] + CZ[rp + i] + CZ[rp + ip]));
      FB[n_ + idx] = (float)WC[idx];
      FB[2 * n_ + idx] = (float)std::sqrt(uu * uu + vv * vv);
      FB[3 * n_ + idx] = (float)uu;
      FB[4 * n_ + idx] = (float)vv;
      FB[6 * n_ + idx] = (float)((B[idx] + R(0.5) * (BF[idx] + BF[idx + nh_])) * thf);
      FB[7 * n_ + idx] = (float)(TR[idx] < 0 ? R(0) : TR[idx] > 1 ? R(1) : TR[idx]);
      FB[8 * n_ + idx] = (float)KK[idx];
    });
    level_sum(NZ, nh, LAMBDA(int k, long q) { return PH[k * nh_ + q]; }, LV);
    const float pf = (float)(RHO / 100), inh = (float)(1.0 / nh);
    pfor3(NX, NY, NZ, LAMBDA(int i, int j, int k, long idx) { FB[5 * n_ + idx] = pf * ((float)PH[idx] - LV[k] * inh); });
  }

  // Time-series diagnostics from the frame in fbuf (call makeFrame first)
  Diag diagnostics() {
    Diag d; d.t = t; d.dt = dt; d.step = nstep;
    const float* Z = fbuf; const float* Wf = fbuf + n; const float* S = fbuf + 2 * n; const float* P = fbuf + 5 * n;
    d.sfcmax = reduce(nh, RMAX, LAMBDA(long i) { return S[i]; });
    d.smax = reduce(n, RMAX, LAMBDA(long i) { return S[i]; });
    d.zvsfc = reduce(nh, RMAX, LAMBDA(long i) { return Z[i]; });
    d.zvmax = reduce(n, RMAX, LAMBDA(long i) { return Z[i]; });
    d.pmin = reduce(n, RMIN, LAMBDA(long i) { return P[i]; });
    d.wmax = reduce(n, RMAX, LAMBDA(long i) { return Wf[i]; });
    d.wmin = reduce(n, RMIN, LAMBDA(long i) { return Wf[i]; });
    d.ke = reduce(n, RSUM, LAMBDA(long i) { return 0.5 * ((double)S[i] * S[i] + (double)Wf[i] * Wf[i]); }) / n;
    std::vector<float> z0(nh); to_host(z0.data(), fbuf, nh);
    vtrack.update(z0.data(), NX, NY, dx, 0.02);   // keeps the last center when there is no vortex
    d.cx = vtrack.cx + umove * t; d.cy = vtrack.cy + vmove * t;   // position over the ground
    return d;
  }
};
