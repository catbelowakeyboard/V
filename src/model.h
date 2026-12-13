// ============================================================================
// VortexLab 3D model: dry Boussinesq, incompressible flow on an Arakawa C-grid
// (staggered like CM1). Open sides (absorbing edge zone), rigid ground and lid.
// Prognostic: u, v, w, buoyancy b, ground fog (a tracer that is refilled near the
// ground). Open sides: in a zone along the edges everything is relaxed to the calm
// background state within ~20 s, so whatever leaves the box is gone and nothing
// wraps around (the pressure solver itself is periodic).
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
HD inline real dXf(const real* row, int i, int mx, real c, int ord) {
  return upP(row[(i - 3) & mx], row[(i - 2) & mx], row[(i - 1) & mx], row[i], row[(i + 1) & mx], row[(i + 2) & mx], row[(i + 3) & mx], c, ord);
}
HD inline real dYf(const real* pl, int j, int i, int NX, int my, real c, int ord) {
  return upP(pl[(long)((j - 3) & my) * NX + i], pl[(long)((j - 2) & my) * NX + i], pl[(long)((j - 1) & my) * NX + i], pl[(long)j * NX + i],
             pl[(long)((j + 1) & my) * NX + i], pl[(long)((j + 2) & my) * NX + i], pl[(long)((j + 3) & my) * NX + i], c, ord);
}
// horizontal 6th-order hyperdiffusion (x and y), normalized like CM1's kdiff6
HD inline real h6f(const real* pl, int j, int i, int NX, int mx, int my) {
  const real* row = pl + (long)j * NX; const real c0 = row[i];
  const real x6 = row[(i + 3) & mx] + row[(i - 3) & mx] - 6 * (row[(i + 2) & mx] + row[(i - 2) & mx]) + 15 * (row[(i + 1) & mx] + row[(i - 1) & mx]) - 20 * c0;
  const real y6 = pl[(long)((j + 3) & my) * NX + i] + pl[(long)((j - 3) & my) * NX + i] - 6 * (pl[(long)((j + 2) & my) * NX + i] + pl[(long)((j - 2) & my) * NX + i])
                + 15 * (pl[(long)((j + 1) & my) * NX + i] + pl[(long)((j - 1) & my) * NX + i]) - 20 * c0;
  return (x6 + y6) / 64;
}
HD inline real lapHf(const real* pl, int j, int i, int NX, int mx, int my, real idx2) {
  const real* row = pl + (long)j * NX;
  return (row[(i + 1) & mx] + row[(i - 1) & mx] + pl[(long)((j + 1) & my) * NX + i] + pl[(long)((j - 1) & my) * NX + i] - 4 * row[i]) * idx2;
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

// Vortex center on a periodic grid: wrap-aware mean position of the points with
// vorticity above 30% of the maximum, weighted by vorticity.
inline void vortexCenter(const float* z, int nx, int ny, double dx, double& cx, double& cy) {
  float mx = -1e30f; for (long k = 0; k < (long)nx * ny; k++) if (z[k] > mx) mx = z[k];
  const double thr = 0.3 * mx, wx = 2 * VL_PI / nx, wy = 2 * VL_PI / ny;
  double sxs = 0, sxc = 0, sys = 0, syc = 0;
  for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
    const double q = z[(long)j * nx + i]; if (q <= thr) continue;
    sxs += q * sin(wx * i); sxc += q * cos(wx * i); sys += q * sin(wy * j); syc += q * cos(wy * j);
  }
  const double ci = fmod(atan2(sxs, sxc) / wx + nx, nx), cj = fmod(atan2(sys, syc) / wy + ny, ny);
  cx = (ci + 0.5) * dx; cy = (cj + 0.5) * dx;
}

struct Diag { double t, dt; long step; double sfcmax, smax, zvsfc, zvmax, pmin, wmax, wmin, ke, cx, cy; };

struct Model3D {
  Params p;
  int NX = 0, NY = 0, NZ = 0; long nh = 0, n = 0, nw = 0;
  double dx = 0, dz = 0, Lx = 0, Ly = 0, H = 0;
  int ord = 5;
  // device arrays
  real *u = 0, *v = 0, *w = 0, *b = 0, *tr = 0, *u1 = 0, *v1 = 0, *w1 = 0, *b1 = 0, *tr1 = 0;
  real *tu = 0, *tv = 0, *tw = 0, *tb = 0, *tt = 0, *su = 0, *sv = 0, *sw = 0, *sb = 0, *st = 0;
  real *uc = 0, *vc = 0, *wc = 0, *K = 0, *phi = 0, *bf = 0, *cpz = 0;
  real *Ub = 0, *rdc = 0, *rdw = 0, *lamH = 0, *fogz = 0, *fogev = 0, *edge = 0, *fogxy = 0;
  // fog patches (host side): each grows, lives and fades at its own place
  struct Patch { double x, y, r, t0, life; };
  std::vector<Patch> patches; std::vector<real> edgeH, fogxyH; Mulberry32 prng{ 1 }; double fogUpdated = -1e30;
  cplx* ft = 0; double* lev = 0; float* fbuf = 0;
  FFT2Batch fft;
  // state
  double t = 0, dt = 0, maxU = 0, maxW = 0, maxK = 0, dtLimit = 0; long nstep = 0; bool blown = false;

  // memory needed on the device (bytes)
  static double deviceBytes(const Params& q) {
    const double c = q.nx * q.ny * q.nz, cw = q.nx * q.ny * (q.nz + 1);
    return (24 * c + 5 * cw) * sizeof(real) + 9 * c * 4;
  }

  void init(const Params& prm) {
    p = prm;
    NX = (int)p.nx; NY = (int)p.ny; NZ = (int)p.nz;
    Lx = p.L * 1000; dx = Lx / NX; Ly = NY * dx; H = p.H * 1000; dz = H / NZ;
    nh = (long)NX * NY; n = nh * NZ; nw = nh * (NZ + 1);
    static const int orders[4] = { 5, 3, 2, 1 }; ord = orders[(int)p.adv];
    u = dalloc<real>(n); v = dalloc<real>(n); w = dalloc<real>(nw); b = dalloc<real>(n); tr = dalloc<real>(n);
    u1 = dalloc<real>(n); v1 = dalloc<real>(n); w1 = dalloc<real>(nw); b1 = dalloc<real>(n); tr1 = dalloc<real>(n);
    tu = dalloc<real>(n); tv = dalloc<real>(n); tw = dalloc<real>(nw); tb = dalloc<real>(n); tt = dalloc<real>(n);
    su = dalloc<real>(n); sv = dalloc<real>(n); sw = dalloc<real>(nw); sb = dalloc<real>(n); st = dalloc<real>(n);
    uc = dalloc<real>(n); vc = dalloc<real>(n); wc = dalloc<real>(n); K = dalloc<real>(n); phi = dalloc<real>(n);
    bf = dalloc<real>(nw); cpz = dalloc<real>(n); ft = dalloc<cplx>(n); lev = dalloc<double>(NZ + 1);
    fbuf = dalloc<float>(9 * n);
    Ub = dalloc<real>(NZ); rdc = dalloc<real>(NZ); rdw = dalloc<real>(NZ + 1); lamH = dalloc<real>(nh);
    fogz = dalloc<real>(NZ); fogev = dalloc<real>(NZ); edge = dalloc<real>(nh); fogxy = dalloc<real>(nh);
    fft.init(NX, NY, NZ);
    hostSetup();
    project(u, v, w, 1);
    { real* ph = phi; pfor(n, LAMBDA(long i) { ph[i] = 0; }); }
    t = 0; nstep = 0; dt = std::min(1.0, p.dtmax); blown = false;
    maxU = 0; maxW = 0; maxK = p.kconst;
    tend(u, v, w, b, tr, dt, true, true);
  }

  void release() {
    real** a[] = { &u, &v, &w, &b, &tr, &u1, &v1, &w1, &b1, &tr1, &tu, &tv, &tw, &tb, &tt, &su, &sv, &sw, &sb, &st,
                   &uc, &vc, &wc, &K, &phi, &bf, &cpz, &Ub, &rdc, &rdw, &lamH, &fogz, &fogev, &edge, &fogxy };
    for (auto q : a) dfree(*q);
    dfree(ft); dfree(lev); dfree(fbuf);
  }

  // Base state, forcing, damping, eigenvalues and initial conditions (computed on the host)
  void hostSetup() {
    std::vector<real> h(nh);
    for (int ky = 0; ky < NY; ky++) for (int kx = 0; kx < NX; kx++) {
      const double sx = sin(VL_PI * kx / NX), sy = sin(VL_PI * ky / NY);
      h[(long)ky * NX + kx] = (real)(-4 / (dx * dx) * (sx * sx + sy * sy));
    }
    to_dev(lamH, h.data(), nh);
    std::vector<double> zc(NZ), zw(NZ + 1);
    for (int k = 0; k < NZ; k++) zc[k] = (k + 0.5) * dz;
    for (int k = 0; k <= NZ; k++) zw[k] = k * dz;
    // base wind U(z), Rayleigh damping
    std::vector<real> ub(NZ), rc(NZ), rw(NZ + 1);
    for (int k = 0; k < NZ; k++) ub[k] = (real)(p.usfc + (p.utop - p.usfc) * zc[k] / H);
    const double zd = p.zd * 1000;
    auto rdf = [&](double z) { return (p.irdamp > 0.5 && zd < H && z > zd) ? p.rdalpha * 0.5 * (1 - cos(VL_PI * (z - zd) / (H - zd))) : 0.0; };
    for (int k = 0; k < NZ; k++) rc[k] = (real)rdf(zc[k]);
    for (int k = 0; k <= NZ; k++) rw[k] = (real)rdf(zw[k]);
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
    const double band = p.edge * std::min(Lx, Ly);
    for (int j = 0; j < NY; j++) for (int i = 0; i < NX; i++) {
      const double x = (i + 0.5) * dx, y = (j + 0.5) * dx, dd = std::min(std::min(x, Lx - x), std::min(y, Ly - y));
      eg[(long)j * NX + i] = (real)(band > 0 && dd < band ? 0.5 * (1 + cos(VL_PI * dd / band)) : 0);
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
        { const double x = (i + 0.5) * dx - xc, y = j * dx - yc; hv[idx] = (real)(swirl(x, y) * x); }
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

  // Make (u,v,w) non-divergent: solve lap(phi) = div(u)/cdt, then u -= cdt grad(phi)
  void project(real* U, real* V, real* W, double cdt_) {
    const int NX_ = NX, NZ_ = NZ, mx = NX - 1, my = NY - 1; const long nh_ = nh;
    const real idx1 = (real)(1 / dx), idz1 = (real)(1 / dz), icdt = (real)(1 / cdt_), cdt = (real)cdt_;
    cplx* F = ft; real* PH = phi; real* CP = cpz; const real* LH = lamH; double* LV = lev;
    pfor(n, LAMBDA(long idx) {
      const int k = (int)(idx / nh_); const long rem = idx - k * nh_; const int j = (int)(rem / NX_), i = (int)(rem - (long)j * NX_);
      const long r = k * nh_ + (long)j * NX_, rp = k * nh_ + (long)((j + 1) & my) * NX_;
      F[idx].re = ((U[r + ((i + 1) & mx)] - U[idx]) * idx1 + (V[rp + i] - V[idx]) * idx1 + (W[idx + nh_] - W[idx]) * idz1) * icdt;
      F[idx].im = 0;
    });
    fft.exec(F, false);
    const real a = (real)(1 / (dz * dz)), scale = (real)(1.0 / ((double)NX * NY));
    pfor(nh, LAMBDA(long m) {
      if (m == 0) { for (int k = 0; k < NZ_; k++) { F[k * nh_].re = 0; F[k * nh_].im = 0; } return; }
      const real lam = LH[m];
      real dr = 0, di = 0;
      for (int k = 0; k < NZ_; k++) {   // Thomas algorithm, forward sweep (in place)
        const real bk = (k == 0 || k == NZ_ - 1 ? -a : -2 * a) + lam;
        const real fr = F[k * nh_ + m].re * scale, fi = F[k * nh_ + m].im * scale;
        if (k == 0) { CP[m] = a / bk; dr = fr / bk; di = fi / bk; }
        else { const real mm = bk - a * CP[(k - 1) * nh_ + m]; CP[k * nh_ + m] = a / mm; dr = (fr - a * dr) / mm; di = (fi - a * di) / mm; }
        F[k * nh_ + m].re = dr; F[k * nh_ + m].im = di;
      }
      for (int k = NZ_ - 2; k >= 0; k--) {
        F[k * nh_ + m].re -= CP[k * nh_ + m] * F[(k + 1) * nh_ + m].re;
        F[k * nh_ + m].im -= CP[k * nh_ + m] * F[(k + 1) * nh_ + m].im;
      }
    });
    fft.exec(F, true);
    pfor(n, LAMBDA(long idx) {
      PH[idx] = F[idx].re;
    });
    pfor(n, LAMBDA(long idx) {
      const int k = (int)(idx / nh_); const long rem = idx - k * nh_; const int j = (int)(rem / NX_), i = (int)(rem - (long)j * NX_);
      const long r = k * nh_ + (long)j * NX_, rm = k * nh_ + (long)((j - 1) & my) * NX_;
      U[idx] -= cdt * (PH[idx] - PH[r + ((i - 1) & mx)]) * idx1;
      V[idx] -= cdt * (PH[idx] - PH[rm + i]) * idx1;
    });
    if (NZ > 1) {
      pfor(nh * (NZ - 1), LAMBDA(long q) { const long idx = q + nh_; W[idx] -= cdt * (PH[idx] - PH[idx - nh_]) * idz1; });
      level_sum(NZ - 1, nh, LAMBDA(int k, long q) { return (double)W[(k + 1) * nh_ + q]; }, LV);
      pfor(nh * (NZ - 1), LAMBDA(long q) { const long idx = q + nh_; W[idx] -= (real)(LV[idx / nh_ - 1] / (double)nh_); });
    }
  }

  // cell-centered winds; with reduce, also the max |u|, |v| and |w| used for the time step
  void centers(const real* U, const real* V, const real* W, bool reduce_) {
    const int NX_ = NX, mx = NX - 1, my = NY - 1; const long nh_ = nh;
    real* UC = uc; real* VC = vc; real* WC = wc;
    pfor(n, LAMBDA(long idx) {
      const int k = (int)(idx / nh_); const long rem = idx - k * nh_; const int j = (int)(rem / NX_), i = (int)(rem - (long)j * NX_);
      const long r = k * nh_ + (long)j * NX_, rp = k * nh_ + (long)((j + 1) & my) * NX_;
      UC[idx] = R(0.5) * (U[idx] + U[r + ((i + 1) & mx)]); VC[idx] = R(0.5) * (V[idx] + V[rp + i]); WC[idx] = R(0.5) * (W[idx] + W[idx + nh_]);
    });
    if (reduce_) {
      maxU = reduce(n, RMAX, LAMBDA(long i) { const double a = fmax(fabs((double)U[i]), fabs((double)V[i])); return a == a ? a : 1e30; });
      maxW = reduce(n, RMAX, LAMBDA(long i) { const double a = fabs((double)W[i]); return a == a ? a : 1e30; });
    }
  }

  void computeK(const real* B) {
    const real kc = (real)p.kconst;
    real* KK = K;
    if (p.sgs < 0.5) { pfor(n, LAMBDA(long i) { KK[i] = kc; }); maxK = p.kconst; return; }
    const int NX_ = NX, NZ_ = NZ, mx = NX - 1, my = NY - 1; const long nh_ = nh;
    const real dx_ = (real)dx, dz_ = (real)dz;
    const real L2 = (real)pow(p.cs * cbrt(dx * dx * dz), 2), Pr = (real)p.pr, n2 = (real)p.n2;
    const real Kcap = (real)(0.15 * std::min(dx * dx, dz * dz) / 0.02);
    const real* UC = uc; const real* VC = vc; const real* WC = wc;
    pfor(n, LAMBDA(long idx) {
      const int k = (int)(idx / nh_); const long rem = idx - k * nh_; const int j = (int)(rem / NX_), i = (int)(rem - (long)j * NX_);
      const long ku = k < NZ_ - 1 ? nh_ : 0, kd = k > 0 ? nh_ : 0;
      real dzz = (real)((ku + kd) / nh_) * dz_; if (dzz == 0) dzz = dz_;
      const long r = k * nh_ + (long)j * NX_, rp = k * nh_ + (long)((j + 1) & my) * NX_, rm = k * nh_ + (long)((j - 1) & my) * NX_;
      const long e = r + ((i + 1) & mx), wv = r + ((i - 1) & mx), nn = rp + i, s = rm + i;
      const real ux = (UC[e] - UC[wv]) / (2 * dx_), uy = (UC[nn] - UC[s]) / (2 * dx_), uz = (UC[idx + ku] - UC[idx - kd]) / dzz;
      const real vx = (VC[e] - VC[wv]) / (2 * dx_), vy = (VC[nn] - VC[s]) / (2 * dx_), vz = (VC[idx + ku] - VC[idx - kd]) / dzz;
      const real wx = (WC[e] - WC[wv]) / (2 * dx_), wy = (WC[nn] - WC[s]) / (2 * dx_), wz = (WC[idx + ku] - WC[idx - kd]) / dzz;
      const real S2 = 2 * (ux * ux + vy * vy + wz * wz) + (uy + vx) * (uy + vx) + (uz + wx) * (uz + wx) + (vz + wy) * (vz + wy);
      const real N2 = n2 + (B[idx + ku] - B[idx - kd]) / dzz;
      real arg = S2 - N2 / Pr; if (arg < 0) arg = 0;
      real kk = kc + L2 * std::sqrt(arg); if (kk > Kcap) kk = Kcap;
      KK[idx] = kk;
    });
    maxK = reduce(n, RMAX, LAMBDA(long i) { return (double)KK[i]; });
  }

  // tendencies of u, v, w, b, tracer. `slow`: recompute the slow terms. `red`: refresh max winds.
  void tend(const real* U, const real* V, const real* W, const real* B, const real* TR, double dt_, bool slow, bool red) {
    centers(U, V, W, red); if (slow) computeK(B);
    const int NX_ = NX, NZ_ = NZ, mx = NX - 1, my = NY - 1; const long nh_ = nh;
    const int o = ord; const real f = (real)p.fcor, N2 = (real)p.n2, iPr = (real)(1 / p.pr), cd = (real)p.cd;
    const real k6 = dt_ > 0 ? (real)(p.kdiff6 / dt_) : R(0);
    const bool semi = p.bbc > 1.5; const real gs = (p.bbc > 0.5 && p.bbc < 1.5) ? R(-1) : R(1);
    const real idx2 = (real)(1 / (dx * dx)), idz2 = (real)(1 / (dz * dz)), idx1 = (real)(1 / dx), idz1 = (real)(1 / dz);
    const real *UC = uc, *VC = vc, *WC = wc, *KK = K, *BF = bf, *UB = Ub, *RDC = rdc, *RDW = rdw, *FZ = fogz, *FE = fogev, *EG = edge, *FXY = fogxy;
    const real itau = (real)(1 / p.fog_time), iedge = R(1.0 / 20), iburn = p.fog_mode > 0.5 ? (real)(1 / p.fog_patch_life) : R(0);
    real *TU = tu, *TV = tv, *TW = tw, *TB = tb, *TT = tt, *SU = su, *SV = sv, *SW = sw, *SB = sb, *ST = st;
    // ---- u (west face), v (south face), scalars (center) ----
    pfor(n, LAMBDA(long idx) {
      const int k = (int)(idx / nh_); const long rem = idx - k * nh_; const int j = (int)(rem / NX_), i = (int)(rem - (long)j * NX_);
      const long pl = k * nh_, r = pl + (long)j * NX_, rp = pl + (long)((j + 1) & my) * NX_, rm = pl + (long)((j - 1) & my) * NX_;
      const int iw = (i - 1) & mx, ie = (i + 1) & mx;
      const real Ubk = UB[k], rdk = RDC[k];
      // --- u ---
      const real uu = U[idx];
      const real vu = R(0.25) * (V[r + iw] + V[idx] + V[rp + iw] + V[rp + i]);
      const real wu = R(0.25) * (W[r + iw] + W[idx] + W[r + iw + nh_] + W[idx + nh_]);
      real adv = (uu * dXf(U + r, i, mx, uu, o) + vu * dYf(U + pl, j, i, NX_, my, vu, o)) * idx1 + wu * zDeriv(U, idx, nh_, k, NZ_ - 1, wu, o) * idz1;
      if (slow) {
        const real uUp = k < NZ_ - 1 ? U[idx + nh_] : uu, uDn = k > 0 ? U[idx - nh_] : gs * uu;
        const real Ku = R(0.5) * (KK[idx] + KK[r + iw]);
        real s = Ku * (lapHf(U + pl, j, i, NX_, mx, my, idx2) + (uUp - 2 * uu + uDn) * idz2) - rdk * (uu - Ubk);
        if (k6 != 0) s += k6 * (h6f(U + pl, j, i, NX_, mx, my) + hyperZ(U, idx, nh_, k, NZ_ - 1));
        if (semi && k == 0) s -= cd * std::sqrt(uu * uu + vu * vu) * uu * idz1;
        s -= EG[rem] * (uu - Ubk) * iedge;   // open sides: relax to the background state
        SU[idx] = s;
      }
      TU[idx] = -adv + f * vu + SU[idx];
      // --- v ---
      const real vv = V[idx];
      const real uv = R(0.25) * (U[rm + i] + U[rm + ie] + U[idx] + U[r + ie]);
      const real wv = R(0.25) * (W[rm + i] + W[idx] + W[rm + i + nh_] + W[idx + nh_]);
      adv = (uv * dXf(V + r, i, mx, uv, o) + vv * dYf(V + pl, j, i, NX_, my, vv, o)) * idx1 + wv * zDeriv(V, idx, nh_, k, NZ_ - 1, wv, o) * idz1;
      if (slow) {
        const real vUp = k < NZ_ - 1 ? V[idx + nh_] : vv, vDn = k > 0 ? V[idx - nh_] : gs * vv;
        const real Kv = R(0.5) * (KK[idx] + KK[rm + i]);
        real s = Kv * (lapHf(V + pl, j, i, NX_, mx, my, idx2) + (vUp - 2 * vv + vDn) * idz2) - rdk * vv;
        if (k6 != 0) s += k6 * (h6f(V + pl, j, i, NX_, mx, my) + hyperZ(V, idx, nh_, k, NZ_ - 1));
        if (semi && k == 0) s -= cd * std::sqrt(uv * uv + vv * vv) * vv * idz1;
        s -= EG[rem] * vv * iedge;
        SV[idx] = s;
      }
      TV[idx] = -adv - f * (uv - Ubk) + SV[idx];
      // --- scalars at the cell center ---
      const real ua = UC[idx], va = VC[idx], wa = WC[idx];
      for (int sc = 0; sc < 2; sc++) {
        const real* q = sc == 0 ? B : TR; const real q0 = q[idx];
        const real a2 = (ua * dXf(q + r, i, mx, ua, o) + va * dYf(q + pl, j, i, NX_, my, va, o)) * idx1 + wa * zDeriv(q, idx, nh_, k, NZ_ - 1, wa, o) * idz1;
        real* sa = sc == 0 ? SB : ST;
        if (slow) {
          const real qUp = k < NZ_ - 1 ? q[idx + nh_] : q0, qDn = k > 0 ? q[idx - nh_] : q0;
          real ss = KK[idx] * iPr * (lapHf(q + pl, j, i, NX_, mx, my, idx2) + (qUp - 2 * q0 + qDn) * idz2);
          if (k6 != 0) ss += k6 * (h6f(q + pl, j, i, NX_, mx, my) + hyperZ(q, idx, nh_, k, NZ_ - 1));
          if (sc == 0) ss -= (rdk + EG[rem] * iedge) * q0;
          else { const real e = EG[rem]; ss += FZ[k] * FXY[rem] * (1 - q0) * itau - (e * iedge + FE[k] + iburn) * q0; }   // fog forming, edge removal, evaporation aloft, burn-off
          sa[idx] = ss;
        }
        if (sc == 0) TB[idx] = -a2 - N2 * wa + sa[idx]; else TT[idx] = -a2 + sa[idx];
      }
    });
    // ---- w (bottom face of cell k), interior levels 1..NZ-1 (top and bottom stay 0) ----
    if (NZ > 1) pfor(nh * (NZ - 1), LAMBDA(long q) {
      const long idx = q + nh_;
      const int k = (int)(idx / nh_); const long rem = idx - k * nh_; const int j = (int)(rem / NX_), i = (int)(rem - (long)j * NX_);
      const long pl = k * nh_, pd = pl - nh_, r = pl + (long)j * NX_, rd = pd + (long)j * NX_;
      const long rpu = pl + (long)((j + 1) & my) * NX_, rpd = pd + (long)((j + 1) & my) * NX_;
      const int ie = (i + 1) & mx; const real ww = W[idx];
      const real uw = R(0.25) * (U[rd + i] + U[rd + ie] + U[idx] + U[r + ie]);
      const real vw = R(0.25) * (V[rd + i] + V[rpd + i] + V[idx] + V[rpu + i]);
      const real adv = (uw * dXf(W + r, i, mx, uw, o) + vw * dYf(W + pl, j, i, NX_, my, vw, o)) * idx1 + ww * zDeriv(W, idx, nh_, k, NZ_, ww, o) * idz1;
      if (slow) {
        const real Kw = R(0.5) * (KK[idx] + KK[idx - nh_]);
        real s = Kw * (lapHf(W + pl, j, i, NX_, mx, my, idx2) + (W[idx + nh_] - 2 * ww + W[idx - nh_]) * idz2) - RDW[k] * ww;
        if (k6 != 0) s += k6 * (h6f(W + pl, j, i, NX_, mx, my) + hyperZ(W, idx, nh_, k, NZ_));
        s -= EG[rem] * ww * iedge;
        SW[idx] = s;
      }
      TW[idx] = -adv + R(0.5) * (B[idx] + B[idx - nh_]) + BF[idx] + SW[idx];
    });
  }

  double computeDt() const {
    const double dmin = std::min(dx, dz);
    double d = p.dtmax;
    if (maxU > 0) d = std::min(d, p.cfl * dx / maxU);
    if (maxW > 0) d = std::min(d, p.cfl * dz / maxW);
    if (maxK > 0) d = std::min(d, 0.15 * dmin * dmin / maxK);
    if (p.n2 > 0) d = std::min(d, 1 / sqrt(p.n2));
    if (dtLimit > 0) d = std::min(d, dtLimit);
    return std::max(d, 1e-4);
  }

  // d = a + c * t for all five prognostic fields
  void update(real* du, real* dv, real* dw, real* db, real* dtr, double c_) {
    const real c = (real)c_;
    const real *U = u, *V = v, *W = w, *B = b, *TR = tr, *TU = tu, *TV = tv, *TW = tw, *TB = tb, *TT = tt;
    pfor(n, LAMBDA(long q) { du[q] = U[q] + c * TU[q]; dv[q] = V[q] + c * TV[q]; db[q] = B[q] + c * TB[q]; dtr[q] = TR[q] + c * TT[q]; });
    pfor(nw, LAMBDA(long q) { dw[q] = W[q] + c * TW[q]; });
  }

  // Where fog forms on the ground (0..1 map, zero in the open-side zone).
  // Layer: everywhere. Patches: soft round patches that fade in and out over their
  // lifetime; a finished patch is replaced by a new one somewhere else.
  void updateFogSources(double tnow, bool first) {
    if (!first && (p.fog_mode < 0.5 || tnow - fogUpdated < 1.0)) return;
    fogUpdated = tnow;
    if (p.fog_mode < 0.5) { for (long q = 0; q < nh; q++) fogxyH[q] = 1 - edgeH[q]; to_dev(fogxy, fogxyH.data(), nh); return; }
    const double band = p.edge * std::min(Lx, Ly);
    auto spawn = [&](double t0) {
      Patch a; a.r = p.fog_patch_size * 1000 * (0.6 + 0.8 * prng.next()); a.life = p.fog_patch_life * (0.6 + 0.8 * prng.next());
      const double mxp = std::max(0.0, Lx - 2 * band - 2 * a.r), myp = std::max(0.0, Ly - 2 * band - 2 * a.r);
      a.x = (Lx - mxp) / 2 + mxp * prng.next(); a.y = (Ly - myp) / 2 + myp * prng.next(); a.t0 = t0; return a;
    };
    if (first) { const int np = (int)p.fog_patches; for (int i = 0; i < np; i++) { Patch a = spawn(0); a.t0 = tnow - a.life * prng.next(); patches.push_back(a); } }
    for (auto& a : patches) if (tnow >= a.t0 + a.life) a = spawn(tnow);
    std::fill(fogxyH.begin(), fogxyH.end(), (real)0);
    for (auto& a : patches) {
      const double s = sin(VL_PI * (tnow - a.t0) / a.life), env = s * s;
      const int i0 = std::max(0, (int)((a.x - 2 * a.r) / dx)), i1 = std::min(NX - 1, (int)((a.x + 2 * a.r) / dx));
      const int j0 = std::max(0, (int)((a.y - 2 * a.r) / dx)), j1 = std::min(NY - 1, (int)((a.y + 2 * a.r) / dx));
      for (int j = j0; j <= j1; j++) for (int i = i0; i <= i1; i++) {
        const double ddx = (i + 0.5) * dx - a.x, ddy = (j + 0.5) * dx - a.y;
        real& f = fogxyH[(long)j * NX + i]; f = (real)std::min(1.0, f + env * exp(-(ddx * ddx + ddy * ddy) / (a.r * a.r)));
      }
    }
    for (long q = 0; q < nh; q++) fogxyH[q] *= (1 - edgeH[q]);
    to_dev(fogxy, fogxyH.data(), nh);
  }

  void step() {
    updateFogSources(t, false);
    dt = computeDt();
    tend(u, v, w, b, tr, dt, true, false);   update(u1, v1, w1, b1, tr1, dt / 3); project(u1, v1, w1, dt / 3);
    tend(u1, v1, w1, b1, tr1, dt, false, false); update(u1, v1, w1, b1, tr1, dt / 2); project(u1, v1, w1, dt / 2);
    tend(u1, v1, w1, b1, tr1, dt, false, true);  update(u, v, w, b, tr, dt); project(u, v, w, dt);
    { real* F = tr; pfor(n, LAMBDA(long q) { if (F[q] < 0) F[q] = 0; }); }   // no negative fog
    t += dt; nstep++;
    if (!(maxU < 1e6 && maxW < 1e6)) blown = true;
  }

  // Cell-centered output fields in fbuf (device), in the order of outVars():
  // zvort, winterp, wspd, uinterp, vinterp, prspert, thpert, fog, kmh
  void makeFrame() {
    centers(u, v, w, true);
    const int NX_ = NX, mx = NX - 1, my = NY - 1; const long nh_ = nh, n_ = n;
    const real idx1 = (real)(1 / dx);
    const real *U = u, *V = v, *UC = uc, *VC = vc, *WC = wc, *B = b, *BF = bf, *TR = tr, *KK = K, *PH = phi;
    real* CZ = tu;   // scratch: tendencies are recomputed at the next step
    float* FB = fbuf; double* LV = lev;
    pfor(n, LAMBDA(long idx) {   // vorticity at cell corners
      const int k = (int)(idx / nh_); const long rem = idx - k * nh_; const int j = (int)(rem / NX_), i = (int)(rem - (long)j * NX_);
      const long r = k * nh_ + (long)j * NX_, rm = k * nh_ + (long)((j - 1) & my) * NX_;
      CZ[idx] = (V[idx] - V[r + ((i - 1) & mx)] - U[idx] + U[rm + i]) * idx1;
    });
    const real thf = (real)(TH0 / G_);
    pfor(n, LAMBDA(long idx) {
      const int k = (int)(idx / nh_); const long rem = idx - k * nh_; const int j = (int)(rem / NX_), i = (int)(rem - (long)j * NX_);
      const long r = k * nh_ + (long)j * NX_, rp = k * nh_ + (long)((j + 1) & my) * NX_; const int ip = (i + 1) & mx;
      const real uu = UC[idx], vv = VC[idx];
      FB[idx] = (float)(R(0.25) * (CZ[idx] + CZ[r + ip] + CZ[rp + i] + CZ[rp + ip]));
      FB[n_ + idx] = (float)WC[idx];
      FB[2 * n_ + idx] = (float)std::sqrt(uu * uu + vv * vv);
      FB[3 * n_ + idx] = (float)uu;
      FB[4 * n_ + idx] = (float)vv;
      FB[6 * n_ + idx] = (float)((B[idx] + R(0.5) * (BF[idx] + BF[idx + nh_])) * thf);
      FB[7 * n_ + idx] = (float)(TR[idx] < 0 ? R(0) : TR[idx] > 1 ? R(1) : TR[idx]);
      FB[8 * n_ + idx] = (float)KK[idx];
    });
    level_sum(NZ, nh, LAMBDA(int k, long q) { return (double)PH[k * nh_ + q]; }, LV);
    const double pf = RHO / 100;
    pfor(n, LAMBDA(long idx) { FB[5 * n_ + idx] = (float)(pf * ((double)PH[idx] - LV[idx / nh_] / (double)nh_)); });
  }

  // Time-series diagnostics from the frame in fbuf (call makeFrame first)
  Diag diagnostics() {
    Diag d; d.t = t; d.dt = dt; d.step = nstep;
    const float* Z = fbuf; const float* Wf = fbuf + n; const float* S = fbuf + 2 * n; const float* P = fbuf + 5 * n;
    d.sfcmax = reduce(nh, RMAX, LAMBDA(long i) { return (double)S[i]; });
    d.smax = reduce(n, RMAX, LAMBDA(long i) { return (double)S[i]; });
    d.zvsfc = reduce(nh, RMAX, LAMBDA(long i) { return (double)Z[i]; });
    d.zvmax = reduce(n, RMAX, LAMBDA(long i) { return (double)Z[i]; });
    d.pmin = reduce(n, RMIN, LAMBDA(long i) { return (double)P[i]; });
    d.wmax = reduce(n, RMAX, LAMBDA(long i) { return (double)Wf[i]; });
    d.wmin = reduce(n, RMIN, LAMBDA(long i) { return (double)Wf[i]; });
    d.ke = reduce(n, RSUM, LAMBDA(long i) { return 0.5 * ((double)S[i] * S[i] + (double)Wf[i] * Wf[i]); }) / n;
    std::vector<float> z0(nh); to_host(z0.data(), fbuf, nh);
    vortexCenter(z0.data(), NX, NY, dx, d.cx, d.cy);
    return d;
  }
};
