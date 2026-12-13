// ============================================================================
// VortexLab numerical core (no DOM). Two models:
//   AxiModel   - axisymmetric (r–z) Boussinesq vortex model
//   PlaneModel - 2D horizontal (x–y) barotropic vorticity model
// Plus a NetCDF-3 (classic) writer.
// ============================================================================
const Core = (function () {
'use strict';
const G = 9.81, TH0 = 300, RHO = 1.1;
const clamp = (x, a, b) => (x < a ? a : x > b ? b : x);

// Seeded PRNG so runs are reproducible
function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

// Upwind-biased derivative (undivided) on a bounded axis.
// q: flat array, k: index, s: stride, i: position on axis in [0,N], c: advecting velocity
// Falls back to lower order when the stencil does not fit.
function upwindDeriv(q, k, s, i, N, c, order) {
  if (order === 5) {
    if (c >= 0) { if (i >= 3 && i + 2 <= N) return (-2 * q[k - 3 * s] + 15 * q[k - 2 * s] - 60 * q[k - s] + 20 * q[k] + 30 * q[k + s] - 3 * q[k + 2 * s]) / 60; }
    else { if (i >= 2 && i + 3 <= N) return (3 * q[k - 2 * s] - 30 * q[k - s] - 20 * q[k] + 60 * q[k + s] - 15 * q[k + 2 * s] + 2 * q[k + 3 * s]) / 60; }
  }
  if (order >= 3) {
    if (c >= 0) { if (i >= 2) return (q[k - 2 * s] - 6 * q[k - s] + 3 * q[k] + 2 * q[k + s]) / 6; }
    else { if (i + 2 <= N) return (-2 * q[k - s] - 3 * q[k] + 6 * q[k + s] - q[k + 2 * s]) / 6; }
  }
  if (order === 2) return 0.5 * (q[k + s] - q[k - s]);
  // 1st-order upwind (also the fallback next to boundaries for the upwind schemes)
  return c >= 0 ? q[k] - q[k - s] : q[k + s] - q[k];
}

// CM1-style numerical diffusion (idiff/difforder): highest even order (6, 4, 2) whose
// stencil fits, normalized so a 2Δ wave is damped at rate kdiff/dt. `par` = parity used
// to mirror across the low boundary (axis): +1 even, -1 odd, 0 = no mirroring.
function hyper(q, k, s, i, N, par) {
  const g = (o) => { const ii = i + o; return ii >= 0 ? q[k + o * s] : par * q[k + (-ii - i) * s]; };
  const lo = par ? -Infinity : 0;
  if (i - 3 >= lo && i + 3 <= N) return (g(3) + g(-3) - 6 * (g(2) + g(-2)) + 15 * (g(1) + g(-1)) - 20 * q[k]) / 64;
  if (i - 2 >= lo && i + 2 <= N) return -(g(2) + g(-2) - 4 * (g(1) + g(-1)) + 6 * q[k]) / 16;
  return (q[k + s] + q[k - s] - 2 * q[k]) / 4;
}

// Same, periodic, values passed directly
function upwindP(m3, m2, m1, q0, p1, p2, p3, c, order) {
  switch (order) {
    case 5: return c >= 0 ? (-2 * m3 + 15 * m2 - 60 * m1 + 20 * q0 + 30 * p1 - 3 * p2) / 60
                          : (3 * m2 - 30 * m1 - 20 * q0 + 60 * p1 - 15 * p2 + 2 * p3) / 60;
    case 3: return c >= 0 ? (m2 - 6 * m1 + 3 * q0 + 2 * p1) / 6 : (-2 * m1 - 3 * q0 + 6 * p1 - p2) / 6;
    case 1: return c >= 0 ? q0 - m1 : p1 - q0;
    default: return 0.5 * (p1 - m1);
  }
}

// ---------------------------------------------------------------------------
// Radix-2 complex FFT
// ---------------------------------------------------------------------------
class FFT {
  constructor(n) {
    this.n = n;
    this.rev = new Uint32Array(n);
    const bits = Math.round(Math.log2(n));
    for (let i = 0; i < n; i++) {
      let r = 0; for (let b = 0; b < bits; b++) r |= ((i >> b) & 1) << (bits - 1 - b);
      this.rev[i] = r;
    }
    this.cos = new Float64Array(n / 2); this.sin = new Float64Array(n / 2);
    for (let i = 0; i < n / 2; i++) { this.cos[i] = Math.cos(2 * Math.PI * i / n); this.sin[i] = Math.sin(2 * Math.PI * i / n); }
  }
  transform(re, im, inverse) {
    const n = this.n, rev = this.rev;
    for (let i = 0; i < n; i++) {
      const j = rev[i];
      if (j > i) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
    }
    const sgn = inverse ? 1 : -1;
    for (let size = 2; size <= n; size <<= 1) {
      const half = size >> 1, step = n / size;
      for (let i = 0; i < n; i += size) {
        for (let j = 0, k = 0; j < half; j++, k += step) {
          const wr = this.cos[k], wi = sgn * this.sin[k];
          const a = i + j, b = a + half;
          const tr = re[b] * wr - im[b] * wi, ti = re[b] * wi + im[b] * wr;
          re[b] = re[a] - tr; im[b] = im[a] - ti; re[a] += tr; im[a] += ti;
        }
      }
    }
  }
}
function fft2(re, im, N, fft, inverse, tr, ti) {
  for (let j = 0; j < N; j++) {
    const o = j * N;
    for (let i = 0; i < N; i++) { tr[i] = re[o + i]; ti[i] = im[o + i]; }
    fft.transform(tr, ti, inverse);
    for (let i = 0; i < N; i++) { re[o + i] = tr[i]; im[o + i] = ti[i]; }
  }
  for (let i = 0; i < N; i++) {
    for (let j = 0; j < N; j++) { tr[j] = re[j * N + i]; ti[j] = im[j * N + i]; }
    fft.transform(tr, ti, inverse);
    for (let j = 0; j < N; j++) { re[j * N + i] = tr[j]; im[j * N + i] = ti[j]; }
  }
  if (inverse) { const s = 1 / (N * N); for (let k = 0; k < N * N; k++) { re[k] *= s; im[k] *= s; } }
}

// ===========================================================================
// AXISYMMETRIC MODEL
// Prognostic: v (tangential wind), eta (azimuthal vorticity), b (buoyancy), tr (tracer)
// Diagnostic: psi (streamfunction), u, w, K (eddy viscosity), p (gradient-wind pressure)
// Closed rotating cylinder; RK3 (Wicker–Skamarock) time stepping like CM1.
// ===========================================================================
class AxiModel {
  constructor(p) { this.kind = 'axi'; this.p = Object.assign({}, p); this.init(); }

  init() {
    const p = this.p;
    const [NR, NZ] = String(p.grid).split('x').map(Number);
    this.NR = NR; this.NZ = NZ; this.nI = NR + 1; this.nJ = NZ + 1;
    const n = this.n = this.nI * this.nJ;
    this.R = p.R * 1000; this.H = p.H * 1000;
    this.dr = this.R / NR; this.dz = this.H / NZ;
    this.r = new Float64Array(this.nI); this.z = new Float64Array(this.nJ);
    for (let i = 0; i < this.nI; i++) this.r[i] = i * this.dr;
    for (let j = 0; j < this.nJ; j++) this.z[j] = j * this.dz;
    const A = () => new Float64Array(n);
    this.v = A(); this.eta = A(); this.b = A(); this.tr = A();
    this.v1 = A(); this.eta1 = A(); this.b1 = A(); this.tr1 = A();
    this.tv = A(); this.te = A(); this.tb = A(); this.tt = A();
    this.psi = A(); this.u = A(); this.w = A(); this.K = A(); this.bf = A();
    this.slip = new Float64Array(this.nI);
    // DST-I matrix for the elliptic solve (sine modes in z)
    const M = NZ - 1, NIi = NR - 1;
    this.S = new Float64Array(M * M);
    this.mu = new Float64Array(M);
    for (let k = 1; k <= M; k++) {
      for (let j = 1; j <= M; j++) this.S[(k - 1) * M + (j - 1)] = Math.sin(Math.PI * k * j / NZ);
      this.mu[k - 1] = -(2 - 2 * Math.cos(Math.PI * k / NZ)) / (this.dz * this.dz);
    }
    this.ta = new Float64Array(this.nI); this.tc = new Float64Array(this.nI);
    for (let i = 1; i < NR; i++) {
      this.ta[i] = 1 / (this.dr * this.dr * (this.r[i] - 0.5 * this.dr));
      this.tc[i] = 1 / (this.dr * this.dr * (this.r[i] + 0.5 * this.dr));
    }
    this.hat = new Float64Array(M * NIi);
    this.col = new Float64Array(M); this.cp = new Float64Array(this.nI); this.dp = new Float64Array(this.nI);
    this.buildForcing(); this.buildRD();
    this.initialConditions();
    this.t = 0; this.nstep = 0; this.dt = Math.min(1, p.dtmax);
    this.maxU = 0; this.maxW = 0; this.maxK = p.kconst; this.blown = false;
    this.tend(this.v, this.eta, this.b, this.tr); // diagnose initial psi/u/w/K
  }

  setParam(key, val) {
    this.p[key] = val;
    if (['forcing', 'fB', 'frad', 'fzc', 'fdep'].includes(key)) this.buildForcing();
    if (['irdamp', 'zd', 'rdalpha'].includes(key)) this.buildRD();
  }

  buildForcing() {
    const p = this.p, bf = this.bf; bf.fill(0);
    if (p.forcing !== 'on') return;
    const rf = p.frad * 1000, z1 = (p.fzc - p.fdep / 2) * 1000, z2 = (p.fzc + p.fdep / 2) * 1000;
    for (let j = 0; j < this.nJ; j++) {
      const z = this.z[j];
      if (z <= z1 || z >= z2) continue;
      const fz = Math.pow(Math.sin(Math.PI * (z - z1) / (z2 - z1)), 2);
      for (let i = 0; i < this.nI; i++) bf[j * this.nI + i] = p.fB * fz * Math.exp(-Math.pow(this.r[i] / rf, 2));
    }
  }

  buildRD() {
    const p = this.p; this.rd = new Float64Array(this.nJ);
    if (p.irdamp !== 'on') return;
    const zd = p.zd * 1000;
    if (zd >= this.H) return;
    for (let j = 0; j < this.nJ; j++) {
      const z = this.z[j];
      if (z > zd) this.rd[j] = p.rdalpha * 0.5 * (1 - Math.cos(Math.PI * (z - zd) / (this.H - zd)));
    }
  }

  initialConditions() {
    const p = this.p, nI = this.nI;
    const Rm = p.rmax * 1000, Vm = p.vmax;
    for (let j = 0; j < this.nJ; j++) {
      for (let i = 0; i < nI; i++) {
        const k = j * nI + i, r = this.r[i], z = this.z[j];
        // initial vortex (uniform in height, tapered to zero at the outer wall)
        let v = 0;
        if (p.vtype === 'rankine') v = r < Rm ? Vm * r / Rm : Vm * Rm / r;
        else if (p.vtype === 'lamb') v = r > 0 ? Vm * (Rm / r) * (1 - Math.exp(-1.2564 * (r / Rm) * (r / Rm))) / (1 - Math.exp(-1.2564)) : 0;
        const taper = 1 - Math.pow(r / this.R, 4);
        this.v[k] = v * taper;
        // warm bubble (CM1 init3d-style cosine-squared)
        if (p.bub_dt > 0) {
          const d = Math.sqrt(Math.pow(r / (p.bub_rh * 1000), 2) + Math.pow((z - p.bub_zc * 1000) / (p.bub_rv * 1000), 2));
          if (d < 1) this.b[k] = G * p.bub_dt / TH0 * Math.pow(Math.cos(0.5 * Math.PI * d), 2);
        }
        // passive tracer: shallow near-surface layer
        const zt = Math.min(500, 0.15 * this.H);
        this.tr[k] = 0.5 * (1 - Math.tanh((z - zt) / (0.25 * zt)));
      }
    }
  }

  // Solve d/dr((1/r) dpsi/dr) + (1/r) d2psi/dz2 = -eta, psi = 0 on boundaries
  solvePsi(eta) {
    const NR = this.NR, NZ = this.NZ, nI = this.nI, M = NZ - 1, NIi = NR - 1;
    const S = this.S, hat = this.hat, col = this.col, psi = this.psi;
    for (let i = 1; i < NR; i++) {
      for (let j = 1; j <= M; j++) col[j - 1] = eta[j * nI + i];
      for (let k = 0; k < M; k++) {
        let s = 0; const o = k * M;
        for (let j = 0; j < M; j++) s += S[o + j] * col[j];
        hat[k * NIi + i - 1] = -s;
      }
    }
    const ta = this.ta, tc = this.tc, cp = this.cp, dp = this.dp, r = this.r;
    for (let k = 0; k < M; k++) {
      const mu = this.mu[k], o = k * NIi;
      // Thomas algorithm over i = 1..NR-1
      for (let i = 1; i < NR; i++) {
        const a = ta[i], c = tc[i], b = -a - c + mu / r[i], d = hat[o + i - 1];
        if (i === 1) { cp[i] = c / b; dp[i] = d / b; }
        else { const m = b - a * cp[i - 1]; cp[i] = c / m; dp[i] = (d - a * dp[i - 1]) / m; }
      }
      hat[o + NR - 2] = dp[NR - 1];
      for (let i = NR - 2; i >= 1; i--) hat[o + i - 1] = dp[i] - cp[i] * hat[o + i];
    }
    psi.fill(0);
    const sc = 2 / NZ;
    for (let i = 1; i < NR; i++) {
      for (let j = 0; j < M; j++) col[j] = 0;
      for (let k = 0; k < M; k++) {
        const h = hat[k * NIi + i - 1], o = k * M;
        for (let j = 0; j < M; j++) col[j] += S[o + j] * h;
      }
      for (let j = 1; j <= M; j++) psi[j * nI + i] = sc * col[j - 1];
    }
  }

  // Compute tendencies into tv, te, tb, tt. Also sets boundary values of inputs.
  tend(v, eta, b, tr, dt) {
    const p = this.p, NR = this.NR, NZ = this.NZ, nI = this.nI;
    const dr = this.dr, dz = this.dz, r = this.r, psi = this.psi, u = this.u, w = this.w, K = this.K;
    this.solvePsi(eta);
    // velocities
    let maxU = 0, maxW = 0;
    for (let j = 1; j < NZ; j++) for (let i = 1; i < NR; i++) {
      const k = j * nI + i;
      u[k] = -(psi[k + nI] - psi[k - nI]) / (2 * dz * r[i]);
      w[k] = (psi[k + 1] - psi[k - 1]) / (2 * dr * r[i]);
      const au = Math.abs(u[k]), aw = Math.abs(w[k]);
      if (au > maxU) maxU = au; if (aw > maxW) maxW = aw;
    }
    for (let j = 1; j < NZ; j++) {
      const k0 = j * nI, kN = j * nI + NR;
      u[k0] = 0; w[k0] = 2 * psi[k0 + 1] / (dr * dr);
      u[kN] = 0; w[kN] = (psi[kN - 2] - 4 * psi[kN - 1]) / (2 * dr * this.R);
    }
    // eddy viscosity
    const kc = p.kconst, Pr = p.pr;
    const Kcap = 0.15 * Math.min(dr * dr, dz * dz) / 0.02;
    if (p.sgs === 'smag') {
      const L2 = Math.pow(p.cs * Math.sqrt(dr * dz), 2), n2 = p.n2;
      for (let j = 1; j < NZ; j++) for (let i = 1; i < NR; i++) {
        const k = j * nI + i, ri = r[i];
        const ur = (u[k + 1] - u[k - 1]) / (2 * dr), uz = (u[k + nI] - u[k - nI]) / (2 * dz);
        const wr = (w[k + 1] - w[k - 1]) / (2 * dr), wz = (w[k + nI] - w[k - nI]) / (2 * dz);
        const vr = (v[k + 1] - v[k - 1]) / (2 * dr), vz = (v[k + nI] - v[k - nI]) / (2 * dz);
        const uo = u[k] / ri;
        const S2 = 2 * (ur * ur + uo * uo + wz * wz) + Math.pow(uz + wr, 2) + Math.pow(vr - v[k] / ri, 2) + vz * vz;
        const N2 = n2 + (b[k + nI] - b[k - nI]) / (2 * dz);
        K[k] = Math.min(kc + L2 * Math.sqrt(Math.max(0, S2 - N2 / Pr)), Kcap);
      }
      for (let j = 1; j < NZ; j++) { K[j * nI] = K[j * nI + 1]; K[j * nI + NR] = K[j * nI + NR - 1]; }
      for (let i = 0; i <= NR; i++) { K[i] = K[nI + i]; K[NZ * nI + i] = K[(NZ - 1) * nI + i]; }
    } else K.fill(kc);
    let maxK = 0; for (let k = 0; k < this.n; k++) if (K[k] > maxK) maxK = K[k];
    this.maxU = maxU; this.maxW = maxW; this.maxK = maxK;

    // ---- boundary values ----
    const slip = this.slip;
    for (let i = 1; i < NR; i++) {
      const k1 = nI + i;
      let s;
      if (p.bbc === 'free') s = 0;
      else if (p.bbc === 'noslip') s = 1;
      else { const sp = Math.sqrt(u[k1] * u[k1] + v[k1] * v[k1]); s = clamp(p.cd * sp * dz / Math.max(K[k1], 1e-6), 0, 1); }
      slip[i] = s;
      v[i] = (1 - s) * v[k1];
      const thom = -2 * psi[k1] / (r[i] * dz * dz); // no-slip wall vorticity (Thom)
      if (p.bbc === 'semi') { // surface stress K du/dz = Cd |V| u  ->  eta0 = Cd|V|u1/K, bounded by no-slip value
        const sp = Math.sqrt(u[k1] * u[k1] + v[k1] * v[k1]);
        const e0 = p.cd * sp * u[k1] / Math.max(K[k1], 1e-6);
        eta[i] = Math.abs(e0) < Math.abs(thom) ? e0 : thom;
      } else eta[i] = s * thom;
      u[i] = (1 - s) * (-(4 * psi[k1] - psi[k1 + nI]) / (2 * dz * r[i])); w[i] = 0;
      b[i] = b[k1]; tr[i] = tr[k1];
      const kt = NZ * nI + i, kb = kt - nI;
      v[kt] = v[kb]; eta[kt] = 0; b[kt] = b[kb]; tr[kt] = tr[kb];
      u[kt] = ((4 * psi[kb] - psi[kb - nI]) / (2 * dz * r[i])); w[kt] = 0;
    }
    for (let j = 0; j <= NZ; j++) {
      const k0 = j * nI, kN = k0 + NR;
      v[k0] = 0; eta[k0] = 0; b[k0] = b[k0 + 1]; tr[k0] = tr[k0 + 1];
      v[kN] = 0; eta[kN] = 0; b[kN] = b[kN - 1]; tr[kN] = tr[kN - 1];
    }
    u[0] = w[0] = u[NR] = w[NR] = u[NZ * nI] = w[NZ * nI] = u[NZ * nI + NR] = w[NZ * nI + NR] = 0;

    // ---- interior tendencies ----
    const ord = Number(p.adv), f = p.fcor, N2 = p.n2, bf = this.bf, rd = this.rd;
    const tv = this.tv, te = this.te, tb = this.tb, tt = this.tt;
    const idr = 1 / dr, idz = 1 / dz, idr2 = idr * idr, idz2 = idz * idz, iPr = 1 / Pr;
    const k6 = dt > 0 ? (p.kdiff6 || 0) / dt : 0;
    for (let j = 1; j < NZ; j++) {
      const rdj = rd[j];
      for (let i = 1; i < NR; i++) {
        const k = j * nI + i, uu = u[k], ww = w[k], ri = r[i];
        const rp = ri + 0.5 * dr, rm = ri - 0.5 * dr;
        const Krp = 0.5 * (K[k] + K[k + 1]), Krm = 0.5 * (K[k] + K[k - 1]);
        const Kzp = 0.5 * (K[k] + K[k + nI]), Kzm = 0.5 * (K[k] + K[k - nI]);
        // advection
        const av = uu * upwindDeriv(v, k, 1, i, NR, uu, ord) * idr + ww * upwindDeriv(v, k, nI, j, NZ, ww, ord) * idz;
        const ae = uu * upwindDeriv(eta, k, 1, i, NR, uu, ord) * idr + ww * upwindDeriv(eta, k, nI, j, NZ, ww, ord) * idz;
        const ab = uu * upwindDeriv(b, k, 1, i, NR, uu, ord) * idr + ww * upwindDeriv(b, k, nI, j, NZ, ww, ord) * idz;
        const at = uu * upwindDeriv(tr, k, 1, i, NR, uu, ord) * idr + ww * upwindDeriv(tr, k, nI, j, NZ, ww, ord) * idz;
        // vector-component diffusion: d/dr(K (1/r) d(rq)/dr) + d/dz(K dq/dz)
        const Dv = (Krp * (r[i + 1] * v[k + 1] - ri * v[k]) / rp - Krm * (ri * v[k] - r[i - 1] * v[k - 1]) / rm) * idr2
                 + (Kzp * (v[k + nI] - v[k]) - Kzm * (v[k] - v[k - nI])) * idz2;
        const De = (Krp * (r[i + 1] * eta[k + 1] - ri * eta[k]) / rp - Krm * (ri * eta[k] - r[i - 1] * eta[k - 1]) / rm) * idr2
                 + (Kzp * (eta[k + nI] - eta[k]) - Kzm * (eta[k] - eta[k - nI])) * idz2;
        // scalar diffusion: (1/r) d/dr(r K dq/dr) + d/dz(K dq/dz)
        const Db = ((rp * Krp * (b[k + 1] - b[k]) - rm * Krm * (b[k] - b[k - 1])) / ri * idr2
                 + (Kzp * (b[k + nI] - b[k]) - Kzm * (b[k] - b[k - nI])) * idz2) * iPr;
        const Dt = ((rp * Krp * (tr[k + 1] - tr[k]) - rm * Krm * (tr[k] - tr[k - 1])) / ri * idr2
                 + (Kzp * (tr[k + nI] - tr[k]) - Kzm * (tr[k] - tr[k - nI])) * idz2) * iPr;
        const vp = v[k + nI], vm = v[k - nI];
        const cent = ((vp * vp - vm * vm) / ri + f * (vp - vm)) * 0.5 * idz; // d/dz(v^2/r + f v)
        const buoy = ((b[k + 1] + bf[k + 1]) - (b[k - 1] + bf[k - 1])) * 0.5 * idr; // d(b)/dr
        let hv = 0, he = 0, hb = 0, ht = 0;
        if (k6 > 0) {
          hv = k6 * (hyper(v, k, 1, i, NR, -1) + hyper(v, k, nI, j, NZ, 0));
          he = k6 * (hyper(eta, k, 1, i, NR, -1) + hyper(eta, k, nI, j, NZ, 0));
          hb = k6 * (hyper(b, k, 1, i, NR, 1) + hyper(b, k, nI, j, NZ, 0));
          ht = k6 * (hyper(tr, k, 1, i, NR, 1) + hyper(tr, k, nI, j, NZ, 0));
        }
        tv[k] = -av - uu * v[k] / ri - f * uu + Dv - rdj * v[k] + hv;
        te[k] = -ae + uu * eta[k] / ri + cent - buoy + De - rdj * eta[k] + he;
        tb[k] = -ab - N2 * ww + Db - rdj * b[k] + hb;
        tt[k] = -at + Dt + ht;
      }
    }
  }

  computeDt() {
    const p = this.p, dmin = Math.min(this.dr, this.dz);
    let dt = p.dtmax;
    if (this.maxU > 0) dt = Math.min(dt, p.cfl * this.dr / this.maxU);
    if (this.maxW > 0) dt = Math.min(dt, p.cfl * this.dz / this.maxW);
    if (this.maxK > 0) dt = Math.min(dt, 0.2 * dmin * dmin / this.maxK);
    if (p.n2 > 0) dt = Math.min(dt, 1 / Math.sqrt(p.n2));
    if (this.dtLimit > 0) dt = Math.min(dt, this.dtLimit); // land exactly on output times
    return Math.max(dt, 1e-4);
  }

  step() {
    const dt = this.computeDt(); this.dt = dt;
    const NR = this.NR, NZ = this.NZ, nI = this.nI;
    const S = [this.v, this.eta, this.b, this.tr], S1 = [this.v1, this.eta1, this.b1, this.tr1];
    const T = [this.tv, this.te, this.tb, this.tt];
    const update = (src, dst, c) => {
      for (let f = 0; f < 4; f++) {
        const a = S[f], d = dst[f], t = T[f];
        if (d !== a) d.set(src[f]);
        for (let j = 1; j < NZ; j++) for (let i = 1; i < NR; i++) { const k = j * nI + i; d[k] = a[k] + c * t[k]; }
      }
    };
    this.tend(this.v, this.eta, this.b, this.tr, dt);
    update(S, S1, dt / 3);
    this.tend(this.v1, this.eta1, this.b1, this.tr1, dt);
    update(S1, S1, dt / 2);
    this.tend(this.v1, this.eta1, this.b1, this.tr1, dt);
    update(S, S, dt);
    this.t += dt; this.nstep++;
    if (!isFinite(this.maxU + this.maxW) || !isFinite(this.v[nI + 1])) this.blown = true;
  }

  // Refresh diagnostics (psi, u, w, K, boundary values) for the current state
  refresh() { this.tend(this.v, this.eta, this.b, this.tr); }

  pressure() {
    const nI = this.nI, NR = this.NR, f = this.p.fcor, r = this.r, v = this.v, dr = this.dr;
    const p = new Float64Array(this.n);
    for (let j = 0; j < this.nJ; j++) {
      const o = j * nI; let acc = 0;
      const g = (i) => (i === 0 ? 0 : v[o + i] * v[o + i] / r[i] + f * v[o + i]);
      p[o + NR] = 0;
      for (let i = NR - 1; i >= 0; i--) { acc += 0.5 * (g(i) + g(i + 1)) * dr; p[o + i] = -RHO * acc / 100; }
    }
    return p;
  }

  makeFrame() {
    this.refresh();
    const n = this.n, nI = this.nI, NR = this.NR, NZ = this.NZ, r = this.r, dr = this.dr, f = this.p.fcor;
    const F = () => new Float32Array(n);
    const fr = { v: F(), u: F(), w: F(), spd: F(), zeta: F(), eta: F(), p: F(), th: F(), M: F(), K: F(), tr: F(), psi: F() };
    const pr = this.pressure();
    for (let j = 0; j <= NZ; j++) for (let i = 0; i <= NR; i++) {
      const k = j * nI + i, v = this.v[k], u = this.u[k], w = this.w[k];
      fr.v[k] = v; fr.u[k] = u; fr.w[k] = w; fr.spd[k] = Math.sqrt(u * u + v * v + w * w);
      let z;
      if (i === 0) z = 2 * this.v[k + 1] / dr;
      else if (i === NR) z = (v - this.v[k - 1]) / dr + v / r[i];
      else z = (this.v[k + 1] - this.v[k - 1]) / (2 * dr) + v / r[i];
      fr.zeta[k] = z; fr.eta[k] = this.eta[k]; fr.p[k] = pr[k];
      fr.th[k] = (this.b[k] + this.bf[k]) * TH0 / G;
      fr.M[k] = r[i] * v + 0.5 * f * r[i] * r[i];
      fr.K[k] = this.K[k]; fr.tr[k] = this.tr[k]; fr.psi[k] = this.psi[k];
    }
    return { kind: 'axi', t: this.t, nx: nI, ny: this.nJ, x: Float32Array.from(this.r), y: Float32Array.from(this.z), fields: fr };
  }

  diagnostics() {
    const nI = this.nI, NR = this.NR, NZ = this.NZ;
    let vmax = 0, kv = 0, wmax = -1e9, wmin = 1e9, umin = 0, ke = 0;
    for (let j = 1; j < NZ; j++) for (let i = 1; i < NR; i++) {
      const k = j * nI + i, v = this.v[k], u = this.u[k], w = this.w[k];
      if (Math.abs(v) > Math.abs(vmax)) { vmax = v; kv = k; }
      if (w > wmax) wmax = w; if (w < wmin) wmin = w; if (u < umin) umin = u;
      ke += 0.5 * RHO * (u * u + v * v + w * w) * 2 * Math.PI * this.r[i] * this.dr * this.dz;
    }
    const pr = this.pressure(); let pmin = 0;
    for (let k = 0; k < this.n; k++) if (pr[k] < pmin) pmin = pr[k];
    // max vertical vorticity ζ = dv/dr + v/r (on the axis: 2 v1/dr)
    let zvmax = 0; const dr = this.dr, r = this.r, v = this.v;
    for (let j = 0; j <= NZ; j++) {
      const o = j * nI;
      for (let i = 0; i < NR; i++) {
        const z = i === 0 ? 2 * v[o + 1] / dr : (v[o + i + 1] - v[o + i - 1]) / (2 * dr) + v[o + i] / r[i];
        if (z > zvmax) zvmax = z;
      }
    }
    return { t: this.t, zvmax, vmax: Math.abs(vmax), rmw: this.r[kv % nI] / 1000, zmw: this.z[Math.floor(kv / nI)] / 1000,
             wmax, wmin, umin: -umin, pmin, ke: ke / 1e12 };
  }
}
AxiModel.series = [
  { key: 'vmax', label: 'Max tangential wind', units: 'm/s' },
  { key: 'pmin', label: 'Min pressure perturbation', units: 'hPa' },
  { key: 'zvmax', label: 'Max vertical vorticity', units: 's⁻¹' },
  { key: 'wmax', label: 'Max updraft', units: 'm/s' },
  { key: 'wmin', label: 'Max downdraft (min w)', units: 'm/s' },
  { key: 'umin', label: 'Max inflow speed', units: 'm/s' },
  { key: 'rmw', label: 'Radius of max wind', units: 'km' },
  { key: 'zmw', label: 'Height of max wind', units: 'km' },
  { key: 'ke', label: 'Total kinetic energy', units: 'TJ' },
];
AxiModel.fields = {
  v: { label: 'Tangential wind v', units: 'm/s', signed: true, nc: 'vt', long: 'tangential (azimuthal) velocity', ncu: 'm s-1' },
  u: { label: 'Radial wind u', units: 'm/s', signed: true, nc: 'ur', long: 'radial velocity', ncu: 'm s-1' },
  w: { label: 'Vertical velocity w', units: 'm/s', signed: true, nc: 'w', long: 'vertical velocity', ncu: 'm s-1' },
  spd: { label: 'Wind speed |V|', units: 'm/s', signed: false, nc: 'speed', long: '3D wind speed', ncu: 'm s-1' },
  zeta: { label: 'Vertical vorticity ζ', units: 's⁻¹', signed: true, nc: 'zvort', long: 'vertical vorticity', ncu: 's-1' },
  eta: { label: 'Azimuthal vorticity η', units: 's⁻¹', signed: true, nc: 'avort', long: 'azimuthal (horizontal) vorticity', ncu: 's-1' },
  p: { label: 'Pressure perturbation p′', units: 'hPa', signed: true, nc: 'prspert', long: 'dynamic pressure perturbation (gradient-wind balance)', ncu: 'hPa' },
  th: { label: 'Potential temp. perturbation θ′', units: 'K', signed: true, nc: 'thpert', long: 'potential temperature perturbation (incl. forcing)', ncu: 'K' },
  M: { label: 'Absolute angular momentum M', units: 'm²/s', signed: true, nc: 'angmom', long: 'absolute angular momentum r*v + f*r^2/2', ncu: 'm2 s-1' },
  K: { label: 'Eddy viscosity K', units: 'm²/s', signed: false, nc: 'kmh', long: 'eddy viscosity', ncu: 'm2 s-1' },
  tr: { label: 'Passive tracer', units: '–', signed: false, nc: 'tracer', long: 'passive tracer (initially near-surface layer)', ncu: '1' },
  psi: { label: 'Streamfunction ψ', units: 'm³/s', signed: true, nc: 'psi', long: 'meridional streamfunction', ncu: 'm3 s-1' },
};

// ===========================================================================
// 2D HORIZONTAL (BAROTROPIC) VORTICITY MODEL, doubly periodic
//   dζ/dt = -J(ψ,ζ) - βv - r ζ + ν∇²ζ + 6th-order hyperdiffusion
// ===========================================================================
// Vortex center on a periodic grid: circular (wrap-aware) mean position of the
// points with vorticity above 30% of the maximum, weighted by vorticity.
function vortexCenter(z, N, dx) {
  let mx = -Infinity; for (let k = 0; k < z.length; k++) if (z[k] > mx) mx = z[k];
  const thr = 0.3 * mx, w = 2 * Math.PI / N;
  let sxs = 0, sxc = 0, sys = 0, syc = 0;
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
    const q = z[j * N + i]; if (q <= thr) continue;
    sxs += q * Math.sin(w * i); sxc += q * Math.cos(w * i); sys += q * Math.sin(w * j); syc += q * Math.cos(w * j);
  }
  const ci = ((Math.atan2(sxs, sxc) / w) + N) % N, cj = ((Math.atan2(sys, syc) / w) + N) % N;
  return { x: (ci + 0.5) * dx, y: (cj + 0.5) * dx, i: ci, j: cj };
}

class PlaneModel {
  constructor(p) { this.kind = 'plane'; this.p = Object.assign({}, p); this.init(); }

  init() {
    const p = this.p, N = this.N = Number(p.N);
    this.L = p.L * 1000; this.dx = this.L / N; const n = this.n = N * N;
    const A = () => new Float64Array(n);
    this.z = A(); this.c = A(); this.z1 = A(); this.c1 = A(); this.tz = A(); this.tc = A();
    this.psi = A(); this.u = A(); this.v = A(); this.re = A(); this.im = A();
    this.fft = new FFT(N); this.tre = new Float64Array(N); this.tim = new Float64Array(N);
    this.invLam = A();
    for (let ky = 0; ky < N; ky++) for (let kx = 0; kx < N; kx++) {
      const lam = -4 / (this.dx * this.dx) * (Math.pow(Math.sin(Math.PI * kx / N), 2) + Math.pow(Math.sin(Math.PI * ky / N), 2));
      this.invLam[ky * N + kx] = (kx === 0 && ky === 0) ? 0 : 1 / lam;
    }
    this.W = [];
    for (let o = -3; o <= 3; o++) { const a = new Int32Array(N); for (let i = 0; i < N; i++) a[i] = (i + o + N) % N; this.W.push(a); }
    this.initialConditions();
    this.t = 0; this.nstep = 0; this.dt = 1; this.maxU = 0; this.blown = false;
    this.solvePsi(this.z); this.velocities();
    this.track = [];
  }

  setParam(key, val) { this.p[key] = val; }

  initialConditions() {
    const p = this.p, N = this.N, L = this.L, dx = this.dx, z = this.z, c = this.c;
    const rnd = mulberry32(Math.round(p.seed) || 1);
    const Rm = p.rmax * 1000, Vm = p.vmax, amp = p.amp / 100, m = Math.round(p.m);
    const xc = L / 2, yc = L / 2;
    const phase = rnd() * 2 * Math.PI;
    // random low-wavenumber noise added to perturbations
    const nmodes = 6, nA = [], nP = [];
    for (let q = 1; q <= nmodes; q++) { nA.push(rnd()); nP.push(rnd() * 2 * Math.PI); }
    const noise = (th) => { let s = 0; for (let q = 0; q < nmodes; q++) s += nA[q] * Math.cos((q + 1) * th + nP[q]); return s / nmodes; };
    const gauss = (x, y, x0, y0, a, z0) => z0 * Math.exp(-((x - x0) * (x - x0) + (y - y0) * (y - y0)) / (a * a));
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const x = (i + 0.5) * dx, y = (j + 0.5) * dx, k = j * N + i;
      const rx = x - xc, ry = y - yc, r = Math.hypot(rx, ry), th = Math.atan2(ry, rx);
      let zeta = 0, tr = 0;
      if (p.init === 'ring') {
        const r2 = Rm, r1 = p.inner * Rm, eps = p.core;
        const z2 = 2 * r2 * Vm / ((r2 * r2 - r1 * r1) + eps * r1 * r1);
        const dlt = Math.max(0.06 * Rm, 1.5 * dx); // edge width, resolved on the grid
        const S = (rb) => 0.5 * (1 - Math.tanh((r - rb) / dlt));
        const pert = 1 + amp * (m > 0 ? Math.cos(m * th + phase) : 0) + 0.3 * amp * noise(th);
        zeta = eps * z2 * S(r1) + z2 * (S(r2) - S(r1)) * pert;
        tr = r < r2 ? (r < r1 ? 0.5 : 1) : 0;
      } else if (p.init === 'single') {
        const a = Rm / 1.1209, z0 = Vm / (0.3191 * a);
        zeta = gauss(rx, ry, 0, 0, a, z0) * (1 + amp * (m > 0 ? Math.cos(m * th + phase) : 0));
        tr = r < 2 * Rm ? 1 : 0;
      } else if (p.init === 'two') {
        const a = Rm / 1.1209, z0 = Vm / (0.3191 * a), d = p.sep * Rm / 2;
        zeta = gauss(rx, ry, -d, 0, a, z0) + gauss(rx, ry, d, 0, a, z0 * p.ratio2);
        tr = Math.hypot(rx + d, ry) < 1.5 * Rm ? 1 : Math.hypot(rx - d, ry) < 1.5 * Rm ? 0.5 : 0;
      } else if (p.init === 'shear') {
        const dl = Rm, yy = y - yc;
        const ypert = dl * amp * 3 * ((m > 0 ? Math.cos(2 * Math.PI * m * x / L + phase) : 0) + 0.5 * noise(2 * Math.PI * x / L));
        const s = 1 / Math.cosh((yy - ypert) / dl);
        zeta = Vm / dl * s * s; // u = -Vm tanh(y/δ): cyclonic shear (positive ζ)
        tr = yy > ypert ? 1 : 0;
      }
      z[k] = zeta; c[k] = tr;
    }
    if (p.init === 'turb') {
      const re = this.re, im = this.im, k0 = p.k0;
      for (let ky = 0; ky < N; ky++) for (let kx = 0; kx < N; kx++) {
        const kxx = kx <= N / 2 ? kx : kx - N, kyy = ky <= N / 2 ? ky : ky - N;
        const kk = Math.hypot(kxx, kyy);
        const a = kk === 0 ? 0 : Math.sqrt(Math.pow(kk, 5) * Math.exp(-2 * Math.pow(kk / k0, 2)));
        const ph = rnd() * 2 * Math.PI;
        re[ky * N + kx] = a * Math.cos(ph); im[ky * N + kx] = a * Math.sin(ph);
      }
      fft2(re, im, N, this.fft, true, this.tre, this.tim);
      for (let k = 0; k < this.n; k++) z[k] = re[k];
      for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) c[j * N + i] = ((Math.floor(i / (N / 8)) + Math.floor(j / (N / 8))) % 2);
    }
    // background sinusoidal shear flow U(y) = U0 sin(2πy/L)  →  ζ = -U0 (2π/L) cos(2πy/L)
    if (p.ushear) for (let j = 0; j < N; j++) {
      const y = (j + 0.5) * dx, zb = -p.ushear * 2 * Math.PI / L * Math.cos(2 * Math.PI * y / L);
      for (let i = 0; i < N; i++) z[j * N + i] += zb;
    }
    let mean = 0; for (let k = 0; k < this.n; k++) mean += z[k]; mean /= this.n;
    for (let k = 0; k < this.n; k++) z[k] -= mean;
    if (p.init === 'turb') { // rescale so max wind = vmax
      this.solvePsi(z); this.velocities();
      let mx = 0; for (let k = 0; k < this.n; k++) mx = Math.max(mx, Math.hypot(this.u[k], this.v[k]));
      const s = mx > 0 ? Vm / mx : 1; for (let k = 0; k < this.n; k++) z[k] *= s;
    }
  }

  poisson(src, out) { // ∇² out = src (FD-consistent spectral solve)
    const re = this.re, im = this.im, n = this.n;
    for (let k = 0; k < n; k++) { re[k] = src[k]; im[k] = 0; }
    fft2(re, im, this.N, this.fft, false, this.tre, this.tim);
    for (let k = 0; k < n; k++) { re[k] *= this.invLam[k]; im[k] *= this.invLam[k]; }
    fft2(re, im, this.N, this.fft, true, this.tre, this.tim);
    for (let k = 0; k < n; k++) out[k] = re[k];
  }
  solvePsi(z) { this.poisson(z, this.psi); }

  velocities() {
    const N = this.N, psi = this.psi, u = this.u, v = this.v, W = this.W, i2 = 1 / (2 * this.dx);
    let mx = 0;
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const k = j * N + i;
      u[k] = -(psi[W[4][j] * N + i] - psi[W[2][j] * N + i]) * i2;
      v[k] = (psi[j * N + W[4][i]] - psi[j * N + W[2][i]]) * i2;
      const s = Math.abs(u[k]) + Math.abs(v[k]); if (s > mx) mx = s;
    }
    this.maxU = mx;
  }

  tend(z, c, dt) {
    const p = this.p, N = this.N, dx = this.dx, W = this.W;
    this.solvePsi(z); this.velocities();
    const psi = this.psi, u = this.u, v = this.v, tz = this.tz, tc = this.tc;
    const adv = p.adv, ord = Number(adv), beta = p.beta * 1e-11, drag = p.drag, nu = p.nu;
    const k6 = p.kdiff6 / (64 * dt), id = 1 / dx, id2 = id * id, ar = 1 / (12 * dx * dx);
    const Wm3 = W[0], Wm2 = W[1], Wm1 = W[2], Wp1 = W[4], Wp2 = W[5], Wp3 = W[6];
    const fields = [z, c], outs = [tz, tc];
    for (let j = 0; j < N; j++) {
      const o = j * N, jm1 = Wm1[j] * N, jp1 = Wp1[j] * N, jm2 = Wm2[j] * N, jp2 = Wp2[j] * N, jm3 = Wm3[j] * N, jp3 = Wp3[j] * N;
      for (let i = 0; i < N; i++) {
        const k = o + i, im1 = Wm1[i], ip1 = Wp1[i], im2 = Wm2[i], ip2 = Wp2[i], im3 = Wm3[i], ip3 = Wp3[i];
        for (let f = 0; f < 2; f++) {
          const q = fields[f];
          let a;
          if (adv === 'arakawa') {
            const pE = psi[o + ip1], pW = psi[o + im1], pN = psi[jp1 + i], pS = psi[jm1 + i];
            const pNE = psi[jp1 + ip1], pNW = psi[jp1 + im1], pSE = psi[jm1 + ip1], pSW = psi[jm1 + im1];
            const qE = q[o + ip1], qW = q[o + im1], qN = q[jp1 + i], qS = q[jm1 + i];
            const qNE = q[jp1 + ip1], qNW = q[jp1 + im1], qSE = q[jm1 + ip1], qSW = q[jm1 + im1];
            const J1 = (pE - pW) * (qN - qS) - (pN - pS) * (qE - qW);
            const J2 = pE * (qNE - qSE) - pW * (qNW - qSW) - pN * (qNE - qNW) + pS * (qSE - qSW);
            const J3 = qN * (pNE - pNW) - qS * (pSE - pSW) - qE * (pNE - pSE) + qW * (pNW - pSW);
            a = (J1 + J2 + J3) * ar;
          } else {
            const uu = u[k], vv = v[k];
            a = (uu * upwindP(q[o + im3], q[o + im2], q[o + im1], q[k], q[o + ip1], q[o + ip2], q[o + ip3], uu, ord)
               + vv * upwindP(q[jm3 + i], q[jm2 + i], q[jm1 + i], q[k], q[jp1 + i], q[jp2 + i], q[jp3 + i], vv, ord)) * id;
          }
          const lap = (q[o + ip1] + q[o + im1] + q[jp1 + i] + q[jm1 + i] - 4 * q[k]) * id2;
          const d6 = (q[o + ip3] + q[o + im3] - 6 * (q[o + ip2] + q[o + im2]) + 15 * (q[o + ip1] + q[o + im1]) - 20 * q[k])
                   + (q[jp3 + i] + q[jm3 + i] - 6 * (q[jp2 + i] + q[jm2 + i]) + 15 * (q[jp1 + i] + q[jm1 + i]) - 20 * q[k]);
          let t = -a + nu * lap + k6 * d6;
          if (f === 0) t += -beta * v[k] - drag * q[k];
          outs[f][k] = t;
        }
      }
    }
  }

  computeDt() {
    const p = this.p; let dt = p.dtmax;
    if (this.maxU > 0) dt = Math.min(dt, p.cfl * this.dx / this.maxU);
    if (p.nu > 0) dt = Math.min(dt, 0.2 * this.dx * this.dx / p.nu);
    if (this.dtLimit > 0) dt = Math.min(dt, this.dtLimit); // land exactly on output times
    return Math.max(dt, 1e-4);
  }

  step() {
    const dt = this.computeDt(); this.dt = dt;
    const n = this.n, z = this.z, c = this.c, z1 = this.z1, c1 = this.c1, tz = this.tz, tc = this.tc;
    this.tend(z, c, dt);
    for (let k = 0; k < n; k++) { z1[k] = z[k] + dt / 3 * tz[k]; c1[k] = c[k] + dt / 3 * tc[k]; }
    this.tend(z1, c1, dt);
    for (let k = 0; k < n; k++) { z1[k] = z[k] + dt / 2 * tz[k]; c1[k] = c[k] + dt / 2 * tc[k]; }
    this.tend(z1, c1, dt);
    for (let k = 0; k < n; k++) { z[k] += dt * tz[k]; c[k] += dt * tc[k]; }
    this.t += dt; this.nstep++;
    if (!isFinite(this.maxU) || !isFinite(z[0])) this.blown = true;
  }

  refresh() { this.solvePsi(this.z); this.velocities(); }

  pressure() { // ∇²(p/ρ) = 2(ψxx ψyy − ψxy²) + f ζ
    const N = this.N, psi = this.psi, W = this.W, dx2 = this.dx * this.dx, f = this.p.fcor;
    const rhs = new Float64Array(this.n), out = new Float64Array(this.n);
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const k = j * N + i, jp = W[4][j] * N, jm = W[2][j] * N, ip = W[4][i], im = W[2][i];
      const pxx = (psi[j * N + ip] - 2 * psi[k] + psi[j * N + im]) / dx2;
      const pyy = (psi[jp + i] - 2 * psi[k] + psi[jm + i]) / dx2;
      const pxy = (psi[jp + ip] - psi[jp + im] - psi[jm + ip] + psi[jm + im]) / (4 * dx2);
      rhs[k] = 2 * (pxx * pyy - pxy * pxy) + f * this.z[k];
    }
    this.poisson(rhs, out);
    for (let k = 0; k < this.n; k++) out[k] *= RHO / 100;
    return out;
  }

  center() { return vortexCenter(this.z, this.N, this.dx); }

  makeFrame() {
    this.refresh();
    const N = this.N, n = this.n, W = this.W, dx = this.dx;
    const F = () => new Float32Array(n);
    const fr = { zeta: F(), psi: F(), spd: F(), u: F(), v: F(), p: F(), ow: F(), tr: F() };
    const pr = this.pressure();
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const k = j * N + i, u = this.u, v = this.v;
      const jp = W[4][j] * N + i, jm = W[2][j] * N + i, ip = j * N + W[4][i], im = j * N + W[2][i];
      const ux = (u[ip] - u[im]) / (2 * dx), uy = (u[jp] - u[jm]) / (2 * dx), vx = (v[ip] - v[im]) / (2 * dx), vy = (v[jp] - v[jm]) / (2 * dx);
      const sn = ux - vy, ss = vx + uy;
      fr.zeta[k] = this.z[k]; fr.psi[k] = this.psi[k]; fr.u[k] = u[k]; fr.v[k] = v[k];
      fr.spd[k] = Math.hypot(u[k], v[k]); fr.p[k] = pr[k]; fr.ow[k] = sn * sn + ss * ss - this.z[k] * this.z[k]; fr.tr[k] = this.c[k];
    }
    const x = new Float32Array(N); for (let i = 0; i < N; i++) x[i] = (i + 0.5) * dx;
    return { kind: 'plane', t: this.t, nx: N, ny: N, x, y: x.slice(), fields: fr };
  }

  diagnostics() {
    this.refresh();
    let zmax = -Infinity, zmin = Infinity, smax = 0, ke = 0, ens = 0;
    for (let k = 0; k < this.n; k++) {
      const z = this.z[k], s2 = this.u[k] * this.u[k] + this.v[k] * this.v[k];
      if (z > zmax) zmax = z; if (z < zmin) zmin = z; if (s2 > smax) smax = s2;
      ke += 0.5 * s2; ens += 0.5 * z * z;
    }
    const pr = this.pressure(); let pmin = Infinity; for (let k = 0; k < this.n; k++) if (pr[k] < pmin) pmin = pr[k];
    const c = this.center();
    this.track.push([this.t, c.x, c.y]);
    return { t: this.t, zmax, zmin, smax: Math.sqrt(smax), pmin, ke: ke / this.n, ens: ens / this.n, cx: c.x / 1000, cy: c.y / 1000 };
  }
}
PlaneModel.series = [
  { key: 'smax', label: 'Max wind speed', units: 'm/s' },
  { key: 'zmax', label: 'Max vorticity', units: 's⁻¹' },
  { key: 'zmin', label: 'Min vorticity', units: 's⁻¹' },
  { key: 'pmin', label: 'Min pressure perturbation', units: 'hPa' },
  { key: 'ke', label: 'Mean kinetic energy', units: 'm²/s²' },
  { key: 'ens', label: 'Mean enstrophy', units: 's⁻²' },
  { key: 'cx', label: 'Vortex center x', units: 'km' },
  { key: 'cy', label: 'Vortex center y', units: 'km' },
];
PlaneModel.fields = {
  zeta: { label: 'Vertical vorticity ζ', units: 's⁻¹', signed: true, nc: 'zvort', long: 'vertical vorticity', ncu: 's-1' },
  spd: { label: 'Wind speed', units: 'm/s', signed: false, nc: 'speed', long: 'horizontal wind speed', ncu: 'm s-1' },
  u: { label: 'Zonal wind u', units: 'm/s', signed: true, nc: 'u', long: 'x-component of velocity', ncu: 'm s-1' },
  v: { label: 'Meridional wind v', units: 'm/s', signed: true, nc: 'v', long: 'y-component of velocity', ncu: 'm s-1' },
  p: { label: 'Pressure perturbation p′', units: 'hPa', signed: true, nc: 'prspert', long: 'balanced pressure perturbation', ncu: 'hPa' },
  ow: { label: 'Okubo–Weiss parameter', units: 's⁻²', signed: true, nc: 'okubo_weiss', long: 'Okubo-Weiss parameter (strain^2 - vorticity^2)', ncu: 's-2' },
  psi: { label: 'Streamfunction ψ', units: 'm²/s', signed: true, nc: 'psi', long: 'streamfunction', ncu: 'm2 s-1' },
  tr: { label: 'Passive tracer', units: '–', signed: false, nc: 'tracer', long: 'passive tracer', ncu: '1' },
};

// ===========================================================================
// NetCDF-3 classic writer (CDF-1). Big-endian. Time is the record (unlimited)
// dimension so VisIt / ParaView / xarray treat it as time.
// spec = { dims:[{name,len}] (len 0 = record dim), numrecs, gatts:[[k,v]],
//          vars:[{name, dims:[...], type:'f'|'d', atts:[[k,v]], data | rec:(r)=>TypedArray}] }
// Returns an array of ArrayBuffer parts (pass to new Blob(parts)).
// ===========================================================================
function ncWrite(spec) {
  const enc = new TextEncoder();
  const dimIndex = {}; spec.dims.forEach((d, i) => (dimIndex[d.name] = i));
  const recDim = spec.dims.findIndex((d) => d.len === 0);
  const tsize = (t) => (t === 'd' ? 8 : 4);
  const pad4 = (n) => (n + 3) & ~3;
  const buildHeader = (begins) => {
    const bytes = [];
    const i32 = (v) => bytes.push((v >>> 24) & 255, (v >>> 16) & 255, (v >>> 8) & 255, v & 255);
    const name = (s) => { const b = enc.encode(s); i32(b.length); for (const x of b) bytes.push(x); while (bytes.length % 4) bytes.push(0); };
    const atts = (list) => {
      if (!list || !list.length) { i32(0); i32(0); return; }
      i32(12); i32(list.length);
      for (const [k, v] of list) {
        name(k);
        if (typeof v === 'string') {
          const b = enc.encode(v); i32(2); i32(b.length); for (const x of b) bytes.push(x); while (bytes.length % 4) bytes.push(0);
        } else {
          const arr = Array.isArray(v) ? v : [v]; i32(6); i32(arr.length);
          const dv = new DataView(new ArrayBuffer(8));
          for (const x of arr) { dv.setFloat64(0, Number(x), false); for (let q = 0; q < 8; q++) bytes.push(dv.getUint8(q)); }
        }
      }
    };
    bytes.push(67, 68, 70, 1); // 'CDF' 0x01
    i32(spec.numrecs);
    i32(10); i32(spec.dims.length);
    for (const d of spec.dims) { name(d.name); i32(d.len); }
    atts(spec.gatts);
    i32(11); i32(spec.vars.length);
    spec.vars.forEach((v, vi) => {
      name(v.name); i32(v.dims.length); for (const d of v.dims) i32(dimIndex[d]);
      atts(v.atts); i32(v.type === 'd' ? 6 : 5); i32(v.vsize); i32(begins[vi]);
    });
    return new Uint8Array(bytes);
  };
  for (const v of spec.vars) {
    v.isRec = v.dims.length > 0 && dimIndex[v.dims[0]] === recDim;
    let cnt = 1; for (const d of v.dims) { const L = spec.dims[dimIndex[d]].len; if (L > 0) cnt *= L; }
    v.count = cnt; v.vsize = pad4(cnt * tsize(v.type));
  }
  const hdrLen = buildHeader(spec.vars.map(() => 0)).length;
  const begins = []; let off = hdrLen;
  for (const v of spec.vars) if (!v.isRec) { begins[spec.vars.indexOf(v)] = off; off += v.vsize; }
  const recStart = off; let recSize = 0;
  for (const v of spec.vars) if (v.isRec) { begins[spec.vars.indexOf(v)] = recStart + recSize; recSize += v.vsize; }
  if (recStart + recSize * spec.numrecs > 2147483647) throw new Error('File would exceed 2 GB (NetCDF classic limit). Export fewer frames or variables.');
  const parts = [buildHeader(begins).buffer];
  const chunk = (arr, type, vsize) => {
    const buf = new ArrayBuffer(vsize), dv = new DataView(buf);
    if (type === 'd') for (let q = 0; q < arr.length; q++) dv.setFloat64(q * 8, arr[q], false);
    else for (let q = 0; q < arr.length; q++) dv.setFloat32(q * 4, arr[q], false);
    return buf;
  };
  for (const v of spec.vars) if (!v.isRec) parts.push(chunk(v.data, v.type, v.vsize));
  for (let r = 0; r < spec.numrecs; r++) for (const v of spec.vars) if (v.isRec) {
    const a = v.rec(r);
    if (a.length !== v.count) throw new Error('Size mismatch for ' + v.name);
    parts.push(chunk(a, v.type, v.vsize));
  }
  return parts;
}

return { AxiModel, PlaneModel, ncWrite, vortexCenter, G, TH0, RHO };
})();
if (typeof module !== 'undefined') module.exports = Core;
