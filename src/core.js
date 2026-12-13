// ============================================================================
// VortexLab numerical core (no DOM). Two models:
//   AxiModel   - axisymmetric (r–z) Boussinesq vortex model
//   Model3D    - full 3D (x–y–z) Boussinesq model on a C-grid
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
  const lo = par ? -1e9 : 0;
  // value at offset o, mirrored across the low boundary with parity `par`
  const g = hyperVal;
  if (i - 3 >= lo && i + 3 <= N) return (g(q, k, s, i, 3, par) + g(q, k, s, i, -3, par) - 6 * (g(q, k, s, i, 2, par) + g(q, k, s, i, -2, par)) + 15 * (g(q, k, s, i, 1, par) + g(q, k, s, i, -1, par)) - 20 * q[k]) / 64;
  if (i - 2 >= lo && i + 2 <= N) return -(g(q, k, s, i, 2, par) + g(q, k, s, i, -2, par) - 4 * (g(q, k, s, i, 1, par) + g(q, k, s, i, -1, par)) + 6 * q[k]) / 16;
  return (q[k + s] + q[k - s] - 2 * q[k]) / 4;
}
function hyperVal(q, k, s, i, o, par) { const ii = i + o; return ii >= 0 ? q[k + o * s] : par * q[k + (-ii - i) * s]; }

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
// 2D FFT of an NY×NX array (row-major, x fastest); fx/fy are FFT objects of size NX/NY
function fft2(re, im, NX, NY, fx, fy, inverse, tr, ti) {
  for (let j = 0; j < NY; j++) {
    const o = j * NX;
    for (let i = 0; i < NX; i++) { tr[i] = re[o + i]; ti[i] = im[o + i]; }
    fx.transform(tr, ti, inverse);
    for (let i = 0; i < NX; i++) { re[o + i] = tr[i]; im[o + i] = ti[i]; }
  }
  for (let i = 0; i < NX; i++) {
    for (let j = 0; j < NY; j++) { tr[j] = re[j * NX + i]; ti[j] = im[j * NX + i]; }
    fy.transform(tr, ti, inverse);
    for (let j = 0; j < NY; j++) { re[j * NX + i] = tr[j]; im[j * NX + i] = ti[j]; }
  }
  if (inverse) { const s = 1 / (NX * NY); for (let k = 0; k < NX * NY; k++) { re[k] *= s; im[k] *= s; } }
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
    const [NR, NZ] = p.nr ? [Number(p.nr), Number(p.nz)] : String(p.grid).split('x').map(Number); // grid = "NRxNZ" in older settings files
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
// FULL 3D MODEL
// Boussinesq, incompressible, Arakawa C-grid (staggered like CM1). Periodic in
// x and y, rigid ground and lid in z. Pressure comes from a Poisson solve
// (FFT in x and y, tridiagonal in z) applied as a projection at every RK3 stage.
// Prognostic: u, v, w, buoyancy b, tracer.
// ===========================================================================
// vertical hyperdiffusion term, zero on the boundary levels (no stencil there)
function hyperZ(q, idx, s, k, kmax) { return k > 0 && k < kmax ? hyper(q, idx, s, k, kmax, 0) : 0; }
function zDeriv(q, idx, s, k, kmax, c, order) {
  if (k === 0) return c >= 0 ? 0 : q[idx + s] - q[idx];
  if (k === kmax) return c >= 0 ? q[idx] - q[idx - s] : 0;
  return upwindDeriv(q, idx, s, k, kmax, c, order);
}

// Vortex center on a periodic grid: circular (wrap-aware) mean position of the
// points with vorticity above 30% of the maximum, weighted by vorticity.
function vortexCenter(z, nx, dx, ny) {
  ny = ny || nx;
  let mx = -Infinity; for (let k = 0; k < nx * ny; k++) if (z[k] > mx) mx = z[k];
  const thr = 0.3 * mx, wx = 2 * Math.PI / nx, wy = 2 * Math.PI / ny;
  let sxs = 0, sxc = 0, sys = 0, syc = 0;
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const q = z[j * nx + i]; if (q <= thr) continue;
    sxs += q * Math.sin(wx * i); sxc += q * Math.cos(wx * i); sys += q * Math.sin(wy * j); syc += q * Math.cos(wy * j);
  }
  const ci = ((Math.atan2(sxs, sxc) / wx) + nx) % nx, cj = ((Math.atan2(sys, syc) / wy) + ny) % ny;
  return { x: (ci + 0.5) * dx, y: (cj + 0.5) * dx, i: ci, j: cj };
}

// grid size from the parameters (nx, ny, nz; older settings files used grid3 = "NxNZ")
function grid3dims(p) {
  if (p.nx) return [Number(p.nx), Number(p.ny || p.nx), Number(p.nz)];
  const [n, nz] = String(p.grid3 || '32x32').split('x').map(Number); return [n, n, nz];
}

class Model3D {
  constructor(p) { this.kind = 'xyz'; this.p = Object.assign({}, p); this.init(); }

  init() {
    const p = this.p;
    const [NX, NY, NZ] = grid3dims(p);
    for (const n of [NX, NY]) if (!(n >= 8 && (n & (n - 1)) === 0)) throw new Error('nx and ny must be powers of 2 (8, 16, 32, 64, 128 …)');
    this.NX = NX; this.NY = NY; this.NZ = NZ;
    // dx = dy: the domain width slider sets x; the y width follows from ny/nx
    this.Lx = p.L * 1000; this.dx = this.Lx / NX; this.Ly = NY * this.dx; this.L = this.Lx;
    this.H = p.H * 1000; this.dz = this.H / NZ;
    const nh = this.nh = NX * NY, n = this.n = nh * NZ, nw = this.nw = nh * (NZ + 1);
    const A = (m) => new Float64Array(m);
    this.u = A(n); this.v = A(n); this.w = A(nw); this.b = A(n); this.tr = A(n);
    this.u1 = A(n); this.v1 = A(n); this.w1 = A(nw); this.b1 = A(n); this.tr1 = A(n);
    this.tu = A(n); this.tv = A(n); this.tw = A(nw); this.tb = A(n); this.tt = A(n);
    // "slow" tendencies (turbulence, numerical diffusion, drag, damping): computed at the
    // first RK stage and held fixed for the other two, as CM1 does
    this.su = A(n); this.sv = A(n); this.sw = A(nw); this.sb = A(n); this.st = A(n);
    this.uc = A(n); this.vc = A(n); this.wc = A(n);
    this.K = A(n); this.phi = A(n); this.bf = A(nw); this.re = A(n); this.im = A(n);
    this.zc = A(NZ); this.zw = A(NZ + 1);
    for (let k = 0; k < NZ; k++) this.zc[k] = (k + 0.5) * this.dz;
    for (let k = 0; k <= NZ; k++) this.zw[k] = k * this.dz;
    this.fftx = new FFT(NX); this.ffty = NY === NX ? this.fftx : new FFT(NY);
    this.tre = A(Math.max(NX, NY)); this.tim = A(Math.max(NX, NY));
    this.lamH = A(nh);
    for (let ky = 0; ky < NY; ky++) for (let kx = 0; kx < NX; kx++)
      this.lamH[ky * NX + kx] = -4 / (this.dx * this.dx) * (Math.pow(Math.sin(Math.PI * kx / NX), 2) + Math.pow(Math.sin(Math.PI * ky / NY), 2));
    // periodic neighbor index tables for offsets -3..3 (Wr: x, Wy: y)
    const wrap = (n) => { const out = []; for (let o = -3; o <= 3; o++) { const a = new Int32Array(n); for (let i = 0; i < n; i++) a[i] = (i + o + n) % n; out.push(a); } return out; };
    this.Wr = wrap(NX); this.Wy = wrap(NY);
    this.cpz = A(NZ); this.dpr = A(NZ); this.dpi = A(NZ);
    this.buildBase(); this.buildForcing(); this.buildRD();
    this.initialConditions();
    this.project(this.u, this.v, this.w, 1);
    this.phi.fill(0);
    this.t = 0; this.nstep = 0; this.dt = Math.min(1, p.dtmax); this.blown = false;
    this.maxU = 0; this.maxW = 0; this.maxK = p.kconst;
    this.track = [];
    this.tend(this.u, this.v, this.w, this.b, this.tr, this.dt, true);
  }

  setParam(key, val) {
    this.p[key] = val;
    if (['forcing', 'fB', 'frad', 'fzc', 'fdep'].includes(key)) this.buildForcing();
    if (['irdamp', 'zd', 'rdalpha'].includes(key)) this.buildRD();
  }

  buildBase() {
    const p = this.p; this.Ub = new Float64Array(this.NZ);
    for (let k = 0; k < this.NZ; k++) this.Ub[k] = p.usfc + (p.utop - p.usfc) * this.zc[k] / this.H;
  }

  buildForcing() {
    const p = this.p, NX = this.NX, NY = this.NY, nh = this.nh, bf = this.bf; bf.fill(0);
    if (p.forcing !== 'on') return;
    const rf = p.frad * 1000, z1 = (p.fzc - p.fdep / 2) * 1000, z2 = (p.fzc + p.fdep / 2) * 1000, xc = this.Lx / 2, yc = this.Ly / 2;
    for (let k = 0; k <= this.NZ; k++) {
      const z = this.zw[k]; if (z <= z1 || z >= z2) continue;
      const fz = Math.pow(Math.sin(Math.PI * (z - z1) / (z2 - z1)), 2);
      for (let j = 0; j < NY; j++) for (let i = 0; i < NX; i++) {
        const x = (i + 0.5) * this.dx - xc, y = (j + 0.5) * this.dx - yc;
        bf[k * nh + j * NX + i] = p.fB * fz * Math.exp(-(x * x + y * y) / (rf * rf));
      }
    }
  }

  buildRD() {
    const p = this.p, NZ = this.NZ;
    this.rdc = new Float64Array(NZ); this.rdw = new Float64Array(NZ + 1);
    if (p.irdamp !== 'on') return;
    const zd = p.zd * 1000; if (zd >= this.H) return;
    const f = (z) => (z > zd ? p.rdalpha * 0.5 * (1 - Math.cos(Math.PI * (z - zd) / (this.H - zd))) : 0);
    for (let k = 0; k < NZ; k++) this.rdc[k] = f(this.zc[k]);
    for (let k = 0; k <= NZ; k++) this.rdw[k] = f(this.zw[k]);
  }

  initialConditions() {
    const p = this.p, NX = this.NX, NY = this.NY, NZ = this.NZ, nh = this.nh, dx = this.dx, L = Math.min(this.Lx, this.Ly), xc = this.Lx / 2, yc = this.Ly / 2;
    const rnd = mulberry32(Math.round(p.seed) || 1);
    const Rm = p.rmax * 1000, Vm = p.vmax;
    const vt = (r) => {
      if (p.vtype === 'rankine') return r < Rm ? Vm * r / Rm : Vm * Rm / r;
      if (p.vtype === 'lamb') return r > 0 ? Vm * (Rm / r) * (1 - Math.exp(-1.2564 * (r / Rm) * (r / Rm))) / (1 - Math.exp(-1.2564)) : 0;
      return 0;
    };
    const taper = (r) => (r < 0.35 * L ? 1 : r < 0.5 * L ? Math.pow(Math.cos(0.5 * Math.PI * (r - 0.35 * L) / (0.15 * L)), 2) : 0);
    const swirl = (x, y) => { const r = Math.hypot(x, y); return r > 1e-9 ? vt(r) * taper(r) / r : 0; }; // v_t / r
    const zt = Math.min(500, 0.15 * this.H);
    for (let k = 0; k < NZ; k++) {
      const z = this.zc[k];
      for (let j = 0; j < NY; j++) for (let i = 0; i < NX; i++) {
        const idx = k * nh + j * NX + i;
        { const x = i * dx - xc, y = (j + 0.5) * dx - yc; this.u[idx] = this.Ub[k] - swirl(x, y) * y; }
        { const x = (i + 0.5) * dx - xc, y = j * dx - yc; this.v[idx] = swirl(x, y) * x; }
        const x = (i + 0.5) * dx - xc, y = (j + 0.5) * dx - yc;
        let b = 0;
        if (p.bub_dt > 0) {
          const d = Math.sqrt((x * x + y * y) / Math.pow(p.bub_rh * 1000, 2) + Math.pow((z - p.bub_zc * 1000) / (p.bub_rv * 1000), 2));
          if (d < 1) b = G * p.bub_dt / TH0 * Math.pow(Math.cos(0.5 * Math.PI * d), 2);
        }
        if (p.pert > 0 && z < 0.5 * this.H) b += G * p.pert / TH0 * (2 * rnd() - 1);
        this.b[idx] = b;
        this.tr[idx] = 0.5 * (1 - Math.tanh((z - zt) / (0.25 * zt)));
      }
    }
  }

  // Make (u,v,w) non-divergent: solve ∇²φ = ∇·u / cdt, then u -= cdt ∇φ
  project(u, v, w, cdt) {
    const NX = this.NX, NY = this.NY, NZ = this.NZ, nh = this.nh, dx = this.dx, dz = this.dz;
    const re = this.re, im = this.im, phi = this.phi;
    const ip1 = this.Wr[4], im1 = this.Wr[2], jp1 = this.Wy[4], jm1 = this.Wy[2];
    for (let k = 0; k < NZ; k++) for (let j = 0; j < NY; j++) {
      const r = k * nh + j * NX, rp = k * nh + jp1[j] * NX;
      for (let i = 0; i < NX; i++) {
        const idx = r + i;
        re[idx] = ((u[r + ip1[i]] - u[idx]) / dx + (v[rp + i] - v[idx]) / dx + (w[idx + nh] - w[idx]) / dz) / cdt;
        im[idx] = 0;
      }
    }
    for (let k = 0; k < NZ; k++) fft2(re.subarray(k * nh, (k + 1) * nh), im.subarray(k * nh, (k + 1) * nh), NX, NY, this.fftx, this.ffty, false, this.tre, this.tim);
    const a = 1 / (dz * dz), cp = this.cpz, dr = this.dpr, di = this.dpi;
    for (let m = 0; m < nh; m++) {
      if (m === 0) { for (let k = 0; k < NZ; k++) { re[k * nh] = 0; im[k * nh] = 0; } continue; }
      const lam = this.lamH[m];
      for (let k = 0; k < NZ; k++) {
        const bk = (k === 0 || k === NZ - 1 ? -a : -2 * a) + lam;
        const fr = re[k * nh + m], fi = im[k * nh + m];
        if (k === 0) { cp[0] = a / bk; dr[0] = fr / bk; di[0] = fi / bk; }
        else { const mm = bk - a * cp[k - 1]; cp[k] = a / mm; dr[k] = (fr - a * dr[k - 1]) / mm; di[k] = (fi - a * di[k - 1]) / mm; }
      }
      re[(NZ - 1) * nh + m] = dr[NZ - 1]; im[(NZ - 1) * nh + m] = di[NZ - 1];
      for (let k = NZ - 2; k >= 0; k--) {
        re[k * nh + m] = dr[k] - cp[k] * re[(k + 1) * nh + m];
        im[k * nh + m] = di[k] - cp[k] * im[(k + 1) * nh + m];
      }
    }
    for (let k = 0; k < NZ; k++) fft2(re.subarray(k * nh, (k + 1) * nh), im.subarray(k * nh, (k + 1) * nh), NX, NY, this.fftx, this.ffty, true, this.tre, this.tim);
    phi.set(re);
    for (let k = 0; k < NZ; k++) for (let j = 0; j < NY; j++) {
      const r = k * nh + j * NX, rm = k * nh + jm1[j] * NX;
      for (let i = 0; i < NX; i++) {
        const idx = r + i;
        u[idx] -= cdt * (phi[idx] - phi[r + im1[i]]) / dx;
        v[idx] -= cdt * (phi[idx] - phi[rm + i]) / dx;
      }
    }
    for (let k = 1; k < NZ; k++) {
      let mean = 0;
      for (let q = 0; q < nh; q++) { const idx = k * nh + q; w[idx] -= cdt * (phi[idx] - phi[idx - nh]) / dz; mean += w[idx]; }
      mean /= nh; for (let q = 0; q < nh; q++) w[k * nh + q] -= mean;
    }
  }

  centers(u, v, w) {
    const NX = this.NX, NY = this.NY, NZ = this.NZ, nh = this.nh, ip1 = this.Wr[4], jp1 = this.Wy[4], uc = this.uc, vc = this.vc, wc = this.wc;
    let mu = 0, mw = 0;
    for (let k = 0; k < NZ; k++) for (let j = 0; j < NY; j++) {
      const r = k * nh + j * NX, rp = k * nh + jp1[j] * NX;
      for (let i = 0; i < NX; i++) {
        const idx = r + i;
        uc[idx] = 0.5 * (u[idx] + u[r + ip1[i]]); vc[idx] = 0.5 * (v[idx] + v[rp + i]); wc[idx] = 0.5 * (w[idx] + w[idx + nh]);
        const a = Math.max(Math.abs(u[idx]), Math.abs(v[idx])); if (a > mu) mu = a;
        const b = Math.abs(w[idx]); if (b > mw) mw = b;
      }
    }
    this.maxU = mu; this.maxW = mw;
  }

  computeK(b) {
    const p = this.p, K = this.K, kc = p.kconst;
    if (p.sgs !== 'smag') { K.fill(kc); this.maxK = kc; return; }
    const NX = this.NX, NY = this.NY, NZ = this.NZ, nh = this.nh, dx = this.dx, dz = this.dz;
    const uc = this.uc, vc = this.vc, wc = this.wc, ip1 = this.Wr[4], im1 = this.Wr[2], jp1 = this.Wy[4], jm1 = this.Wy[2];
    const L2 = Math.pow(p.cs * Math.cbrt(dx * dx * dz), 2), Pr = p.pr, n2 = p.n2;
    const Kcap = 0.15 * Math.min(dx * dx, dz * dz) / 0.02;
    let mk = 0;
    for (let k = 0; k < NZ; k++) {
      const ku = k < NZ - 1 ? nh : 0, kd = k > 0 ? nh : 0, dzz = (ku + kd) / nh * dz || dz;
      for (let j = 0; j < NY; j++) {
        const r = k * nh + j * NX, rp = k * nh + jp1[j] * NX, rm = k * nh + jm1[j] * NX;
        for (let i = 0; i < NX; i++) {
          const idx = r + i, e = r + ip1[i], wv = r + im1[i], nn = rp + i, s = rm + i;
          const ux = (uc[e] - uc[wv]) / (2 * dx), uy = (uc[nn] - uc[s]) / (2 * dx), uz = (uc[idx + ku] - uc[idx - kd]) / dzz;
          const vx = (vc[e] - vc[wv]) / (2 * dx), vy = (vc[nn] - vc[s]) / (2 * dx), vz = (vc[idx + ku] - vc[idx - kd]) / dzz;
          const wx = (wc[e] - wc[wv]) / (2 * dx), wy = (wc[nn] - wc[s]) / (2 * dx), wz = (wc[idx + ku] - wc[idx - kd]) / dzz;
          const S2 = 2 * (ux * ux + vy * vy + wz * wz) + (uy + vx) ** 2 + (uz + wx) ** 2 + (vz + wy) ** 2;
          const N2 = n2 + (b[idx + ku] - b[idx - kd]) / dzz;
          const kk = Math.min(kc + L2 * Math.sqrt(Math.max(0, S2 - N2 / Pr)), Kcap);
          K[idx] = kk; if (kk > mk) mk = kk;
        }
      }
    }
    this.maxK = mk;
  }

  tend(u, v, w, b, tr, dt, slow) {
    const p = this.p, NX = this.NX, NY = this.NY, NZ = this.NZ, nh = this.nh, dx = this.dx, dz = this.dz, Wr = this.Wr;
    this.centers(u, v, w); if (slow) this.computeK(b);
    const su = this.su, sv = this.sv, sw = this.sw, sb = this.sb, st = this.st;
    const uc = this.uc, vc = this.vc, wc = this.wc, K = this.K, bf = this.bf, Ub = this.Ub, rdc = this.rdc, rdw = this.rdw;
    const tu = this.tu, tv = this.tv, tw = this.tw, tb = this.tb, tt = this.tt;
    const ord = Number(p.adv), f = p.fcor, N2 = p.n2, iPr = 1 / p.pr, cd = p.cd;
    const k6 = dt > 0 ? (p.kdiff6 || 0) / dt : 0, semi = p.bbc === 'semi', gs = p.bbc === 'noslip' ? -1 : 1;
    const idx2 = 1 / (dx * dx), idz2 = 1 / (dz * dz), idx1 = 1 / dx, idz1 = 1 / dz;
    const [m3, m2, m1, , p1, p2, p3] = Wr;            // x neighbors
    const [jm3, jm2, jm1, , jp1, jp2, jp3] = this.Wy; // y neighbors (row offsets below are j*NX)
    const N = NX;
    // derivative helpers (undivided)
    const dX = (q, r, i, c) => upwindP(q[r + m3[i]], q[r + m2[i]], q[r + m1[i]], q[r + i], q[r + p1[i]], q[r + p2[i]], q[r + p3[i]], c, ord);
    const dY = (q, pl, j, i, c) => upwindP(q[pl + jm3[j] * N + i], q[pl + jm2[j] * N + i], q[pl + jm1[j] * N + i], q[pl + j * N + i], q[pl + jp1[j] * N + i], q[pl + jp2[j] * N + i], q[pl + jp3[j] * N + i], c, ord);
    const h6 = (q, r, pl, j, i) => {
      const o = r + i, c0 = q[o];
      const x6 = q[r + p3[i]] + q[r + m3[i]] - 6 * (q[r + p2[i]] + q[r + m2[i]]) + 15 * (q[r + p1[i]] + q[r + m1[i]]) - 20 * c0;
      const y6 = q[pl + jp3[j] * N + i] + q[pl + jm3[j] * N + i] - 6 * (q[pl + jp2[j] * N + i] + q[pl + jm2[j] * N + i]) + 15 * (q[pl + jp1[j] * N + i] + q[pl + jm1[j] * N + i]) - 20 * c0;
      return (x6 + y6) / 64;
    };
    const lapH = (q, r, pl, j, i) => (q[r + p1[i]] + q[r + m1[i]] + q[pl + jp1[j] * N + i] + q[pl + jm1[j] * N + i] - 4 * q[r + i]) * idx2;
    // ---- u (west face of cell i) and v (south face of cell j) ----
    for (let k = 0; k < NZ; k++) {
      const pl = k * nh, Ubk = Ub[k], rdk = rdc[k];
      for (let j = 0; j < NY; j++) {
        const r = pl + j * N, rp = pl + jp1[j] * N, rm = pl + jm1[j] * N;
        for (let i = 0; i < NX; i++) {
          const idx = r + i, iw = m1[i], ie = p1[i];
          // --- u ---
          const uu = u[idx];
          const vu = 0.25 * (v[r + iw] + v[idx] + v[rp + iw] + v[rp + i]);
          const wu = 0.25 * (w[r + iw] + w[idx] + w[r + iw + nh] + w[idx + nh]);
          let adv = (uu * dX(u, r, i, uu) + vu * dY(u, pl, j, i, vu)) * idx1 + wu * zDeriv(u, idx, nh, k, NZ - 1, wu, ord) * idz1;
          const uUp = k < NZ - 1 ? u[idx + nh] : uu, uDn = k > 0 ? u[idx - nh] : gs * uu;
          const Ku = slow ? 0.5 * (K[idx] + K[r + iw]) : 0;
          if (slow) {
            let s = Ku * (lapH(u, r, pl, j, i) + (uUp - 2 * uu + uDn) * idz2) - rdk * (uu - Ubk);
            if (k6) s += k6 * (h6(u, r, pl, j, i) + hyperZ(u, idx, nh, k, NZ - 1));
            if (semi && k === 0) s -= cd * Math.sqrt(uu * uu + vu * vu) * uu * idz1;
            su[idx] = s;
          }
          tu[idx] = -adv + f * vu + su[idx];
          // --- v ---
          const vv = v[idx];
          const uv = 0.25 * (u[rm + i] + u[rm + ie] + u[idx] + u[r + ie]);
          const wv = 0.25 * (w[rm + i] + w[idx] + w[rm + i + nh] + w[idx + nh]);
          adv = (uv * dX(v, r, i, uv) + vv * dY(v, pl, j, i, vv)) * idx1 + wv * zDeriv(v, idx, nh, k, NZ - 1, wv, ord) * idz1;
          const vUp = k < NZ - 1 ? v[idx + nh] : vv, vDn = k > 0 ? v[idx - nh] : gs * vv;
          const Kv = slow ? 0.5 * (K[idx] + K[rm + i]) : 0;
          if (slow) {
            let s = Kv * (lapH(v, r, pl, j, i) + (vUp - 2 * vv + vDn) * idz2) - rdk * vv;
            if (k6) s += k6 * (h6(v, r, pl, j, i) + hyperZ(v, idx, nh, k, NZ - 1));
            if (semi && k === 0) s -= cd * Math.sqrt(uv * uv + vv * vv) * vv * idz1;
            sv[idx] = s;
          }
          tv[idx] = -adv - f * (uv - Ubk) + sv[idx];
          // --- scalars at the cell center ---
          const ua = uc[idx], va = vc[idx], wa = wc[idx];
          for (let s = 0; s < 2; s++) {
            const q = s === 0 ? b : tr, q0 = q[idx];
            const a2 = (ua * dX(q, r, i, ua) + va * dY(q, pl, j, i, va)) * idx1 + wa * zDeriv(q, idx, nh, k, NZ - 1, wa, ord) * idz1;
            const sa = s === 0 ? sb : st;
            if (slow) {
              const qUp = k < NZ - 1 ? q[idx + nh] : q0, qDn = k > 0 ? q[idx - nh] : q0;
              let ss = K[idx] * iPr * (lapH(q, r, pl, j, i) + (qUp - 2 * q0 + qDn) * idz2);
              if (k6) ss += k6 * (h6(q, r, pl, j, i) + hyperZ(q, idx, nh, k, NZ - 1));
              if (s === 0) ss -= rdk * q0;
              sa[idx] = ss;
            }
            if (s === 0) tb[idx] = -a2 - N2 * wa + sa[idx]; else tt[idx] = -a2 + sa[idx];
          }
        }
      }
    }
    // ---- w (bottom face of cell k), interior levels 1..NZ-1 ----
    for (let q = 0; q < nh; q++) { tw[q] = 0; tw[NZ * nh + q] = 0; }
    for (let k = 1; k < NZ; k++) {
      const pl = k * nh, pd = pl - nh, rdk = rdw[k];
      for (let j = 0; j < NY; j++) {
        const r = pl + j * N, rd = pd + j * N, rpu = pl + jp1[j] * N, rpd = pd + jp1[j] * N;
        for (let i = 0; i < NX; i++) {
          const idx = r + i, ie = p1[i], ww = w[idx];
          const uw = 0.25 * (u[rd + i] + u[rd + ie] + u[idx] + u[r + ie]);
          const vw = 0.25 * (v[rd + i] + v[rpd + i] + v[idx] + v[rpu + i]);
          const adv = (uw * dX(w, r, i, uw) + vw * dY(w, pl, j, i, vw)) * idx1 + ww * zDeriv(w, idx, nh, k, NZ, ww, ord) * idz1;
          if (slow) {
            const Kw = 0.5 * (K[idx] + K[idx - nh]);
            let s = Kw * (lapH(w, r, pl, j, i) + (w[idx + nh] - 2 * ww + w[idx - nh]) * idz2) - rdk * ww;
            if (k6) s += k6 * (h6(w, r, pl, j, i) + hyperZ(w, idx, nh, k, NZ));
            sw[idx] = s;
          }
          tw[idx] = -adv + 0.5 * (b[idx] + b[idx - nh]) + bf[idx] + sw[idx];
        }
      }
    }
  }

  computeDt() {
    const p = this.p, dmin = Math.min(this.dx, this.dz);
    let dt = p.dtmax;
    if (this.maxU > 0) dt = Math.min(dt, p.cfl * this.dx / this.maxU);
    if (this.maxW > 0) dt = Math.min(dt, p.cfl * this.dz / this.maxW);
    if (this.maxK > 0) dt = Math.min(dt, 0.15 * dmin * dmin / this.maxK);
    if (p.n2 > 0) dt = Math.min(dt, 1 / Math.sqrt(p.n2));
    if (this.dtLimit > 0) dt = Math.min(dt, this.dtLimit);
    return Math.max(dt, 1e-4);
  }

  step() {
    const dt = this.computeDt(); this.dt = dt;
    const S = [this.u, this.v, this.w, this.b, this.tr], S1 = [this.u1, this.v1, this.w1, this.b1, this.tr1];
    const T = [this.tu, this.tv, this.tw, this.tb, this.tt];
    const upd = (dst, c) => { for (let f = 0; f < 5; f++) { const a = S[f], d = dst[f], t = T[f]; for (let q = 0; q < a.length; q++) d[q] = a[q] + c * t[q]; } };
    this.tend(this.u, this.v, this.w, this.b, this.tr, dt, true); upd(S1, dt / 3); this.project(this.u1, this.v1, this.w1, dt / 3);
    this.tend(this.u1, this.v1, this.w1, this.b1, this.tr1, dt); upd(S1, dt / 2); this.project(this.u1, this.v1, this.w1, dt / 2);
    this.tend(this.u1, this.v1, this.w1, this.b1, this.tr1, dt); upd(S, dt); this.project(this.u, this.v, this.w, dt);
    this.t += dt; this.nstep++;
    if (!isFinite(this.maxU + this.maxW) || !isFinite(this.u[0] + this.w[this.nh + 1])) this.blown = true;
  }

  // vertical vorticity at cell centers (average of the four corner values)
  vorticity(out) {
    const N = this.NX, NY = this.NY, NZ = this.NZ, nh = this.nh, dx = this.dx, u = this.u, v = this.v;
    const m1 = this.Wr[2], p1 = this.Wr[4], jm1 = this.Wy[2], jp1 = this.Wy[4];
    const cz = new Float64Array(nh);
    for (let k = 0; k < NZ; k++) {
      const pl = k * nh;
      for (let j = 0; j < NY; j++) for (let i = 0; i < N; i++)
        cz[j * N + i] = (v[pl + j * N + i] - v[pl + j * N + m1[i]] - u[pl + j * N + i] + u[pl + jm1[j] * N + i]) / dx;
      for (let j = 0; j < NY; j++) for (let i = 0; i < N; i++)
        out[pl + j * N + i] = 0.25 * (cz[j * N + i] + cz[j * N + p1[i]] + cz[jp1[j] * N + i] + cz[jp1[j] * N + p1[i]]);
    }
    return out;
  }

  makeFrame() {
    this.centers(this.u, this.v, this.w);
    const n = this.n, nh = this.nh, NZ = this.NZ, NX = this.NX, NY = this.NY;
    const F = () => new Float32Array(n);
    const fr = { u: F(), v: F(), w: F(), spd: F(), zeta: F(), p: F(), th: F(), tr: F(), K: F() };
    const zeta = this.vorticity(new Float64Array(n));
    for (let k = 0; k < NZ; k++) for (let q = 0; q < nh; q++) {
      const idx = k * nh + q, uu = this.uc[idx], vv = this.vc[idx];
      fr.u[idx] = uu; fr.v[idx] = vv; fr.w[idx] = this.wc[idx]; fr.spd[idx] = Math.hypot(uu, vv);
      fr.zeta[idx] = zeta[idx]; fr.p[idx] = RHO * this.phi[idx] / 100;
      fr.th[idx] = (this.b[idx] + 0.5 * (this.bf[idx] + this.bf[idx + nh])) * TH0 / G;
      fr.tr[idx] = this.tr[idx]; fr.K[idx] = this.K[idx];
    }
    // pressure relative to the horizontal mean at each level
    for (let k = 0; k < NZ; k++) { let m = 0; for (let q = 0; q < nh; q++) m += fr.p[k * nh + q]; m /= nh; for (let q = 0; q < nh; q++) fr.p[k * nh + q] -= m; }
    const x = new Float32Array(NX), y = new Float32Array(NY), z = new Float32Array(NZ);
    for (let i = 0; i < NX; i++) x[i] = (i + 0.5) * this.dx;
    for (let j = 0; j < NY; j++) y[j] = (j + 0.5) * this.dx;
    for (let k = 0; k < NZ; k++) z[k] = this.zc[k];
    return { kind: 'xyz', t: this.t, nx: NX, ny: NY, nz: NZ, x, y, z, fields: fr };
  }

  diagnostics() {
    const fr = this.makeFrame(), F = fr.fields, nh = this.nh;
    let smax = 0, sfc = 0, zv = -Infinity, zs = -Infinity, wmax = -Infinity, wmin = Infinity, pmin = Infinity, ke = 0;
    for (let q = 0; q < this.n; q++) {
      const s = F.spd[q], z = F.zeta[q], w = F.w[q];
      if (s > smax) smax = s; if (z > zv) zv = z; if (w > wmax) wmax = w; if (w < wmin) wmin = w; if (F.p[q] < pmin) pmin = F.p[q];
      if (q < nh) { if (s > sfc) sfc = s; if (z > zs) zs = z; }
      ke += 0.5 * (s * s + w * w);
    }
    const c = vortexCenter(F.zeta.subarray(0, nh), this.NX, this.dx, this.NY);
    if (zs > 0.01) this.track.push([this.t, c.x, c.y]);   // only once there is a vortex to follow
    return { t: this.t, sfcmax: sfc, smax, zvsfc: zs, zvmax: zv, pmin, wmax, wmin, ke: ke / this.n, cx: c.x / 1000, cy: c.y / 1000 };
  }
}
Model3D.series = [
  { key: 'sfcmax', label: 'Max horizontal wind, lowest level', units: 'm/s' },
  { key: 'smax', label: 'Max horizontal wind, any height', units: 'm/s' },
  { key: 'zvsfc', label: 'Max vertical vorticity, lowest level', units: 's⁻¹' },
  { key: 'zvmax', label: 'Max vertical vorticity, any height', units: 's⁻¹' },
  { key: 'pmin', label: 'Min pressure perturbation', units: 'hPa' },
  { key: 'wmax', label: 'Max updraft', units: 'm/s' },
  { key: 'wmin', label: 'Max downdraft (min w)', units: 'm/s' },
  { key: 'ke', label: 'Mean kinetic energy', units: 'm²/s²' },
  { key: 'cx', label: 'Vortex center x (lowest level)', units: 'km' },
  { key: 'cy', label: 'Vortex center y (lowest level)', units: 'km' },
];
Model3D.fields = {
  zeta: { label: 'Vertical vorticity ζ', units: 's⁻¹', signed: true, nc: 'zvort', long: 'vertical vorticity', ncu: 's-1' },
  w: { label: 'Vertical velocity w', units: 'm/s', signed: true, nc: 'winterp', long: 'vertical velocity (cell center)', ncu: 'm s-1' },
  spd: { label: 'Horizontal wind speed', units: 'm/s', signed: false, nc: 'wspd', long: 'horizontal wind speed', ncu: 'm s-1' },
  u: { label: 'x-wind u', units: 'm/s', signed: true, nc: 'uinterp', long: 'x-component of velocity (cell center)', ncu: 'm s-1' },
  v: { label: 'y-wind v', units: 'm/s', signed: true, nc: 'vinterp', long: 'y-component of velocity (cell center)', ncu: 'm s-1' },
  p: { label: 'Pressure perturbation p′', units: 'hPa', signed: true, nc: 'prspert', long: 'pressure perturbation from the horizontal mean', ncu: 'hPa' },
  th: { label: 'Potential temp. perturbation θ′', units: 'K', signed: true, nc: 'thpert', long: 'potential temperature perturbation (incl. forcing)', ncu: 'K' },
  tr: { label: 'Passive tracer', units: '–', signed: false, nc: 'tracer', long: 'passive tracer (initially near-surface layer)', ncu: '1' },
  K: { label: 'Eddy viscosity K', units: 'm²/s', signed: false, nc: 'kmh', long: 'eddy viscosity', ncu: 'm2 s-1' },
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

return { AxiModel, Model3D, ncWrite, vortexCenter, G, TH0, RHO };
})();
if (typeof module !== 'undefined') module.exports = Core;
