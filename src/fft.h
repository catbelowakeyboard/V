// ============================================================================
// Batched real 2D FFTs over horizontal levels. Real data: nz levels of ny*nx
// values (x fastest). Spectrum: nz levels of ny*(nx/2+1) complex values (the
// other half of a real signal's spectrum is redundant). Unnormalized both ways.
// GPU: cuFFT R2C / C2R.  CPU (also --cpu): radix-2 or Bluestein FFT (any size), one OpenMP
// thread per level.
// ============================================================================
#pragma once
#include "backend.h"
#include <complex>
#if VL_GPU
#include <cufft.h>
#endif

// CPU: every build has it (the CUDA build uses it when started with --cpu)
class FFT2Host {
public:
  int nx = 0, ny = 0, nz = 0;
  long nq() const { return (long)ny * (nx / 2 + 1); }   // complex values per level
  // 1D transform of any length n: radix-2 when n is a power of 2, otherwise Bluestein's
  // algorithm (the DFT written as a convolution, done with radix-2 FFTs of length m >= 2n-1)
  struct Plan1 {
    typedef std::complex<double> C;
    int n = 0, m = 0;
    std::vector<int> rev; std::vector<C> tw;   // radix-2 tables for length m
    std::vector<C> chirp, kern;                // Bluestein: exp(-i pi k^2 / n), and the FFT of its padded conjugate
    void init(int N) {
      n = N; m = 1; while (m < N) m <<= 1;
      if (m != N) { m = 1; while (m < 2 * N - 1) m <<= 1; }
      int bits = 0; while ((1 << bits) < m) bits++;
      rev.assign(m, 0);
      for (int i = 0; i < m; i++) { int r = 0; for (int b = 0; b < bits; b++) r |= ((i >> b) & 1) << (bits - 1 - b); rev[i] = r; }
      tw.resize(m / 2); for (int i = 0; i < m / 2; i++) tw[i] = std::polar(1.0, -2 * VL_PI * i / m);
      if (m == n) return;
      chirp.resize(n);
      for (int k = 0; k < n; k++) chirp[k] = std::polar(1.0, -VL_PI * (double)((long long)k * k % (2LL * n)) / n);
      kern.assign(m, C(0, 0)); kern[0] = std::conj(chirp[0]);
      for (int k = 1; k < n; k++) kern[k] = kern[m - k] = std::conj(chirp[k]);
      radix2(kern.data(), false);
    }
    void radix2(C* a, bool inverse) const {   // unnormalized, in place, length m
      for (int i = 0; i < m; i++) { const int j = rev[i]; if (j > i) std::swap(a[i], a[j]); }
      for (int size = 2; size <= m; size <<= 1) {
        const int half = size >> 1, step = m / size;
        for (int i = 0; i < m; i += size)
          for (int j = 0; j < half; j++) {
            const C w = inverse ? std::conj(tw[j * step]) : tw[j * step];
            const C u = a[i + j], v = a[i + j + half] * w;
            a[i + j] = u + v; a[i + j + half] = u - v;
          }
      }
    }
    // in-place, unnormalized transform of n values spaced `stride` apart
    void run(cplx* a, long stride, bool inverse) const {
      thread_local std::vector<C> buf; buf.assign(m, C(0, 0));
      // the inverse is the conjugate of the forward transform of the conjugate
      const double sg = inverse ? -1.0 : 1.0;
      for (int k = 0; k < n; k++) buf[k] = C(a[k * stride].re, sg * a[k * stride].im);
      if (m == n) radix2(buf.data(), false);
      else {
        for (int k = 0; k < n; k++) buf[k] *= chirp[k];
        radix2(buf.data(), false);
        for (int k = 0; k < m; k++) buf[k] *= kern[k];
        radix2(buf.data(), true);
        for (int k = 0; k < n; k++) buf[k] *= chirp[k] / (double)m;
      }
      for (int k = 0; k < n; k++) { a[k * stride].re = (real)buf[k].real(); a[k * stride].im = (real)(sg * buf[k].imag()); }
    }
  } px, py;
  static double workBytes(int, int, int) { return 0; }
  void init(int NX, int NY, int NZ) { nx = NX; ny = NY; nz = NZ; px.init(NX); py.init(NY); }
  void fft2(cplx* lev, bool inverse) const {
    for (int j = 0; j < ny; j++) px.run(lev + (long)j * nx, 1, inverse);
    for (int i = 0; i < nx; i++) py.run(lev + i, nx, inverse);
  }
  void forward(real* in, cplx* out) {
    const long nh = (long)nx * ny, q = nq(); const int h = nx / 2 + 1;
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
      thread_local std::vector<cplx> lev; lev.resize(nh);
      for (long m = 0; m < nh; m++) { lev[m].re = in[k * nh + m]; lev[m].im = 0; }
      fft2(lev.data(), false);
      for (int j = 0; j < ny; j++) for (int i = 0; i < h; i++) out[k * q + (long)j * h + i] = lev[(long)j * nx + i];
    }
  }
  void inverse(cplx* in, real* out) {
    const long nh = (long)nx * ny, q = nq(); const int h = nx / 2 + 1;
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
      thread_local std::vector<cplx> lev; lev.resize(nh);
      for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
        if (i < h) lev[(long)j * nx + i] = in[k * q + (long)j * h + i];
        else { const cplx c = in[k * q + (long)((ny - j) % ny) * h + (nx - i)]; lev[(long)j * nx + i] = { c.re, -c.im }; }   // Hermitian half
      }
      fft2(lev.data(), true);
      for (long m = 0; m < nh; m++) out[k * nh + m] = lev[m].re;
    }
  }
};

#if VL_GPU
class FFT2Batch {
public:
  int nx = 0, ny = 0, nz = 0;
  long nq() const { return (long)ny * (nx / 2 + 1); }   // complex values per level
  FFT2Host host;   // --cpu
  cufftHandle fwd = 0, inv = 0;
#ifdef VL_DOUBLE
  static constexpr cufftType kF = CUFFT_D2Z, kI = CUFFT_Z2D;
#else
  static constexpr cufftType kF = CUFFT_R2C, kI = CUFFT_C2R;
#endif
  // GPU work memory cuFFT will need for both plans (bytes)
  static double workBytes(int NX, int NY, int NZ) {
    if (!onGPU()) return 0;
    int n[2] = { NY, NX }; size_t a = 0, b = 0; const int nq = NY * (NX / 2 + 1);
    if (cufftEstimateMany(2, n, nullptr, 1, NX * NY, nullptr, 1, nq, kF, NZ, &a) != CUFFT_SUCCESS) a = 0;
    if (cufftEstimateMany(2, n, nullptr, 1, nq, nullptr, 1, NX * NY, kI, NZ, &b) != CUFFT_SUCCESS) b = 0;
    return (double)(a + b);
  }
  void init(int NX, int NY, int NZ) {
    nx = NX; ny = NY; nz = NZ;
    if (!onGPU()) { host.init(NX, NY, NZ); return; }
    int n[2] = { NY, NX }; const int nq_ = (int)nq();
    if (cufftPlanMany(&fwd, 2, n, nullptr, 1, NX * NY, nullptr, 1, nq_, kF, NZ) != CUFFT_SUCCESS ||
        cufftPlanMany(&inv, 2, n, nullptr, 1, nq_, nullptr, 1, NX * NY, kI, NZ) != CUFFT_SUCCESS) {
      fprintf(stderr, "\ncuFFT could not create a plan for %d x %d x %d (out of GPU memory?)\n", NX, NY, NZ); exit(1);
    }
  }
  static void check(cufftResult r) { if (r != CUFFT_SUCCESS) { fprintf(stderr, "\ncuFFT execution failed (code %d)\n", (int)r); exit(1); } }
#ifdef VL_DOUBLE
  void forward(real* in, cplx* out) { if (!onGPU()) { host.forward(in, out); return; } check(cufftExecD2Z(fwd, in, (cufftDoubleComplex*)out)); }
  void inverse(cplx* in, real* out) { if (!onGPU()) { host.inverse(in, out); return; } check(cufftExecZ2D(inv, (cufftDoubleComplex*)in, out)); }
#else
  void forward(real* in, cplx* out) { if (!onGPU()) { host.forward(in, out); return; } check(cufftExecR2C(fwd, in, (cufftComplex*)out)); }
  void inverse(cplx* in, real* out) { if (!onGPU()) { host.inverse(in, out); return; } check(cufftExecC2R(inv, (cufftComplex*)in, out)); }
#endif
  ~FFT2Batch() { if (fwd) cufftDestroy(fwd); if (inv) cufftDestroy(inv); }
};
#else
typedef FFT2Host FFT2Batch;
#endif

// ============================================================================
// Batched 2D cosine transforms over horizontal levels, for the pressure solve with open sides (no flow
// through the sides' faces): X[kx, ky] = sum a[i, j] cos(pi kx (2i + 1) / 2nx) cos(pi ky (2j + 1) / 2ny).
// Done with one real 2D FFT of the same size (Makhoul's reordering in both directions: the even samples,
// then the odd ones backward; then a twiddle that combines the modes ky and -ky), so it costs about what
// the periodic FFT costs. inverse(forward(a)) = nx * ny * a. Coefficients: nz levels of ny rows of nx (kx
// fastest). Work buffers are passed in: r (nx ny nz reals) and c (ny (nx/2 + 1) nz complex values).
// ============================================================================
class DCT2Batch {
public:
  int nx = 0, ny = 0, nz = 0; real* r = nullptr; cplx* c = nullptr; real *twx = nullptr, *twy = nullptr;   // twiddles: cos, sin of pi k / 2n
  FFT2Batch f2;
  void init(int NX, int NY, int NZ, real* rbuf, cplx* cbuf) {
    nx = NX; ny = NY; nz = NZ; r = rbuf; c = cbuf;
    std::vector<real> tx(2 * nx), ty(2 * ny);
    for (int k = 0; k < nx; k++) { tx[2 * k] = (real)cos(VL_PI * k / (2.0 * nx)); tx[2 * k + 1] = (real)sin(VL_PI * k / (2.0 * nx)); }
    for (int k = 0; k < ny; k++) { ty[2 * k] = (real)cos(VL_PI * k / (2.0 * ny)); ty[2 * k + 1] = (real)sin(VL_PI * k / (2.0 * ny)); }
    twx = dalloc<real>(2 * nx); twy = dalloc<real>(2 * ny); to_dev(twx, tx.data(), 2 * nx); to_dev(twy, ty.data(), 2 * ny);
    f2.init(nx, ny, nz);
  }
  void release() { dfree(twx); dfree(twy); }
  // in: the model's layout (row stride rs, level stride ls); out: the coefficients (may be in's memory)
  void forward(const real* in, long rs, long ls, real* out) {
    const int NX_ = nx, NY_ = ny, hx = (nx + 1) / 2, hy = (ny + 1) / 2, cx = nx / 2 + 1; const long nq = (long)ny * cx;
    real* RB = r; const cplx* C = c; const real *TX = twx, *TY = twy;
    pfor((long)nx * ny * nz, LAMBDA(long q) {   // reordered: v[p] = a[2p] (p < half), a[2 (n - 1 - p) + 1] (the rest)
      const int p = (int)(q % NX_); const long b = q / NX_; const int pj = (int)(b % NY_), k = (int)(b / NY_);
      const int i = p < hx ? 2 * p : 2 * (NX_ - 1 - p) + 1, j = pj < hy ? 2 * pj : 2 * (NY_ - 1 - pj) + 1;
      RB[q] = in[k * ls + j * rs + i];
    });
    f2.forward(r, c);
    pfor((long)nx * ny * nz, LAMBDA(long q) {   // X = Re(wx (wy V(ky, kx) + conj(wy) V(-ky, kx))) / 2, w = e^(-i pi k / 2n)
      const int kx = (int)(q % NX_); const long b = q / NX_; const int ky = (int)(b % NY_), k = (int)(b / NY_);
      const int my = ky ? NY_ - ky : 0; const long L = k * nq;
      cplx a1, a2;   // V(ky, kx), V(-ky, kx) from the half spectrum
      if (kx < cx) { a1 = C[L + (long)ky * cx + kx]; a2 = C[L + (long)my * cx + kx]; }
      else { const cplx t1 = C[L + (long)my * cx + NX_ - kx], t2 = C[L + (long)ky * cx + NX_ - kx]; a1.re = t1.re; a1.im = -t1.im; a2.re = t2.re; a2.im = -t2.im; }
      const real cy_ = TY[2 * ky], sy_ = TY[2 * ky + 1], cx_ = TX[2 * kx], sx_ = TX[2 * kx + 1];
      const real zr = cy_ * (a1.re + a2.re) + sy_ * (a1.im - a2.im), zi = cy_ * (a1.im + a2.im) - sy_ * (a1.re - a2.re);   // wy a1 + conj(wy) a2
      out[q] = R(0.5) * (cx_ * zr + sx_ * zi);
    });
  }
  // coef: coefficients (compact); out: the model's layout (may be coef's memory)
  void inverse(const real* coef, real* out, long rs, long ls) {
    const int NX_ = nx, NY_ = ny, cx = nx / 2 + 1; const long nq = (long)ny * cx, nl = (long)nx * ny;
    const real* RB = r; cplx* C = c; const real *TX = twx, *TY = twy;
    pfor(nq * nz, LAMBDA(long q) {   // V = e^(i pi kx / 2nx) e^(i pi ky / 2ny) (A - i B); X at index n counts as 0
      const int kx = (int)(q % cx); const long b = q / cx; const int ky = (int)(b % NY_), k = (int)(b / NY_);
      const real* X = coef + k * nl;
      auto at = [&](int y, int x) -> real { return (y >= NY_ || x >= NX_) ? R(0) : X[(long)y * NX_ + x]; };
      const int ny2 = NY_ - ky, nx2 = NX_ - kx;
      const real A = at(ky, kx) - at(ny2, nx2), B = at(ny2, kx) + at(ky, nx2);
      const real cs = TX[2 * kx] * TY[2 * ky] - TX[2 * kx + 1] * TY[2 * ky + 1], sn = TX[2 * kx] * TY[2 * ky + 1] + TX[2 * kx + 1] * TY[2 * ky];
      C[q].re = cs * A + sn * B; C[q].im = sn * A - cs * B;
    });
    f2.inverse(c, r);
    pfor((long)nx * ny * nz, LAMBDA(long q) {   // undo the reordering
      const int i = (int)(q % NX_); const long b = q / NX_; const int j = (int)(b % NY_), k = (int)(b / NY_);
      const int pi_ = i % 2 == 0 ? i / 2 : NX_ - 1 - (i - 1) / 2, pj = j % 2 == 0 ? j / 2 : NY_ - 1 - (j - 1) / 2;
      out[k * ls + j * rs + i] = RB[((long)k * NY_ + pj) * NX_ + pi_];
    });
  }
};
