// ============================================================================
// Batched real 2D FFTs over horizontal levels. Real data: nz levels of ny*nx
// values (x fastest). Spectrum: nz levels of ny*(nx/2+1) complex values (the
// other half of a real signal's spectrum is redundant). Unnormalized both ways.
// GPU: cuFFT R2C / C2R.  CPU: radix-2 or Bluestein FFT (any size), one OpenMP
// thread per level.
// ============================================================================
#pragma once
#include "backend.h"
#include <complex>
#if VL_GPU
#include <cufft.h>
#endif

class FFT2Batch {
public:
  int nx = 0, ny = 0, nz = 0;
  long nq() const { return (long)ny * (nx / 2 + 1); }   // complex values per level
#if VL_GPU
  cufftHandle fwd = 0, inv = 0;
#ifdef VL_DOUBLE
  static constexpr cufftType kF = CUFFT_D2Z, kI = CUFFT_Z2D;
#else
  static constexpr cufftType kF = CUFFT_R2C, kI = CUFFT_C2R;
#endif
  // GPU work memory cuFFT will need for both plans (bytes)
  static double workBytes(int NX, int NY, int NZ) {
    int n[2] = { NY, NX }; size_t a = 0, b = 0; const int nq = NY * (NX / 2 + 1);
    if (cufftEstimateMany(2, n, nullptr, 1, NX * NY, nullptr, 1, nq, kF, NZ, &a) != CUFFT_SUCCESS) a = 0;
    if (cufftEstimateMany(2, n, nullptr, 1, nq, nullptr, 1, NX * NY, kI, NZ, &b) != CUFFT_SUCCESS) b = 0;
    return (double)(a + b);
  }
  void init(int NX, int NY, int NZ) {
    nx = NX; ny = NY; nz = NZ;
    int n[2] = { NY, NX }; const int nq_ = (int)nq();
    if (cufftPlanMany(&fwd, 2, n, nullptr, 1, NX * NY, nullptr, 1, nq_, kF, NZ) != CUFFT_SUCCESS ||
        cufftPlanMany(&inv, 2, n, nullptr, 1, nq_, nullptr, 1, NX * NY, kI, NZ) != CUFFT_SUCCESS) {
      fprintf(stderr, "\ncuFFT could not create a plan for %d x %d x %d (out of GPU memory?)\n", NX, NY, NZ); exit(1);
    }
  }
  static void check(cufftResult r) { if (r != CUFFT_SUCCESS) { fprintf(stderr, "\ncuFFT execution failed (code %d)\n", (int)r); exit(1); } }
#ifdef VL_DOUBLE
  void forward(real* in, cplx* out) { check(cufftExecD2Z(fwd, in, (cufftDoubleComplex*)out)); }
  void inverse(cplx* in, real* out) { check(cufftExecZ2D(inv, (cufftDoubleComplex*)in, out)); }
#else
  void forward(real* in, cplx* out) { check(cufftExecR2C(fwd, in, (cufftComplex*)out)); }
  void inverse(cplx* in, real* out) { check(cufftExecC2R(inv, (cufftComplex*)in, out)); }
#endif
  ~FFT2Batch() { if (fwd) cufftDestroy(fwd); if (inv) cufftDestroy(inv); }
#else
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
#endif
};
