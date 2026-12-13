// ============================================================================
// Batched 2D FFTs over horizontal levels: data is nz levels of ny*nx complex
// values (x fastest). Unnormalized in both directions (the caller scales).
// GPU: cuFFT.  CPU: radix-2 FFT, one OpenMP thread per level.
// ============================================================================
#pragma once
#include "backend.h"
#if VL_GPU
#include <cufft.h>
#endif

class FFT2Batch {
public:
  int nx = 0, ny = 0, nz = 0;
#if VL_GPU
  cufftHandle plan = 0;
  void init(int NX, int NY, int NZ) {
    nx = NX; ny = NY; nz = NZ;
    int n[2] = { NY, NX };
#ifdef VL_DOUBLE
    const cufftType t = CUFFT_Z2Z;
#else
    const cufftType t = CUFFT_C2C;
#endif
    if (cufftPlanMany(&plan, 2, n, nullptr, 1, NX * NY, nullptr, 1, NX * NY, t, NZ) != CUFFT_SUCCESS) {
      fprintf(stderr, "\ncuFFT could not create a plan for %d x %d x %d (out of GPU memory?)\n", NX, NY, NZ); exit(1);
    }
  }
  void exec(cplx* d, bool inverse) {
    const int dir = inverse ? CUFFT_INVERSE : CUFFT_FORWARD;
#ifdef VL_DOUBLE
    cufftResult r = cufftExecZ2Z(plan, (cufftDoubleComplex*)d, (cufftDoubleComplex*)d, dir);
#else
    cufftResult r = cufftExecC2C(plan, (cufftComplex*)d, (cufftComplex*)d, dir);
#endif
    if (r != CUFFT_SUCCESS) { fprintf(stderr, "\ncuFFT execution failed (code %d)\n", (int)r); exit(1); }
  }
  ~FFT2Batch() { if (plan) cufftDestroy(plan); }
#else
  struct Plan1 {
    int n = 0; std::vector<int> rev; std::vector<double> c, s;
    void init(int N) {
      n = N; rev.assign(N, 0); int bits = 0; while ((1 << bits) < N) bits++;
      for (int i = 0; i < N; i++) { int r = 0; for (int b = 0; b < bits; b++) r |= ((i >> b) & 1) << (bits - 1 - b); rev[i] = r; }
      c.resize(N / 2); s.resize(N / 2);
      for (int i = 0; i < N / 2; i++) { c[i] = cos(2 * VL_PI * i / N); s[i] = sin(2 * VL_PI * i / N); }
    }
    // in-place transform of n values spaced `stride` apart
    void run(cplx* a, long stride, bool inverse) const {
      for (int i = 0; i < n; i++) { int j = rev[i]; if (j > i) { cplx t = a[i * stride]; a[i * stride] = a[j * stride]; a[j * stride] = t; } }
      const double sg = inverse ? 1.0 : -1.0;
      for (int size = 2; size <= n; size <<= 1) {
        const int half = size >> 1, step = n / size;
        for (int i = 0; i < n; i += size)
          for (int j = 0, k = 0; j < half; j++, k += step) {
            const double wr = c[k], wi = sg * s[k];
            cplx& A = a[(i + j) * stride]; cplx& B = a[(i + j + half) * stride];
            const double tr = B.re * wr - B.im * wi, ti = B.re * wi + B.im * wr;
            B.re = (real)(A.re - tr); B.im = (real)(A.im - ti); A.re = (real)(A.re + tr); A.im = (real)(A.im + ti);
          }
      }
    }
  } px, py;
  void init(int NX, int NY, int NZ) { nx = NX; ny = NY; nz = NZ; px.init(NX); py.init(NY); }
  void exec(cplx* d, bool inverse) {
    const long nh = (long)nx * ny;
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
      cplx* lev = d + k * nh;
      for (int j = 0; j < ny; j++) px.run(lev + (long)j * nx, 1, inverse);
      for (int i = 0; i < nx; i++) py.run(lev + i, nx, inverse);
    }
  }
#endif
};
