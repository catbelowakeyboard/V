// ============================================================================
// Backend: the same kernels run on an NVIDIA GPU (built with nvcc) or on all
// CPU cores with OpenMP (built with a normal C++ compiler).
//
//   pfor(n, LAMBDA(long i) { ... })        parallel loop over i = 0 .. n-1
//   reduce(n, RMAX, LAMBDA(long i) { return ...; })   max / min / sum -> host
//   level_sum(nz, nh, LAMBDA(int k, long q) { ... }, out)  per-level sums
//
// Lambdas must capture plain values and raw pointers only (never `this`).
// ============================================================================
#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <vector>

#ifdef VL_DOUBLE
typedef double real;
#else
typedef float real;   // single precision by default, like CM1
#endif
#define R(x) ((real)(x))
const double VL_PI = 3.14159265358979323846;

struct cplx { real re, im; };

#ifdef __CUDACC__
// ---------------------------------------------------------------- CUDA ----
#define VL_GPU 1
#define HD __host__ __device__
#define LAMBDA [=] __host__ __device__
#include <cuda_runtime.h>
#define CUDA_CHECK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
  fprintf(stderr, "\nCUDA error: %s (%s:%d)\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(1); } } while (0)

template <class F> __global__ void k_pfor(long n, F f) {
  for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < n; i += (long)blockDim.x * gridDim.x) f(i);
}
template <class F> void pfor(long n, F f) {
  if (n <= 0) return;
  const int B = 256; long g = (n + B - 1) / B; if (g > 262144) g = 262144;
  k_pfor<<<(unsigned)g, B>>>(n, f);
  CUDA_CHECK(cudaGetLastError());
}
#else
// -------------------------------------------------------------- OpenMP ----
#define VL_GPU 0
#define HD
#define LAMBDA [=]
#ifdef _OPENMP
#include <omp.h>
#endif
template <class F> void pfor(long n, F f) {
  #pragma omp parallel for schedule(static)
  for (long i = 0; i < n; i++) f(i);
}
#endif

// ---------------------------------------------------------- reductions ----
enum { RMAX = 0, RMIN = 1, RSUM = 2 };
HD inline double red_init(int op) { return op == RMAX ? -1e300 : op == RMIN ? 1e300 : 0.0; }
HD inline double red_apply(int op, double a, double b) { return op == RMAX ? (a > b ? a : b) : op == RMIN ? (a < b ? a : b) : a + b; }

#if VL_GPU
template <class F> __global__ void k_reduce(long n, int op, F f, double* out) {
  __shared__ double sh[256];
  double acc = red_init(op);
  for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < n; i += (long)blockDim.x * gridDim.x) acc = red_apply(op, acc, (double)f(i));
  sh[threadIdx.x] = acc; __syncthreads();
  for (int s = blockDim.x / 2; s > 0; s >>= 1) { if (threadIdx.x < s) sh[threadIdx.x] = red_apply(op, sh[threadIdx.x], sh[threadIdx.x + s]); __syncthreads(); }
  if (threadIdx.x == 0) out[blockIdx.x] = sh[0];
}
inline double* reduce_buffer() { static double* b = nullptr; if (!b) CUDA_CHECK(cudaMalloc(&b, 1024 * sizeof(double))); return b; }
template <class F> double reduce(long n, int op, F f) {
  const int B = 256; long g = (n + B - 1) / B; if (g > 1024) g = 1024; if (g < 1) g = 1;
  double* buf = reduce_buffer();
  k_reduce<<<(unsigned)g, B>>>(n, op, f, buf);
  CUDA_CHECK(cudaGetLastError());
  double h[1024]; CUDA_CHECK(cudaMemcpy(h, buf, g * sizeof(double), cudaMemcpyDeviceToHost));
  double r = red_init(op); for (long i = 0; i < g; i++) r = red_apply(op, r, h[i]);
  return r;
}
// one block per level k: out[k] = sum over q < nh of f(k, q)   (out is device memory)
template <class F> __global__ void k_levsum(long nh, F f, double* out) {
  __shared__ double sh[256];
  const int k = blockIdx.x; double acc = 0;
  for (long q = threadIdx.x; q < nh; q += blockDim.x) acc += (double)f(k, q);
  sh[threadIdx.x] = acc; __syncthreads();
  for (int s = blockDim.x / 2; s > 0; s >>= 1) { if (threadIdx.x < s) sh[threadIdx.x] += sh[threadIdx.x + s]; __syncthreads(); }
  if (threadIdx.x == 0) out[k] = sh[0];
}
template <class F> void level_sum(int nz, long nh, F f, double* out) {
  k_levsum<<<nz, 256>>>(nh, f, out);
  CUDA_CHECK(cudaGetLastError());
}
#else
template <class F> double reduce(long n, int op, F f) {
  double r = red_init(op);
  #pragma omp parallel
  {
    double acc = red_init(op);
    #pragma omp for schedule(static) nowait
    for (long i = 0; i < n; i++) acc = red_apply(op, acc, (double)f(i));
    #pragma omp critical
    r = red_apply(op, r, acc);
  }
  return r;
}
template <class F> void level_sum(int nz, long nh, F f, double* out) {
  #pragma omp parallel for schedule(static)
  for (int k = 0; k < nz; k++) { double acc = 0; for (long q = 0; q < nh; q++) acc += (double)f(k, q); out[k] = acc; }
}
#endif

// ------------------------------------------------------------- memory ----
template <class T> T* dalloc(size_t n) {
  T* p = nullptr;
#if VL_GPU
  CUDA_CHECK(cudaMalloc(&p, n * sizeof(T)));
  CUDA_CHECK(cudaMemset(p, 0, n * sizeof(T)));
#else
  p = (T*)calloc(n, sizeof(T));
  if (!p) { fprintf(stderr, "\nOut of memory (%.0f MB requested)\n", n * sizeof(T) / 1e6); exit(1); }
#endif
  return p;
}
template <class T> void dfree(T*& p) {
  if (!p) return;
#if VL_GPU
  cudaFree(p);
#else
  free(p);
#endif
  p = nullptr;
}
template <class T> void to_dev(T* d, const T* h, size_t n) {
#if VL_GPU
  CUDA_CHECK(cudaMemcpy(d, h, n * sizeof(T), cudaMemcpyHostToDevice));
#else
  memcpy(d, h, n * sizeof(T));
#endif
}
template <class T> void to_host(T* h, const T* d, size_t n) {
#if VL_GPU
  CUDA_CHECK(cudaMemcpy(h, d, n * sizeof(T), cudaMemcpyDeviceToHost));
#else
  memcpy(h, d, n * sizeof(T));
#endif
}
inline void dsync() {
#if VL_GPU
  CUDA_CHECK(cudaDeviceSynchronize());
#endif
}
