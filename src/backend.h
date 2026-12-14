// ============================================================================
// Backend: the same kernels run on an NVIDIA GPU (built with nvcc) or on all
// CPU cores with OpenMP (built with a normal C++ compiler).
//
//   pfor(n, LAMBDA(long i) { ... })        parallel loop over i = 0 .. n-1
//   pfor3(nx, ny, nz, LAMBDA(int i, int j, int k, long idx) { ... })
//                                          3D loop, idx = (k*ny + j)*nx + i (no index division)
//   reduce(n, RMAX, LAMBDA(long i) { return ...; })   max / min / sum -> host, in the
//                                          lambda's return type (float max, double sum)
//   level_sum(nz, nh, LAMBDA(int k, long q) { ... }, out)  per-level sums (float, device)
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
// pfor for a big kernel (the movie's surface pass: trees, buildings, ground): at most 64 registers per
// thread (__launch_bounds__(256, 4)), so 4x more threads run at once; spilling a little is much faster
// than leaving most of the GPU idle (it ran at 255 registers, 1.7x slower)
template <class F> __global__ void __launch_bounds__(256, 4) k_pfor_big(long n, F f) {
  for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < n; i += (long)blockDim.x * gridDim.x) f(i);
}
template <class F> void pfor_big(long n, F f) {
  if (n <= 0) return;
  const int B = 256; long g = (n + B - 1) / B; if (g > 262144) g = 262144;
  k_pfor_big<<<(unsigned)g, B>>>(n, f);
  CUDA_CHECK(cudaGetLastError());
}
template <class F> __global__ void k_pfor3(int nx, int ny, int nz, F f) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= nx || j >= ny) return;
  for (int k = blockIdx.z; k < nz; k += gridDim.z) f(i, j, k, ((long)k * ny + j) * nx + i);
}
template <class F> void pfor3(int nx, int ny, int nz, F f) {
  if (nx <= 0 || ny <= 0 || nz <= 0) return;
  const dim3 B(32, 8), G((unsigned)(nx + 31) / 32, (unsigned)(ny + 7) / 8, (unsigned)(nz < 65535 ? nz : 65535));
  k_pfor3<<<G, B>>>(nx, ny, nz, f);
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
template <class F> void pfor_big(long n, F f) {
  #pragma omp parallel for schedule(dynamic, 256)
  for (long i = 0; i < n; i++) f(i);
}
template <class F> void pfor3(int nx, int ny, int nz, F f) {
  #pragma omp parallel for collapse(2) schedule(static)
  for (int k = 0; k < nz; k++)
    for (int j = 0; j < ny; j++) { const long r = ((long)k * ny + j) * nx; for (int i = 0; i < nx; i++) f(i, j, k, r + i); }
}
#endif

// ---------------------------------------------------------- reductions ----
enum { RMAX = 0, RMIN = 1, RSUM = 2 };
// reductions run in the lambda's return type: float for max / min (fast on GPUs), double for sums
template <class T> HD inline T red_init(int op) { return op == RMAX ? (T)-1e300 : op == RMIN ? (T)1e300 : (T)0; }   // +-inf for float
template <class T> HD inline T red_apply(int op, T a, T b) { return op == RMAX ? (a > b ? a : b) : op == RMIN ? (a < b ? a : b) : a + b; }

#if VL_GPU
template <class T, class F> __global__ void k_reduce(long n, int op, F f, T* out) {
  __shared__ T sh[256];
  T acc = red_init<T>(op);
  for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < n; i += (long)blockDim.x * gridDim.x) acc = red_apply<T>(op, acc, f(i));
  sh[threadIdx.x] = acc; __syncthreads();
  for (int s = blockDim.x / 2; s > 0; s >>= 1) { if (threadIdx.x < s) sh[threadIdx.x] = red_apply<T>(op, sh[threadIdx.x], sh[threadIdx.x + s]); __syncthreads(); }
  if (threadIdx.x == 0) out[blockIdx.x] = sh[0];
}
inline void* reduce_buffer() { static void* b = nullptr; if (!b) CUDA_CHECK(cudaMalloc(&b, 1024 * sizeof(double))); return b; }
template <class F> double reduce(long n, int op, F f) {
  typedef decltype(f(0L)) T;
  const int B = 256; long g = (n + B - 1) / B; if (g > 1024) g = 1024; if (g < 1) g = 1;
  T* buf = (T*)reduce_buffer();
  k_reduce<T><<<(unsigned)g, B>>>(n, op, f, buf);
  CUDA_CHECK(cudaGetLastError());
  T h[1024]; CUDA_CHECK(cudaMemcpy(h, buf, g * sizeof(T), cudaMemcpyDeviceToHost));
  T r = red_init<T>(op); for (long i = 0; i < g; i++) r = red_apply<T>(op, r, h[i]);
  return (double)r;
}
// one block per level k: out[k] = sum over q < nh of f(k, q)   (out is device memory)
template <class F> __global__ void k_levsum(long nh, F f, float* out) {
  __shared__ float sh[256];
  const int k = blockIdx.x; float acc = 0;
  for (long q = threadIdx.x; q < nh; q += blockDim.x) acc += (float)f(k, q);
  sh[threadIdx.x] = acc; __syncthreads();
  for (int s = blockDim.x / 2; s > 0; s >>= 1) { if (threadIdx.x < s) sh[threadIdx.x] += sh[threadIdx.x + s]; __syncthreads(); }
  if (threadIdx.x == 0) out[k] = sh[0];
}
template <class F> void level_sum(int nz, long nh, F f, float* out) {
  k_levsum<<<nz, 256>>>(nh, f, out);
  CUDA_CHECK(cudaGetLastError());
}
#else
template <class F> double reduce(long n, int op, F f) {
  typedef decltype(f(0L)) T;
  T r = red_init<T>(op);
  #pragma omp parallel
  {
    T acc = red_init<T>(op);
    #pragma omp for schedule(static) nowait
    for (long i = 0; i < n; i++) acc = red_apply<T>(op, acc, f(i));
    #pragma omp critical
    r = red_apply<T>(op, r, acc);
  }
  return (double)r;
}
template <class F> void level_sum(int nz, long nh, F f, float* out) {
  #pragma omp parallel for schedule(static)
  for (int k = 0; k < nz; k++) { double acc = 0; for (long q = 0; q < nh; q++) acc += (double)f(k, q); out[k] = (float)acc; }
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

// ------------------------------------------------------------- atomics ----
// atomic add on an unsigned counter inside a pfor body; returns the old value
#if defined(_MSC_VER) && !defined(__CUDA_ARCH__)
#include <intrin.h>
#endif
HD inline unsigned atomic_add_u(unsigned* p, unsigned v) {
#ifdef __CUDA_ARCH__
  return atomicAdd(p, v);
#elif defined(_MSC_VER)
  return (unsigned)_InterlockedExchangeAdd((volatile long*)p, (long)v);
#else
  return __atomic_fetch_add(p, v, __ATOMIC_RELAXED);
#endif
}

// fractional index of height z on a level set (centers or w levels) from a lookup table over [0, H]
HD inline float zIndex(const float* lut, float z, float H) {
  float q = z / H * 1024.f; q = q < 0 ? 0 : (q > 1024.f ? 1024.f : q);
  const int i = q >= 1024.f ? 1023 : (int)q; const float a = q - i;
  return lut[i] + a * (lut[i + 1] - lut[i]);
}

