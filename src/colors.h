// ============================================================================
// Color tables shared by the 3D and map movies (callable on the GPU and the CPU).
// ============================================================================
#pragma once
#include "backend.h"
#include <cmath>

// wind speed (m/s) -> RGBA (0..255); below the table nothing is drawn
HD inline void windColor(float v, float& r, float& g, float& b, float& a) {
  const float KT = 0.514444f;   // the table is in kt
  const float T[9][5] = { { 0, 139, 163, 185, 19 }, { 11.4f, 138, 166, 190, 36 }, { 20.1f, 128, 198, 249, 255 },
                          { 24.8f, 101, 123, 211, 255 }, { 40.3f, 217, 130, 207, 255 }, { 55.1f, 120, 5, 110, 255 },
                          { 70.6f, 216, 55, 71, 255 }, { 85.4f, 232, 213, 121, 255 }, { 100, 186, 137, 90, 255 } };
  const float k = v / KT;
  if (!(k >= 0)) { r = g = b = a = 0; return; }
  if (k >= T[8][0]) { r = T[8][1]; g = T[8][2]; b = T[8][3]; a = T[8][4]; return; }
  int s = 0; while (k >= T[s + 1][0]) s++;
  const float t = (k - T[s][0]) / (T[s + 1][0] - T[s][0]);
  r = T[s][1] + t * (T[s + 1][1] - T[s][1]); g = T[s][2] + t * (T[s + 1][2] - T[s][2]);
  b = T[s][3] + t * (T[s + 1][3] - T[s][3]); a = T[s][4] + t * (T[s + 1][4] - T[s][4]);
}

// vertical vorticity -> RGBA: red where cyclonic (z * zsign > 0), blue where anticyclonic,
// clear near zero, full color at |z| = zmax
HD inline void vortColor(float z, float zmax, float zsign, float& r, float& g, float& b, float& a) {
  float s = fminf(fabsf(z) / zmax, 1.f);
  a = fminf(fmaxf((s - 0.06f) / 0.14f, 0.f), 1.f) * 255.f;   // clear below 6% of zmax
  s = powf(s, 0.7f);
  const bool cyc = z * zsign > 0;
  const float lo[3] = { cyc ? 110.f : 20.f, cyc ? 20.f : 40.f, cyc ? 20.f : 115.f };
  const float mid[3] = { cyc ? 222.f : 45.f, cyc ? 45.f : 105.f, cyc ? 40.f : 228.f };
  const float hi[3] = { cyc ? 255.f : 195.f, cyc ? 218.f : 228.f, cyc ? 192.f : 255.f };
  float c[3];
  for (int q = 0; q < 3; q++) c[q] = s < 0.5f ? lo[q] + (mid[q] - lo[q]) * s * 2 : mid[q] + (hi[q] - mid[q]) * (s - 0.5f) * 2;
  r = c[0]; g = c[1]; b = c[2];
}

