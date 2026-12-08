// Inputs of the exterior benchmark shared by the C++ drivers: the surface
// (lines m n rc zs), the interior filaments (lines x y z I, MAKEGRID
// convention), the off-surface targets (lines x y z d/a), the exact
// Biot-Savart field of the filaments and the peak resident memory.
#pragma once

#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace ext {

struct Mode {
  int m, n;
  double rc, zs;
};

inline std::vector<Mode> ReadSurface(const char* path) {
  std::vector<Mode> modes;
  FILE* f = std::fopen(path, "r");
  if (!f) return modes;
  Mode c;
  while (std::fscanf(f, "%d %d %lf %lf", &c.m, &c.n, &c.rc, &c.zs) == 4) modes.push_back(c);
  std::fclose(f);
  return modes;
}

// point x and outward unit normal of the surface at (theta, phi)
inline void Point(const std::vector<Mode>& modes, int nfp, double th, double ph, double x[3],
                  double nrm[3]) {
  double r = 0, z = 0, rt = 0, rp = 0, zt = 0, zp = 0;
  for (const Mode& c : modes) {
    const double a = c.m * th - c.n * nfp * ph;
    r += c.rc * std::cos(a);
    z += c.zs * std::sin(a);
    rt -= c.m * c.rc * std::sin(a);
    zt += c.m * c.zs * std::cos(a);
    rp += c.n * nfp * c.rc * std::sin(a);
    zp -= c.n * nfp * c.zs * std::cos(a);
  }
  const double cp = std::cos(ph), sp = std::sin(ph);
  x[0] = r * cp;
  x[1] = r * sp;
  x[2] = z;
  const double xt[3] = {rt * cp, rt * sp, zt};
  const double xp[3] = {rp * cp - r * sp, rp * sp + r * cp, zp};
  nrm[0] = xt[1] * xp[2] - xt[2] * xp[1];
  nrm[1] = xt[2] * xp[0] - xt[0] * xp[2];
  nrm[2] = xt[0] * xp[1] - xt[1] * xp[0];
  const double nn = std::sqrt(nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]);
  for (int i = 0; i < 3; ++i) nrm[i] /= nn;
}

// midpoint of the theta = 0 and theta = pi points in the plane phi
inline void Axis(const std::vector<Mode>& modes, int nfp, double ph, double& r, double& z) {
  double r0 = 0, z0 = 0, r1 = 0, z1 = 0;
  for (const Mode& c : modes) {
    r0 += c.rc * std::cos(-c.n * nfp * ph);
    z0 += c.zs * std::sin(-c.n * nfp * ph);
    r1 += c.rc * std::cos(c.m * M_PI - c.n * nfp * ph);
    z1 += c.zs * std::sin(c.m * M_PI - c.n * nfp * ph);
  }
  r = 0.5 * (r0 + r1);
  z = 0.5 * (z0 + z1);
}

struct Filaments {
  std::vector<std::array<double, 3>> a, b;
  std::vector<double> current;
  bool Read(const char* path) {
    FILE* f = std::fopen(path, "r");
    if (!f) return false;
    std::array<double, 3> p, q;
    double i, j;
    if (std::fscanf(f, "%lf %lf %lf %lf", &p[0], &p[1], &p[2], &i) != 4) return false;
    while (std::fscanf(f, "%lf %lf %lf %lf", &q[0], &q[1], &q[2], &j) == 4) {
      if (i != 0.0) {
        a.push_back(p);
        b.push_back(q);
        current.push_back(i);
      }
      p = q;
      i = j;
    }
    std::fclose(f);
    return !a.empty();
  }
  // exact field (T) of the straight segments at x
  void Field(const double x[3], double bf[3]) const {
    bf[0] = bf[1] = bf[2] = 0;
    for (size_t s = 0; s < a.size(); ++s) {
      const double ra[3] = {a[s][0] - x[0], a[s][1] - x[1], a[s][2] - x[2]};
      const double rb[3] = {b[s][0] - x[0], b[s][1] - x[1], b[s][2] - x[2]};
      const double la = std::sqrt(ra[0] * ra[0] + ra[1] * ra[1] + ra[2] * ra[2]);
      const double lb = std::sqrt(rb[0] * rb[0] + rb[1] * rb[1] + rb[2] * rb[2]);
      const double f = 1e-7 * current[s] * (la + lb) /
                       (la * lb * (la * lb + ra[0] * rb[0] + ra[1] * rb[1] + ra[2] * rb[2]));
      bf[0] += f * (ra[1] * rb[2] - ra[2] * rb[1]);
      bf[1] += f * (ra[2] * rb[0] - ra[0] * rb[2]);
      bf[2] += f * (ra[0] * rb[1] - ra[1] * rb[0]);
    }
  }
};

inline std::vector<std::array<double, 4>> ReadTargets(const char* path) {
  std::vector<std::array<double, 4>> t;
  if (std::strcmp(path, "-") == 0) return t;
  FILE* f = std::fopen(path, "r");
  if (!f) return t;
  std::array<double, 4> p;
  while (std::fscanf(f, "%lf %lf %lf %lf", &p[0], &p[1], &p[2], &p[3]) == 4) t.push_back(p);
  std::fclose(f);
  return t;
}

// peak resident set size (MB) from /proc/self/status
inline double PeakRssMb() {
  FILE* f = std::fopen("/proc/self/status", "r");
  if (!f) return -1;
  char line[256];
  double kb = -1;
  while (std::fgets(line, sizeof line, f))
    if (std::strncmp(line, "VmHWM:", 6) == 0) kb = std::atof(line + 6);
  std::fclose(f);
  return kb / 1024;
}

inline double Seconds() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

}  // namespace ext
