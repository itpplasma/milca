// Exterior benchmark of BIEST's ExtVacuumField (github.com/dmalhotra/BIEST,
// Apache-2.0, used through its public interface). The coil field is minus
// the field B_f of filaments inside the surface, so the exterior field
// B_c + B_p vanishes on S and B_p = B_f outside.
//   biest_bench SURF NFP FIL CURRENT TARGETS NTHETA NPHI DIGITS
// CURRENT: net toroidal current of the filaments (A, along +phi); TARGETS:
// off-surface points or "-". Prints the largest and rms tangential B_c + B_p
// on the grid (T), the largest |B_p - B_f| on the targets at d = 0.05 a and
// 0.25 a (T), the wall time of setup and solve (s, without the filament
// field), of the off-surface evaluation and the peak memory (MB).
#include <biest.hpp>
#include <omp.h>

#include "exterior_common.hpp"

int main(int argc, char** argv) {
  if (argc < 9) return 2;
  const int nfp = std::atoi(argv[2]);
  const double inet = std::atof(argv[4]);
  const int nth = std::atoi(argv[6]), nph = std::atoi(argv[7]), digits = std::atoi(argv[8]);
  const auto modes = ext::ReadSurface(argv[1]);
  ext::Filaments fil;
  if (modes.empty() || !fil.Read(argv[3])) return 3;
  const auto tgt = ext::ReadTargets(argv[5]);

  // BIEST order: toroidal index t (nph per period) first, poloidal p (nth)
  const sctl::Long Nt = nph, Np = nth;
  std::vector<double> X(3 * Nt * Np);
  for (sctl::Long t = 0; t < Nt; ++t)
    for (sctl::Long p = 0; p < Np; ++p) {
      double x[3], nrm[3];
      ext::Point(modes, nfp, 2 * M_PI * p / Np, 2 * M_PI * t / (nfp * Nt), x, nrm);
      for (int d = 0; d < 3; ++d) X[(d * Nt + t) * Np + p] = x[d];
    }
  const sctl::Long n = Nt * Np;
  std::vector<double> Bc(3 * n);
#pragma omp parallel for
  for (sctl::Long t = 0; t < Nt; ++t)
    for (sctl::Long p = 0; p < Np; ++p) {
      const sctl::Long i = t * Np + p;
      const double x[3] = {X[i], X[n + i], X[2 * n + i]};
      double b[3];
      fil.Field(x, b);
      for (int d = 0; d < 3; ++d) Bc[d * n + i] = -b[d];
    }

  const double t0 = ext::Seconds();
  biest::ExtVacuumField<double> vf(false);
  vf.Setup(digits, nfp, Nt, Np, X, Nt, Np);
  const auto BdotN = vf.ComputeBdotN(Bc);
  // J flows towards decreasing toroidal index, our index increases with phi;
  // Jplasma is the circulation mu0 I (mu0 = 1 in BIEST's units)
  const double mu0 = 4e-7 * M_PI;
  const auto [Bp, sigma, J] = vf.ComputeBplasma(BdotN, -mu0 * inet);
  const double t1 = ext::Seconds();
  if (static_cast<sctl::Long>(vf.GetTargetCoord().size()) != 3 * n) return 4;

  double emax = 0, esq = 0;
  for (sctl::Long t = 0; t < Nt; ++t)
    for (sctl::Long p = 0; p < Np; ++p) {
      const sctl::Long i = t * Np + p;
      double x[3], nrm[3], e[3], en = 0, et = 0;
      ext::Point(modes, nfp, 2 * M_PI * p / Np, 2 * M_PI * t / (nfp * Nt), x, nrm);
      for (int d = 0; d < 3; ++d) {
        e[d] = Bp[d * n + i] + Bc[d * n + i];
        en += e[d] * nrm[d];
      }
      for (int d = 0; d < 3; ++d) et += std::pow(e[d] - en * nrm[d], 2);
      emax = std::max(emax, std::sqrt(et));
      esq += et;
    }
  double off[2] = {0, 0}, toff = 0;
  if (!tgt.empty()) {
    const sctl::Long m = tgt.size();
    std::vector<double> Xt(3 * m);
    for (sctl::Long k = 0; k < m; ++k)
      for (int d = 0; d < 3; ++d) Xt[d * m + k] = tgt[k][d];
    const double t2 = ext::Seconds();
    const auto Bt = vf.EvalOffSurface(Xt, sigma, J);
    toff = ext::Seconds() - t2;
    for (sctl::Long k = 0; k < m; ++k) {
      double b[3], e = 0;
      fil.Field(tgt[k].data(), b);
      for (int d = 0; d < 3; ++d) e += std::pow(Bt[d * m + k] - b[d], 2);
      auto& o = off[tgt[k][3] < 0.1 ? 0 : 1];
      o = std::max(o, std::sqrt(e));
    }
  }
  std::printf("biest %d %d digits %d err_max %.4e err_rms %.4e off05 %.4e off25 %.4e "
              "time %.4f offtime %.4f rss %.1f threads %d\n",
              nth, nph, digits, emax, std::sqrt(esq / n), tgt.empty() ? NAN : off[0],
              tgt.empty() ? NAN : off[1], t1 - t0, toff, ext::PeakRssMb(), omp_get_max_threads());
  return 0;
}
