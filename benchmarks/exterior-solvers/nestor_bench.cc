// Exterior benchmark of NESTOR in VMEC++ (github.com/proximafusion/vmecpp,
// MIT). The coil field is minus the field B_f of filaments inside the
// surface, so NESTOR's vacuum field B_c + grad u vanishes on S.
//   nestor_bench SURF NFP FIL CURRENT NTHETA NZETA MPOL NTOR
// CURRENT: net toroidal current of the filaments (A, along +phi), passed to
// NESTOR, which adds the field of that current on the axis estimate A (the
// midpoint of the theta = 0 and theta = pi points). Prints the largest and
// rms |B_vac| on NESTOR's grid (T), the wall time of the first (full) update
// on OMP_NUM_THREADS threads without the filament field (s) and the peak
// memory (MB). NESTOR gives no field off the surface.
#include <omp.h>

#include <memory>

#include "exterior_common.hpp"
#include "vmecpp/common/fourier_basis_fast_toroidal/fourier_basis_fast_toroidal.h"
#include "vmecpp/common/sizes/sizes.h"
#include "vmecpp/free_boundary/external_magnetic_field/external_magnetic_field.h"
#include "vmecpp/free_boundary/nestor/nestor.h"
#include "vmecpp/free_boundary/tangential_partitioning/tangential_partitioning.h"

using namespace vmecpp;

int main(int argc, char** argv) {
  if (argc < 9) return 2;
  const int nfp = std::atoi(argv[2]);
  const double inet = std::atof(argv[4]);
  const int ntheta = std::atoi(argv[5]), nzeta = std::atoi(argv[6]);
  const int mpol = std::atoi(argv[7]), ntor = std::atoi(argv[8]);
  const auto modes = ext::ReadSurface(argv[1]);
  ext::Filaments fil;
  if (modes.empty() || !fil.Read(argv[3])) return 3;

  Sizes s(false, nfp, mpol, ntor, ntheta, nzeta);
  FourierBasisFastToroidal fb(&s);
  std::vector<double> rmnc(s.mnmax, 0.0), zmns(s.mnmax, 0.0);
  for (const auto& c : modes) {
    int m = c.m, n = c.n;
    double zs = c.zs;
    if (m == 0 && n < 0) {
      n = -n;
      zs = -zs;
    }
    if (m >= s.mpol || n > s.ntor) {
      std::fprintf(stderr, "mode (%d,%d) outside mpol, ntor\n", c.m, c.n);
      return 1;
    }
    const int mn = (m == 0) ? n : (s.ntor + 1) + (m - 1) * (2 * s.ntor + 1) + (n + s.ntor);
    rmnc[mn] += c.rc;
    zmns[mn] += zs;
  }
  std::vector<double> rCC(s.mnsize), rSS(s.mnsize), zSC(s.mnsize), zCS(s.mnsize);
  fb.cos_to_cc_ss(rmnc, rCC, rSS, s.ntor, s.mpol);
  fb.sin_to_sc_cs(zmns, zSC, zCS, s.ntor, s.mpol);
  std::vector<double> rSC, rCS, zCC, zSS;

  const int nthreads = omp_get_max_threads();
  std::vector<double> field_seconds(nthreads, 0.0);
  const MagneticFieldFunction magnetic_field =
      [&](const Eigen::VectorXd& r, const Eigen::VectorXd& phi, const Eigen::VectorXd& z,
          Eigen::VectorXd& m_b_r, Eigen::VectorXd& m_b_phi, Eigen::VectorXd& m_b_z) {
        const double t = ext::Seconds();
        for (Eigen::Index i = 0; i < r.size(); ++i) {
          const double c = std::cos(phi[i]), sn = std::sin(phi[i]);
          const double x[3] = {r[i] * c, r[i] * sn, z[i]};
          double b[3];
          fil.Field(x, b);
          m_b_r[i] = -(b[0] * c + b[1] * sn);
          m_b_phi[i] = -(-b[0] * sn + b[1] * c);
          m_b_z[i] = -b[2];
        }
        field_seconds[omp_get_thread_num()] += ext::Seconds() - t;
        return absl::OkStatus();
      };

  const int mnpd = (2 * s.ntor + 1) * (s.mpol + 2);
  std::vector<double> matrixShare(mnpd * mnpd), bvecShare(mnpd), bSqVac(s.nZnT);
  std::vector<double> b_r(s.nZnT), b_phi(s.nZnT), b_z(s.nZnT);
  std::vector<double> reduce_slots(static_cast<size_t>(nthreads) * matrixShare.size());
  Eigen::PartialPivLU<Eigen::MatrixXd> lu;
  std::vector<double> axis_r(s.nZeta), axis_z(s.nZeta);
  for (int k = 0; k < s.nZeta; ++k)
    ext::Axis(modes, nfp, 2.0 * M_PI * k / (nfp * s.nZeta), axis_r[k], axis_z[k]);

  const double t0 = ext::Seconds();
  std::vector<std::unique_ptr<TangentialPartitioning>> tps;
  std::vector<std::unique_ptr<Nestor>> nestors;
  for (int id = 0; id < nthreads; ++id) {
    tps.push_back(std::make_unique<TangentialPartitioning>(s.nZnT, nthreads, id));
    nestors.push_back(std::make_unique<Nestor>(&s, tps.back().get(), &magnetic_field, matrixShare,
                                               bvecShare, bSqVac, &lu, b_r, b_phi, b_z,
                                               reduce_slots));
  }
  bool ok = true;
#pragma omp parallel num_threads(nthreads)
  {
    double bu = 0.0, bv = 0.0;
    const auto status = nestors[omp_get_thread_num()]->update(
        rCC, rSS, rSC, rCS, zSC, zCS, zCC, zSS, -1, axis_r, axis_z, &bu, &bv, inet, 0);
    if (!status.ok()) {
#pragma omp critical
      ok = false;
    }
  }
  const double t1 = ext::Seconds();
  if (!ok) {
    std::fprintf(stderr, "nestor update failed\n");
    return 1;
  }
  double fmax = 0;
  for (double f : field_seconds) fmax = std::max(fmax, f);

  // the condition number of NESTOR's linear system (2-norm, by SVD) only
  // when asked, it costs more than the solve
  double cond = NAN;
  if (std::getenv("NESTOR_COND")) {
    const Eigen::MatrixXd a = lu.reconstructedMatrix();
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(a);
    cond = svd.singularValues()(0) / svd.singularValues()(svd.singularValues().size() - 1);
  }

  double emax = 0.0, esq = 0.0;
  for (int kl = 0; kl < s.nZnT; ++kl) {
    const double e2 = b_r[kl] * b_r[kl] + b_phi[kl] * b_phi[kl] + b_z[kl] * b_z[kl];
    emax = std::max(emax, std::sqrt(e2));
    esq += e2;
  }
  std::printf("nestor %d %d mpol %d ntor %d err_max %.4e err_rms %.4e off05 nan off25 nan "
              "cond %.3e time %.4f field %.4f rss %.1f threads %d\n",
              s.nThetaEven, s.nZeta, mpol, ntor, emax, std::sqrt(esq / s.nZnT), cond, t1 - t0 - fmax,
              fmax, ext::PeakRssMb(), nthreads);
  return 0;
}
