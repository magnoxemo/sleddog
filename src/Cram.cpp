#include "Cram.h"
#include "CramCoefficients.h"

#include <Eigen/SparseLU>
#include <stdexcept>
#include <vector>

namespace sleddog {
namespace {

using Complex = std::complex<double>;
using SpMatC = Eigen::SparseMatrix<Complex>;




// incomplete partial fraction for cram
template <std::size_t K>
Eigen::VectorXd
ipf_cram(const Eigen::SparseMatrix<double> &A, const Eigen::VectorXd &n0,
         double dt, unsigned int substeps, const std::array<Complex, K> &alpha,
         const std::array<Complex, K> &theta, double alpha0) {
  const SpMatC A_dt = (A * (dt / substeps)).cast<Complex>();
  SpMatC identity(A.rows(), A.cols());
  identity.setIdentity();

  // One LU per pole, reused across substeps.
  std::vector<Eigen::SparseLU<SpMatC>> lu(K);
  for (std::size_t k = 0; k < K; ++k) {
    SpMatC shifted = A_dt - theta[k] * identity;
    shifted.makeCompressed();
    lu[k].compute(shifted);
    if (lu[k].info() != Eigen::Success)
      throw std::runtime_error("CRAM: LU factorization failed");
  }

  Eigen::VectorXd y = n0;
  for (unsigned int s = 0; s < substeps; ++s) {
    // Incomplete partial fractions: each pole acts on the running y.
    for (std::size_t k = 0; k < K; ++k) {
      const Eigen::VectorXcd rhs = y.cast<Complex>();
      const Eigen::VectorXcd x = lu[k].solve(rhs);
      y += 2.0 * (alpha[k] * x).real();
    }
    y *= alpha0;
  }
  return y;
}

} // namespace

Eigen::VectorXd cram(const Eigen::SparseMatrix<double> &A,
                     const Eigen::VectorXd &n0, double dt, CramOrder order,
                     unsigned int substeps) {
  if (A.rows() != A.cols() || A.rows() != n0.size())
    throw std::invalid_argument("CRAM: dimension mismatch");
  if (substeps == 0)
    throw std::invalid_argument("CRAM: substeps must be positive");

  namespace c = cram_coeffs;
  if (order == CramOrder::Order16)
    return ipf_cram(A, n0, dt, substeps, c::alpha_16, c::theta_16, c::alpha0_16);
  return ipf_cram(A, n0, dt, substeps, c::alpha_48, c::theta_48, c::alpha0_48);
}

} // namespace sleddog
