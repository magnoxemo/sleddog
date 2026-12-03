#ifndef SLEDDOG_CRAM_H
#define SLEDDOG_CRAM_H

#include "OdeSolver.h"

namespace sleddog {

// Order of the Chebyshev rational approximation to the matrix exponential.
enum class CramOrder { Order16, Order48 };

// Returns n(dt) for dn/dt = A n, n(0) = n0, with A the transmutation matrix.
Eigen::VectorXd cram(const TransmutationMatrix &A,
                     const Eigen::VectorXd &n0, double dt,
                     CramOrder order = CramOrder::Order48,
                     unsigned int substeps = 1);

} // namespace sleddog
#endif
