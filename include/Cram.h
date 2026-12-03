#ifndef SLEDDOG_CRAM_H
#define SLEDDOG_CRAM_H

#include <Eigen/Sparse>
#include "OdeSolver.h"

namespace sleddog {

enum class CramOrder { Order16, Order48 };

// A is going to be the transmutation matrix
Eigen::VectorXd cram(const TransmutationMatrix &A,
                     const Eigen::VectorXd &n0, double dt,
                     CramOrder order = CramOrder::Order48,
                     unsigned int substeps = 1);

} // namespace sleddog
#endif
