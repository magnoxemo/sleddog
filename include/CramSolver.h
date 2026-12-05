#ifndef SLEDDOG_CRAM_SOLVER_H
#define SLEDDOG_CRAM_SOLVER_H

#include "Cram.h"
#include "OdeSolver.h"

namespace sleddog {

// OdeSolver that advances every system with CRAM.
class CramSolver : public OdeSolver {
public:
  // Sets up the systems, the CRAM order and the number of substeps per step.
  CramSolver(NucMap nucs, std::vector<TransmutationMatrix> matrices,
             std::vector<Eigen::VectorXd> states,
             CramOrder order = CramOrder::Order48,
             unsigned int substeps = 1);

  // Advances all states and the time by dt.
  void solve(double dt) override;

private:

  // CRAM order used for every solve.
  CramOrder order_;

  // Number of equal substeps each dt is split into.
  unsigned int substeps_;
};

} // namespace sleddog
#endif
