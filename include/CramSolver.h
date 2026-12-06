#ifndef SLEDDOG_CRAM_SOLVER_H
#define SLEDDOG_CRAM_SOLVER_H

#include "Cram.h"
#include "OdeSolver.h"

namespace sleddog {

// OdeSolver that advances every system with CRAM.
class CramSolver : public OdeSolver {
public:
  // Sets up the systems, the CRAM order and the number of substeps per step.
  CramSolver(NucMap nucs, std::vector<Eigen::MatrixXd> matrices,
             std::vector<Eigen::VectorXd> states,
             CramOrder order = CramOrder::Order48, unsigned int substeps = 1);

  // Builds the transmutation matrix from the nuclides and their reaction
  // rate expansions,
  CramSolver(
      NucMap nucs,
      const std::unordered_map<Reaction, std::unique_ptr<FuncExpandBasis>>
          &reactions,
      std::vector<Eigen::VectorXd> states, CramOrder order = CramOrder::Order48,
      unsigned int substeps = 1);

  // Advances all states and the time by dt.
  void solve(double dt) override;

  // Current state of every system.
  const std::vector<Eigen::VectorXd> &get_states() const { return states_; }

private:
  // One state vector per transmutation matrix.
  std::vector<Eigen::VectorXd> states_;

  // CRAM order used for every solve.
  CramOrder order_;

  // Number of equal substeps each dt is split into.
  unsigned int substeps_;
};

} // namespace sleddog
#endif
