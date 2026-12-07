#include "CramSolver.h"

namespace sleddog {

CramSolver::CramSolver(NucMap nucs, std::vector<Eigen::MatrixXd> matrices,
                       std::vector<Eigen::VectorXd> states, CramOrder order,
                       unsigned int substeps)
    : OdeSolver(std::move(nucs), std::move(matrices)),
      states_(std::move(states)), order_(order), substeps_(substeps) {}

CramSolver::CramSolver(
    NucMap nucs,
    const std::unordered_map<Reaction, std::unique_ptr<FuncExpandBasis>>
        &reactions,
    std::vector<Eigen::VectorXd> states, CramOrder order, unsigned int substeps)
    : OdeSolver(std::move(nucs), reactions), states_(std::move(states)),
      order_(order), substeps_(substeps) {
  normalize_matrices();
}

void CramSolver::solve(double dt) {
  std::vector<Eigen::VectorXd> next(states_.size());
  for (std::size_t s = 0; s < states_.size(); ++s)
    next[s] = cram(transmute_matrices_[s], states_[s], dt, order_, substeps_);
  states_ = std::move(next);
  time_ += dt;
}

} // namespace sleddog
