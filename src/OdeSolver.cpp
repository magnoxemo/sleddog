#include "OdeSolver.h"

#include <cmath>
#include <stdexcept>

namespace sleddog {

OdeSolver::OdeSolver(NucMap nucs,
                     std::vector<TransmutationMatrix> matrices,
                     std::vector<Eigen::VectorXd> states)
    : transmute_matrices_(std::move(matrices)), states_(std::move(states)),
      nuclide_conc_(std::move(nucs)) {
  if (transmute_matrices_.size() != states_.size())
    throw std::invalid_argument("OdeSolver: need one matrix per state");
  for (std::size_t s = 0; s < states_.size(); ++s)
    if (transmute_matrices_[s].rows() != states_[s].size() ||
        transmute_matrices_[s].cols() != states_[s].size())
      throw std::invalid_argument("OdeSolver: matrix/state size mismatch");
}

const NucMap &OdeSolver::get_nuclide_concentration() const {
  return this->nuclide_conc_;
}

const std::vector<Eigen::VectorXd> &OdeSolver::get_states() const {
  return this->states_;
}

void OdeSolver::solve_to_t(double dt, double end_t) {
  if (!(dt > 0.0))
    throw std::invalid_argument("OdeSolver: dt must be positive");
  if (!std::isfinite(end_t))
    throw std::invalid_argument("OdeSolver: end_t must be finite");
  while (this->time_ < end_t) {
    const double remaining = end_t - this->time_;
    // absorb round-off in time_ into the last step instead of taking a separate, tiny one
    const bool last = remaining <= dt * (1.0 + 1e-10);
    this->solve(last ? remaining : dt);
    if (last)
      this->time_ = end_t;
  }
}

// Returns the current simulation time.
double OdeSolver::get_time() const { return this->time_; }

} // namespace sleddog
