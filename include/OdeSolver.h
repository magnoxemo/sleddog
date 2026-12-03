#ifndef SLEDDOG_ODE_SOLVER_H
#define SLEDDOG_ODE_SOLVER_H

#include "FunctionalExpand.h"
#include "Reactions.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <memory>
#include <unordered_map>
#include <vector>

namespace sleddog {

// Maps each nuclide to the basis used to expand it in space.
using NucMap = std::unordered_map<Nuclide, std::unique_ptr<FuncExpandBasis>>;

// Sparse matrix A in dn/dt = A n.
using TransmutationMatrix = Eigen::SparseMatrix<double>;

// Abstract solver for independent systems dn/dt = A n, one matrix per state.
class OdeSolver {

public:
  virtual ~OdeSolver() = default;
  OdeSolver(OdeSolver &&) = default;
  OdeSolver &operator=(OdeSolver &&) = default;

  OdeSolver(NucMap nucs, std::vector<TransmutationMatrix> matrices, std::vector<Eigen::VectorXd> states);

  // Advances the states and the time by dt.
  virtual void solve(double dt) = 0;

  // Steps until end_t, adjusting the last step so as to land on it.
  void solve_to_t(double dt, double end_t);

  // Returns the basis expansion of each nuclide.
  const NucMap &get_nuclide_concentration() const;

  // Returns the state vector of every system.
  const std::vector<Eigen::VectorXd> &get_states() const;

  // Returns the current simulation time.
  double get_time() const;

protected:
  // Transmutation matrix of each system, in the same order as states_.
  std::vector<TransmutationMatrix> transmute_matrices_;

  // State vector of each system, ordered like the rows of its matrix.
  std::vector<Eigen::VectorXd> states_;

  // Basis expansion of each nuclide.
  NucMap nuclide_conc_;

  // Current simulation time.
  double time_ = 0.0;

};

} // namespace sleddog

#endif
