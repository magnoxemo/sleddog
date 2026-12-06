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

using NucMap = std::unordered_map<Nuclide, std::unique_ptr<FuncExpandBasis>>;

class OdeSolver {
protected:
  std::vector<Eigen::MatrixXd> transmute_matrices_;
  NucMap nuclide_conc_;
  double time_ = 0.0;
  unsigned int n_nucs_ = 0;
  unsigned int n_dofs_ = 0;

  // Builds a solver from prebuilt matrices (nucs may be empty).
  OdeSolver(NucMap nucs, std::vector<Eigen::MatrixXd> matrices)
      : transmute_matrices_(std::move(matrices)),
        nuclide_conc_(std::move(nucs)) {
    n_nucs_ = nuclide_conc_.size();
    if (!nuclide_conc_.empty())
      n_dofs_ = nuclide_conc_.begin()->second->n_dofs();
  }

  // Divides row gamma of every matrix by the basis norm, turning the weak form
  // from build_matrices into dn/dt = A n.
  void normalize_matrices();

public:
  virtual ~OdeSolver() = default;
  OdeSolver(OdeSolver &&) = default;
  OdeSolver &operator=(OdeSolver &&) = default;
  explicit OdeSolver(
      NucMap nucs,
      const std::unordered_map<Reaction, std::unique_ptr<FuncExpandBasis>>
          &reactions)
      : nuclide_conc_(std::move(nucs)) {
    this->transmute_matrices_ =
        this->build_matrices(this->nuclide_conc_, reactions);
    this->n_nucs_ = this->nuclide_conc_.size();
    this->n_dofs_ = this->nuclide_conc_.begin()->second->n_dofs();
  }

  std::vector<Eigen::MatrixXd> build_matrices(
      const NucMap &,
      const std::unordered_map<Reaction, std::unique_ptr<FuncExpandBasis>> &);

  const std::vector<Eigen::MatrixXd> &get_transmute_matrices() {
    return this->transmute_matrices_;
  }

  virtual void solve(double dt) = 0;
  void solve_to_t(double dt, double end_t);
  const NucMap &get_nuclide_concentration() const;
  double get_time() const;
  /**
   * Calculates the index in the transmutation matrices for nuclide i_nuc,
   * and basis i_basis.
   */
  unsigned int idx(unsigned int i_nuc, unsigned int i_basis);
};

} // namespace sleddog

#endif
