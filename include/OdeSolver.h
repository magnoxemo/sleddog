#ifndef SLEDDOG_ODE_SOLVER_H
#define SLEDDOG_ODE_SOLVER_H

#include "FunctionalExpand.h"
#include "Reactions.h"

#include <Eigen/Dense>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

namespace sleddog {

using NucMap = std::unordered_map<Nuclide, std::unique_ptr<FuncExpandBasis>>;

class OdeSolver {
private:
    std::vector<Eigen::MatrixXd> transmute_matrices_;
    NucMap nuclide_conc_;
    double time_;
    unsigned int n_nucs_;
    unsigned int n_dofs_;

public:
    virtual ~OdeSolver() = default;
    OdeSolver(OdeSolver&&) = default;
    OdeSolver& operator=(OdeSolver&&) = default;
    explicit OdeSolver(NucMap nucs, std::vector<Eigen::MatrixXd> matrices) :
        transmute_matrices_(std::move(matrices)), nuclide_conc_(std::move(nucs)) {}

    OdeSolver build_system(
        NucMap, 
        std::unordered_map<Reaction, std::unique_ptr<FuncExpandBasis>>
    );

    virtual void solve(double dt) {}
    void solve_to_t(double dt, double end_t);
    const NucMap& get_nuclide_concentration() const;
    double get_time() const;
    unsigned int idx(unsigned int i_nuc, unsigned int i_basis);
};

}

#endif
