#ifndef SLEDDOG_ODE_SOLVER_H
#define SLEDDOG_ODE_SOLVER_H

#include <Eigen/Dense>
#include "FunctionalExpand.h"
#include "Reactions.h"
#include <unordered_map>
#include <vector>

namespace sleddog {

class OdeSolver {
private:
    std::vector<Eigen::MatrixXd> transmute_matrices_;
    std::unordered_map<Nuclide, FuncExpandBasis> nuclide_conc_;

public:
    virtual ~OdeSolver() = default;

    OdeSolver build_system(
        std::unordered_map<Nuclide, FuncExpandBasis>&, 
        std::unordered_map<Reaction, FuncExpandBasis>&
    );
}

}

#endif
