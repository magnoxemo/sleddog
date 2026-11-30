#include "Reactions.h"
#include "OdeSolver.h"

#include <Eigen/Dense>
#include <memory>
#include <unordered_map>
#include <vector>

namespace sleddog {
OdeSolver OdeSolver::build_system(
        NucMap nuclides,
        std::unordered_map<Reaction, std::unique_ptr<FuncExpandBasis>> reactions) 
{
    return OdeSolver(std::move(nuclides), std::vector<Eigen::MatrixXd>());
}

const NucMap& OdeSolver::get_nuclide_concentration() const {
    return this->nuclide_conc_;
}

void OdeSolver::solve_to_t(double dt, double end_t) {
    while (this->time_ < end_t)
        this->solve(dt);
}
double OdeSolver::get_time() const {
    return this->time_;
}

}
