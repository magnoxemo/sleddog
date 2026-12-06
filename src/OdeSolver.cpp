#include "Reactions.h"
#include "OdeSolver.h"

#include <Eigen/Dense>
#include <memory>
#include <unordered_map>
#include <vector>

namespace sleddog {
std::vector<Eigen::MatrixXd> OdeSolver::build_matrices(
        const NucMap& nuclides,
        const std::unordered_map<Reaction, std::unique_ptr<FuncExpandBasis>>& reactions) 
{
    // Assumes the same basis and poly order for all bases
    FuncExpandBasis& example_basis = *reactions.begin()->second;
    unsigned int n_dofs = example_basis.n_dofs();
    unsigned int n_nucs = nuclides.size();
    unsigned int n = n_dofs * n_nucs;
    // empty init
    auto matrices = std::vector<Eigen::MatrixXd>(n_dofs);
    for (int i = 0; i < n_dofs; i++) 
        matrices.push_back(Eigen::MatrixXd(n, n));
    
    // prep for build
    JankTensor triple_prods = example_basis.triple_prod_int(example_basis, example_basis);
    std::vector<double> norms_sq = example_basis.bases_norms_sq();
    std::vector<Nuclide> sorted_nucs = std::vector<Nuclide>(n_nucs);
    for (const auto& [key, value] : nuclides)
        sorted_nucs.push_back(key);
    sort(sorted_nucs.begin(), sorted_nucs.end());
    
    auto idx = [=](unsigned int i_nuc, unsigned int i_basis) {
        return i_basis + i_nuc * n_nucs;
    };
    // closure for avoiding insane nesting
    auto build_entries = [&](
            Nuclide& nuc_a, Nuclide& nuc_b, unsigned int i, unsigned int j, unsigned int alpha, unsigned int beta
        ) 
    {
        // Handle i=j, losses
        if (&nuc_a == &nuc_b) 
        {
           double lambda = nuc_a.get_lambda(); 
           double losses = 0;
           // all reaction losses combined
           for (Reaction& nuc_react : nuc_a.reactions) {
               losses += reactions.at(nuc_react)->extract_coefficients()[beta];
           }
            for (unsigned int gamma = 0; gamma < n_dofs; gamma++) 
            {
                unsigned int mat_i = idx(i, gamma);
                matrices[gamma](mat_i,mat_i) = -lambda * norms_sq[gamma] - losses * triple_prods.get(alpha, beta, gamma);
            }
            return;
        }
        // otherwise i !=j
        for (Reaction& nuc_react : nuc_a.reactions) {
            // add reaction gains
            if (nuc_react.target == nuc_b.name) {
                double coeff = reactions.at(nuc_react)->extract_coefficients()[beta];
                unsigned int mat_i = idx(i, beta);
                unsigned int mat_j = idx(j, alpha);
                for (unsigned int gamma = 0; gamma < n_dofs; gamma++) {
                    matrices[gamma](mat_j, mat_i) = coeff * triple_prods.get(alpha, beta, gamma);
                }
            }
        }
        // add decay gains
        for (Decay& decay_target : nuc_a.decays)
            if (decay_target.target == nuc_b.name) {
                double lambda = nuc_a.get_lambda();
                unsigned int mat_i = idx(i, beta);
                unsigned int mat_j = idx(j, alpha);
                for (unsigned int gamma = 0; gamma < n_dofs; gamma++)
                    matrices[gamma](mat_j, mat_i) = lambda * norms_sq[gamma];
            }

    };
    // over outgoing nuclides 
    for (unsigned int i = 0; i < n; i++)
    {
        Nuclide& nuc_a = sorted_nucs[i];
        // over incoming nuclides 
        for (unsigned int j = 0; j < n; j++)
        {
            Nuclide& nuc_b = sorted_nucs[j];
            // over bases?
            for (unsigned int beta = 0; beta < n_dofs; beta++)
                for (unsigned int alpha = 0; alpha < n_dofs; alpha++) 
                {
                    build_entries(nuc_a, nuc_b, i, j, alpha, beta);
                }
        }
    }
    return matrices;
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
