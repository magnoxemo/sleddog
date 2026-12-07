#ifndef SLEDDOG_EXPANSIONELEM_H
#define SLEDDOG_EXPANSIONELEM_H

#include <iostream>
#include <stdexcept>

#include "FunctionalExpand.h"

namespace sleddog {

    // wrapper around expansion class for an element
    // where co-efficients get stored
    template <typename ExpansionType>
    class ExpansionElem : public FuncExpandBasis {
    public:
        ExpansionElem(libMesh::Elem &elem,
            unsigned int order,
            const std::vector<double> co_efficients):
        _functional_expand(elem, order),
        _expansion_co_efficients(co_efficients) {

            if (_expansion_co_efficients.size()!=_functional_expand.n_dofs()) {
                // I need to fix that O(n^3) dof thingy for 1D and 2D problem
                throw std::invalid_argument("n_dof must be equal to the size"
                             " of the expansion_co_efficients\n");
            }

        }

        const ExpansionType& get_functional_expansion() const {return _functional_expand;};

        // forwarding to the wrapped expansion lets this object be used anywhere
        // a FuncExpandBasis is expected (e.g. the reaction map of the OdeSolver)
        std::vector<double> evaluate_bases(libMesh::Point p) const override {
            return _functional_expand.evaluate_bases(p);
        }
        std::tuple<double, double> basis_limits() const override {
            return _functional_expand.basis_limits();
        }
        std::vector<double> bases_norms_sq() const override {
            return _functional_expand.bases_norms_sq();
        }
        unsigned int n_dofs() const override {
            return _functional_expand.n_dofs();
        }
        std::vector<double> extract_coefficients() const override {
            return _expansion_co_efficients;
        }
    private:

        ExpansionType _functional_expand;
        std::vector<double> _expansion_co_efficients;
    };
}
#endif //SLEDDOG_EXPANSIONELEM_H
