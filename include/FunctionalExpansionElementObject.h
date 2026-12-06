#ifndef SLEDDOG_EXPANSIONELEMENT_H
#define SLEDDOG_EXPANSIONELEMENT_H

#include <iostream>

#include "FunctionalExpand.h"

namespace sleddog {

    // wrapper around expansion class for an element
    // where co-efficients get stored
    template <typename ExpansionType>
    class FunctionalExpansionElementObject{
    public:
        FunctionalExpansionElementObject(libMesh::Elem &elem,
            unsigned int order,
            const std::vector<double> co_efficients):
        _functional_expand(elem, order),
        _expansion_co_efficients(co_efficients) {

            if (_expansion_co_efficients.size()!=_functional_expand.n_dofs()) {
                // I need to fix that O(n^3) dof thingy for 1D and 2D problem
                std::invalid_argument("n_dof must be equal to the size"
                             " of the expansion_co_efficients\n");
            }

        }

        const ExpansionType& get_functional_expansion() const {return _functional_expand;};
    private:

        ExpansionType _functional_expand;
        std::vector<double> _expansion_co_efficients;
    };
}
#endif //SLEDDOG_EXPANSIONELEMENT_H
