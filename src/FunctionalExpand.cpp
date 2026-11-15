#include "FunctionalExpand.h"
#include <Eigen/Dense>

namespace sleddog {
    Eigen::VectorXd LegendreBasis::evaluate_bases(double xi) {
        //boot straps P_0, P_1
        Eigen::VectorXd bases = Eigen::VectorXd::Zero(this->order_ + 1);
        bases[0] = 1.0;
        if (this->order_ == 0)
            return bases;
        bases[1] = xi;
        for (unsigned int order_n = 1; order_n < this->order_; order_n++) {
            // using Bonnet's recursion formula (from Wikipedia)
            bases[order_n + 1] = (
                    (2*order_n + 1)*xi*bases[order_n] 
                    - order_n*bases[order_n - 1]
                    ) / (order_n + 1);
        }
        return bases;
    }

    double LegendreBasis::triple_prod_int(
            const FuncExpandBasis& basis_b,
            const FuncExpandBasis& basis_c,
            unsigned int i,
            unsigned int j,
            unsigned int k
    ) {
        return 0.0;
    }
}
