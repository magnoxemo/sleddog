#ifndef SLEDDOG_FUNCEXPAND_H
#define SLEDDOG_FUNCEXPAND_H

#include <Eigen/Dense>

namespace sleddog {
    enum dimension
    {
        X,
        Y, 
        Z,
        T
    };
    
    class FuncExpandBasis {
    public:
        virtual bool allowed_dimension(dimension) = 0;
        virtual double triple_prod_int(const FuncExpandBasis&, const FuncExpandBasis&, unsigned int, unsigned int) = 0;
        virtual Eigen::VectorXf evaluate_bases(double) = 0;
    };

    class LegendreBasis: public FuncExpandBasis {

    }

}
#endif
