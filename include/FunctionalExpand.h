#ifndef SLEDDOG_FUNCEXPAND_H
#define SLEDDOG_FUNCEXPAND_H

#include <Eigen/Dense>
#include <tuple>

namespace sleddog {
    enum Dimension
    {
        X,
        Y, 
        Z,
        T
    };
    
    class FuncExpandBasis {
    public:
        virtual ~FuncExpandBasis() = default;
        virtual bool allowed_dimension(Dimension) = 0;
        virtual double triple_prod_int(const FuncExpandBasis&, const FuncExpandBasis&, unsigned int, unsigned int, unsigned int) = 0;
        virtual Eigen::VectorXd evaluate_bases(double) = 0;
        virtual Dimension dimension() = 0;
        virtual std::tuple<double, double> basis_limits() = 0;
        double evaluate(double);
    };

    class LegendreBasis: public FuncExpandBasis {

    };
}
#endif
