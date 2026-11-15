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
    private:
        Dimension dim_;
        unsigned int order_;
        Eigen::VectorXd coefficients_;
    public:
        Eigen::VectorXd evaluate_bases(double) override;
        Dimension dimension() override { 
            return this-> dim_;
        }
        std::tuple<double, double> basis_limits() override {
            return std::tuple<double, double>(-1.0, 1.0);
        }
        double triple_prod_int(const FuncExpandBasis&, const FuncExpandBasis&, unsigned int, unsigned int, unsigned int) override;
        bool allowed_dimension(Dimension dim) override {
            switch(dim) {
                case X:
                case Y:
                case Z:
                case T:
                    return true;
                default:
                    return false;
            }
        }
        explicit LegendreBasis(Dimension dim, unsigned int order):
            dim_(dim),
            order_(order),
            coefficients_(Eigen::VectorXd::Zero(order + 1)) {}

    };
}
#endif
