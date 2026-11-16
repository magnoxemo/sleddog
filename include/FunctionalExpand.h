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

    class JankTensor {
    private:
        Eigen::VectorXd data_;
        unsigned int ni_;
        unsigned int nj_;
        unsigned int nk_;
        unsigned int idx(unsigned int, unsigned int, unsigned int);
    public:
        explicit JankTensor(unsigned int ni, unsigned int nj, unsigned int nk) :
            ni_(ni), nj_(nj), nk_(nk), data_(Eigen::VectorXd::Zero(ni*nj*nk)) {}
        double get(unsigned int, unsigned int, unsigned int);
        void set(unsigned int, unsigned int, unsigned int, double);
    };
    
    class FuncExpandBasis {
    public:
        virtual ~FuncExpandBasis() = default;
        virtual bool allowed_dimension(Dimension) = 0;
        virtual JankTensor triple_prod_int(const FuncExpandBasis&, const FuncExpandBasis&) = 0;
        virtual Eigen::VectorXd evaluate_bases(double) = 0;
        virtual Dimension dimension() = 0;
        virtual std::tuple<double, double> basis_limits() = 0;
        double evaluate(double);
        virtual unsigned int n_dofs() = 0;
    };

    class LegendreBasis: public FuncExpandBasis {
    private:
        Dimension dim_;
        unsigned int order_;
        Eigen::VectorXd coefficients_;
    public:
        explicit LegendreBasis(Dimension dim, unsigned int order):
            dim_(dim),
            order_(order),
            coefficients_(Eigen::VectorXd::Zero(order + 1)) {}

        Eigen::VectorXd evaluate_bases(double) override;
        
        Dimension dimension() override { 
            return this-> dim_;
        }
        
        std::tuple<double, double> basis_limits() override {
            return std::tuple<double, double>(-1.0, 1.0);
        }
        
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
        unsigned int n_dofs() {
            return this->order_ + 1;
        }
    };
}
#endif
