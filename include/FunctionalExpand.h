#ifndef SLEDDOG_FUNCEXPAND_H
#define SLEDDOG_FUNCEXPAND_H

#include <Eigen/Dense>
#include <tuple>
#include <libmesh/elem.h>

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
        unsigned int idx(unsigned int, unsigned int, unsigned int) const;
    public:
        explicit JankTensor(unsigned int ni, unsigned int nj, unsigned int nk) :
            ni_(ni), nj_(nj), nk_(nk), data_(Eigen::VectorXd::Zero(ni*nj*nk)) {}
        double get(unsigned int, unsigned int, unsigned int) const;
        void set(unsigned int, unsigned int, unsigned int, double);
    };
    
    class FuncExpandBasis {
    public:
        virtual ~FuncExpandBasis() = default;
        virtual bool allowed_dimension(Dimension) const = 0;
        virtual JankTensor triple_prod_int(const FuncExpandBasis&, const FuncExpandBasis&) const = 0;
        virtual Eigen::VectorXd evaluate_bases(double) const = 0;
        virtual Dimension dimension() const = 0;
        virtual std::tuple<double, double> basis_limits() const = 0;
        double evaluate(double);
        virtual unsigned int n_dofs() const = 0;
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

        Eigen::VectorXd evaluate_bases(double) const override;
        
        Dimension dimension() const override { 
            return this-> dim_;
        }
        
        std::tuple<double, double> basis_limits() const override {
            return std::tuple<double, double>(-1.0, 1.0);
        }
        
        bool allowed_dimension(Dimension dim) const override {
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
    class TransformBasis: public FuncExpandBasis {
    private:
        FuncExpandBasis& base_basis_;
        std::tuple<double, double> stretch_lims_;
        double offset_;
        double multiplier_;
    public:
        explicit TransformBasis(FuncExpandBasis& base_basis, double min, double max) :
            base_basis_(base_basis),
            stretch_lims_(std::tuple<double, double>(min, max))
        {
            std::tuple<double, double> lims = this->base_basis_.basis_limits();
            this->offset_ = std::get<0>(lims) - min;
            this->multiplier_ = (max - min) / (std::get<1>(lims) - std::get<0>(lims)); 
        }
        Eigen::VectorXd evaluate_bases(double) const override;
    };

    class LibMeshBasis: public FuncExpandBasis {
        private:
            libMesh::Elem& elem_;
        public:
            explicit LibMeshBasis(libMesh::Elem& elem):
                elem_(elem) {}
 
            bool allowed_dimension(Dimension) const override {
                return true;
            }

            Dimension dimension() const override { // probably just delete this whole system.
                return X;
            }
            
    };
}
#endif
