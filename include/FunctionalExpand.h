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
