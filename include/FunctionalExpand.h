#ifndef SLEDDOG_FUNCEXPAND_H
#define SLEDDOG_FUNCEXPAND_H

#include <numeric>
#include <Eigen/Dense>
#include <tuple>
#include <libmesh/elem.h>
#include <libmesh/point.h>
#include <vector>
#include <numeric>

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
        std::vector<double> data_;
        unsigned int ni_;
        unsigned int nj_;
        unsigned int nk_;
        unsigned int idx(unsigned int, unsigned int, unsigned int) const;
    public:
        explicit JankTensor(unsigned int ni, unsigned int nj, unsigned int nk) :
            ni_(ni), nj_(nj), nk_(nk), data_(ni*nj*nk, 0.0) {
                this->data_.reserve(ni*nj*nk);
            }
        double get(unsigned int, unsigned int, unsigned int) const;
        void set(unsigned int, unsigned int, unsigned int, double);
    };
    
    class FuncExpandBasis {
    public:
        virtual ~FuncExpandBasis() = default;
        virtual JankTensor triple_prod_int(const FuncExpandBasis&, const FuncExpandBasis&) const = 0;
        virtual std::vector<double> evaluate_bases(libMesh::Point) const = 0;
        virtual std::tuple<double, double> basis_limits() const = 0;
        virtual double evaluate(const libMesh::Point& point,
                                const std::vector<double>&  expansoin_coefficients) const {

            const auto modal_values = evaluate_bases(point);
            const auto result = std::inner_product(modal_values.begin(),
                modal_values.end(), expansoin_coefficients.begin(), 0);
            return  result;
        }
        virtual unsigned int n_dofs() const = 0;
    };

    class LibMeshLegendreBasis: public FuncExpandBasis {
    private:
        const libMesh::Elem& elem_;
    public:
        explicit LibMeshLegendreBasis(libMesh::Elem& elem):
            elem_(elem) {}
        ~LibMeshLegendreBasis() = default;
        std::vector<double> evaluate_bases(libMesh::Point) const override;
        std::tuple<double, double> basis_limits() const override {
            return {-1,1};
        }

    };
}
#endif
