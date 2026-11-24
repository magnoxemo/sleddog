#include "FunctionalExpand.h"
#include <Eigen/Dense>
#include <tuple>

#include <libmesh/libmesh.h>
#include <libmesh/elem.h>
#include <libmesh/fe.h>
#include <libmesh/fe_type.h>
#include <libmesh/point.h>

namespace sleddog {
    // ------------------- JankTensor-------------------------
    unsigned int JankTensor::idx(unsigned int i, unsigned int j, unsigned k) const {
        assert(("Access is out of bounds", i < this->ni_ && j < this->nj_ && k < this->nk_ ));
        return i*this->nj_*this->nk_ + j*this->nk_ + k;
    }
    double JankTensor::get(unsigned int i, unsigned int j, unsigned int k) const {
        return this->data_[this->idx(i,j,k)];
    }
    void JankTensor::set(unsigned int i, unsigned int j, unsigned int k, double val) {
        this->data_[this->idx(i,j,k)] = val;
    }
    //------------------- Base FuncExpandBasis --------------------------
    //
    //! Integrates: \int_\Gamma \psi_a(x) \psi_b(x) \psi_c(x) dx 
    JankTensor FuncExpandBasis::triple_prod_int(const FuncExpandBasis& basis_b, const FuncExpandBasis& basis_c) const {
        unsigned int ni = this->n_dofs();
        unsigned int nj = this->n_dofs();
        unsigned int nk = this->n_dofs();
        JankTensor ret = JankTensor(ni, nj, nk);
        std::tuple<double, double> basis_limits = this->basis_limits();
        unsigned int N_POINTS = 100;
        double dx = (std::get<1>(basis_limits) - std::get<0>(basis_limits)) / N_POINTS;
        double x = std::get<0>(basis_limits);

        std::vector<double> eval_a, eval_b, eval_c;
        // Trapezoidal integration
        double multiplier = dx / 2;
        for (unsigned int point_idx; point_idx < N_POINTS; point_idx++) {
            if (point_idx == 1)
                multiplier = dx;
            else if (point_idx == N_POINTS -1)
                multiplier = dx /2;
            eval_a = this->evaluate_bases(x);
            eval_b = basis_b.evaluate_bases(x);
            eval_c = basis_c.evaluate_bases(x);
            for (int i = 0; i < ni; i++) 
                for (int j = 0; j < nj; j++)
                    for (int k = 0; k < nk; k++) 
                        ret.set(i, j, k, ret.get(i,j,k) + multiplier * eval_a[i] * eval_b[j] * eval_c[k]);
            x += dx;
        }
        return ret;
    }

    std::vector<double>
    LibMeshLegendreBasis::evaluate_bases(libMesh::Point phys_x) const {
        libMesh::FEType fe_type(libMesh::THIRD, libMesh::LEGENDRE);
        const unsigned int dim = this->elem_.dim();
        std::unique_ptr<libMesh::FEBase> fe = libMesh::FEBase::build(dim, fe_type);
        libMesh::Point xi = libMesh::FEMap::inverse_map(dim, &this->elem_, phys_x);
        std::vector<libMesh::Point> pts = {xi};
        fe->reinit(&this->elem_, &pts);
        const auto &phi = fe->get_phi();
        std::vector<double> vals(phi.size());
        for (unsigned int i = 0; i < phi.size(); i++)
            vals[i] = phi[i][0];
        return vals;

    }

}
