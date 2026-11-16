#include "FunctionalExpand.h"
#include <Eigen/Dense>
#include <tuple>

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
        assert(
                ("Dimension mismatch", 
                 this->dimension() == basis_b.dimension() && this->dimension() == basis_c.dimension()
        ));
        unsigned int ni = this->n_dofs();
        unsigned int nj = this->n_dofs();
        unsigned int nk = this->n_dofs();
        JankTensor ret = JankTensor(ni, nj, nk);
        std::tuple<double, double> basis_limits = this->basis_limits();
        unsigned int N_POINTS = 100;
        double dx = (std::get<1>(basis_limits) - std::get<0>(basis_limits)) / N_POINTS;
        double x = std::get<0>(basis_limits);

        Eigen::VectorXd eval_a, eval_b, eval_c;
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


    Eigen::VectorXd LegendreBasis::evaluate_bases(double xi) const {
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

    Eigen::VectorXd TransformBasis::evaluate_bases(double x) const {
        double xi = (x + this->offset_) * this->multiplier_;
        return this->base_basis_.evaluate_bases(xi);
    }
}
