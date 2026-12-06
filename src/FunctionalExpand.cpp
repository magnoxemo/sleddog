#include "FunctionalExpand.h"

#include <cassert>
#include <memory>

#include "libmesh/fe.h"
#include "libmesh/fe_type.h"
#include "libmesh/libmesh.h"
#include "libmesh/jacobi_polynomials.h"

namespace sleddog {
// ------------------- JankTensor-------------------------
unsigned int JankTensor::idx(unsigned int i, unsigned int j, unsigned k) const {
  assert(("Access is out of bounds",
          i < this->ni_ && j < this->nj_ && k < this->nk_));
  return i * this->nj_ * this->nk_ + j * this->nk_ + k;
}
double JankTensor::get(unsigned int i, unsigned int j, unsigned int k) const {
  return this->data_[this->idx(i, j, k)];
}
void JankTensor::set(unsigned int i, unsigned int j, unsigned int k,
                     double val) {
  this->data_[this->idx(i, j, k)] = val;
}
//------------------- Base FuncExpandBasis --------------------------
//
//! Integrates: \int_\Gamma \psi_a(x) \psi_b(x) \psi_c(x) dx
JankTensor
FuncExpandBasis::triple_prod_int(const FuncExpandBasis &basis_b,
                                 const FuncExpandBasis &basis_c) const {
  unsigned int ni = this->n_dofs();
  unsigned int nj = basis_b.n_dofs();
  unsigned int nk = basis_c.n_dofs();
  JankTensor ret = JankTensor(ni, nj, nk);
  std::tuple<double, double> basis_limits = this->basis_limits();
  unsigned int N_POINTS = 100;
  double dx =
      (std::get<1>(basis_limits) - std::get<0>(basis_limits)) / N_POINTS;
  double x = std::get<0>(basis_limits);

  std::vector<double> eval_a, eval_b, eval_c;
  // Trapezoidal integration
  for (unsigned int point_idx = 0; point_idx <= N_POINTS; point_idx++) {
    const double multiplier =
        (point_idx == 0 || point_idx == N_POINTS) ? dx / 2 : dx;
    eval_a = this->evaluate_bases(x);
    eval_b = basis_b.evaluate_bases(x);
    eval_c = basis_c.evaluate_bases(x);
    for (int i = 0; i < ni; i++)
      for (int j = 0; j < nj; j++)
        for (int k = 0; k < nk; k++)
          ret.set(i, j, k,
                  ret.get(i, j, k) +
                      multiplier * eval_a[i] * eval_b[j] * eval_c[k]);
    x += dx;
  }
  return ret;
}

std::vector<double> LegendreBasis::evaluate_bases(libMesh::Point parametric_point) const {

  std::vector<double> vals(order_ + 1);
  for (unsigned int i = 0; i <= order_; i++)
    vals[i] =  libMesh::JacobiPolynomials::value(i,
      /*alpha*/ 0, /*beta*/ 0,
      parametric_point(0));

  return vals;
}

std::vector<double> LegendreBasis::bases_norms_sq() const {
  std::vector<double> ret(this->n_dofs());
  // using Rogrigue's formula from wiki:
  // <https://en.wikipedia.org/wiki/Legendre_polynomials>
  for (unsigned int n = 0; n < this->n_dofs(); n++)
    ret[n] = 2.0 / (2.0 * n + 1.0);
  return ret;
}

} // namespace sleddog
