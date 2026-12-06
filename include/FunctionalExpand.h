#ifndef SLEDDOG_FUNCEXPAND_H
#define SLEDDOG_FUNCEXPAND_H

#include <libmesh/elem.h>
#include <libmesh/point.h>
#include <numeric>
#include <tuple>
#include <vector>

namespace sleddog {
enum Dimension { X, Y, Z, T };

class JankTensor {
public:
  explicit JankTensor(unsigned int ni, unsigned int nj, unsigned int nk)
      : ni_(ni), nj_(nj), nk_(nk), data_(ni * nj * nk, 0.0) {
    this->data_.reserve(ni * nj * nk);
  }
  double get(unsigned int, unsigned int, unsigned int) const;
  void set(unsigned int, unsigned int, unsigned int, double);

private:
  std::vector<double> data_;
  const unsigned int ni_;
  const unsigned int nj_;
  const unsigned int nk_;
  unsigned int idx(unsigned int, unsigned int, unsigned int) const;
};

class FuncExpandBasis {
public:
  virtual ~FuncExpandBasis() = default;
  virtual JankTensor triple_prod_int(const FuncExpandBasis &,
                                     const FuncExpandBasis &) const;
  virtual std::vector<double> evaluate_bases(libMesh::Point) const = 0;
  virtual std::tuple<double, double> basis_limits() const = 0;
  virtual std::vector<double> bases_norms_sq() const = 0;
  virtual double
  evaluate(const libMesh::Point &point,
           const std::vector<double> &expansion_coefficients) const {

    const auto modal_values = evaluate_bases(point);
    const auto result =
        std::inner_product(modal_values.begin(), modal_values.end(),
                           expansion_coefficients.begin(), 0.0);
    return result;
  }
  virtual unsigned int n_dofs() const = 0;
  virtual std::vector<double> extract_coefficients() const = 0;
};

class LegendreBasis : public FuncExpandBasis {
public:
  explicit LegendreBasis(libMesh::Elem &elem, unsigned int order)
      : elem_(elem), order_(order) {}
  ~LegendreBasis() = default;

  // evaluates the basis at a parametric point
  std::vector<double> evaluate_bases(libMesh::Point parametric_point ) const override;

  std::tuple<double, double> basis_limits() const override { return {-1, 1}; }

  unsigned int n_dofs() const final {
    return order_ + 1;
  };
  virtual std::vector<double> extract_coefficients() const override {
    return {1.0};
  }

private:
  const libMesh::Elem &elem_;
  const unsigned int order_;
  virtual std::vector<double> bases_norms_sq() const override;
};
} // namespace sleddog
#endif
