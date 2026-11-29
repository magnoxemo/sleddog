#include <cmath>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

#include <libmesh/libmesh.h>

#include "FunctionalExpand.h"

namespace {

int n_failures = 0;

void check_near(double actual, double expected, double tol,
                const std::string &what) {
  if (std::abs(actual - expected) <= tol)
    return;
  n_failures++;
  std::cerr << "FAILED: " << what << " (expected " << expected << ", got "
            << actual << ")\n";
}

// the basis {1, x} on [-1, 1]
class LinearBasis : public sleddog::FuncExpandBasis {
public:
  sleddog::JankTensor
  triple_prod_int(const sleddog::FuncExpandBasis &b,
                  const sleddog::FuncExpandBasis &c) const override {
    return sleddog::FuncExpandBasis::triple_prod_int(b, c);
  }
  std::vector<double> evaluate_bases(libMesh::Point point) const override {
    return {1.0, point(0)};
  }
  std::tuple<double, double> basis_limits() const override { return {-1, 1}; }
  unsigned int n_dofs() const override { return 2; }
};

void test_tensor_storage() {
  sleddog::JankTensor tensor(2, 3, 4);
  for (unsigned int i = 0; i < 2; i++)
    for (unsigned int j = 0; j < 3; j++)
      for (unsigned int k = 0; k < 4; k++)
        tensor.set(i, j, k, 100 * i + 10 * j + k);

  for (unsigned int i = 0; i < 2; i++)
    for (unsigned int j = 0; j < 3; j++)
      for (unsigned int k = 0; k < 4; k++)
        check_near(tensor.get(i, j, k), 100 * i + 10 * j + k, 0.0,
                   "tensor storage");
}

void test_evaluate() {
  const LinearBasis basis;
  // 1.5 + 2.5 * 0.5
  check_near(basis.evaluate(libMesh::Point(0.5), {1.5, 2.5}), 2.75, 1e-12,
             "evaluate expansion");
}

void test_triple_product() {
  const LinearBasis basis;
  const auto tensor = basis.triple_prod_int(basis, basis);
  for (unsigned int i = 0; i < 2; i++)
    for (unsigned int j = 0; j < 2; j++)
      for (unsigned int k = 0; k < 2; k++) {
        // integral of x^power over [-1, 1]
        const unsigned int power = i + j + k;
        const double exact = power % 2 ? 0.0 : 2.0 / (power + 1);
        check_near(tensor.get(i, j, k), exact, 1e-3,
                   "triple product " + std::to_string(i) + std::to_string(j) +
                       std::to_string(k));
      }
}

} // namespace

int main(int argc, char **argv) {
  libMesh::LibMeshInit init(argc, argv);

  test_tensor_storage();
  test_evaluate();
  test_triple_product();

  if (n_failures == 0)
    std::cout << "all functional expansion tests passed\n";
  return n_failures == 0 ? 0 : 1;
}
