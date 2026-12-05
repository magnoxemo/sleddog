#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "CramSolver.h"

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

// stiff chain 0 -> 1 -> 2 with decay constants a and b
constexpr double a = 1e-1;
constexpr double b = 1e-6;

Eigen::SparseMatrix<double> chain_matrix() {
  Eigen::SparseMatrix<double> A(3, 3);
  A.insert(0, 0) = -a;
  A.insert(1, 0) = a;
  A.insert(1, 1) = -b;
  A.insert(2, 1) = b;
  A.makeCompressed();
  return A;
}

// analytic Bateman solution starting from pure nuclide 0
Eigen::Vector3d chain_exact(double t) {
  const double n0 = std::exp(-a * t);
  const double n1 = a / (b - a) * (std::exp(-a * t) - std::exp(-b * t));
  return {n0, n1, 1.0 - n0 - n1};
}

void check_chain(const Eigen::VectorXd &y, double t, const std::string &what) {
  const Eigen::Vector3d exact = chain_exact(t);
  for (int i = 0; i < 3; i++)
    check_near(y(i), exact(i), 1e-12, what);
}

void test_scalar_decay(sleddog::CramOrder order) {
  for (double x : {0.0, 1e-8, 1e-3, 0.1, 1.0, 5.0, 30.0, 1e3, 1e6, 1e12}) {
    Eigen::SparseMatrix<double> A(1, 1);
    A.insert(0, 0) = -x;
    const auto y = sleddog::cram(A, Eigen::VectorXd::Ones(1), 1.0, order);
    check_near(y(0), std::exp(-x), 1e-12, "scalar decay");
  }
}

void test_chain(sleddog::CramOrder order) {
  const Eigen::Vector3d n0(1, 0, 0);
  for (unsigned int substeps : {1u, 4u})
    check_chain(sleddog::cram(chain_matrix(), n0, 100.0, order, substeps),
                100.0, "decay chain");
}

void test_solver() {
  const Eigen::VectorXd n0 = Eigen::Vector3d(1, 0, 0);
  sleddog::CramSolver solver({}, {chain_matrix(), chain_matrix()},
                             {n0, 2.0 * n0});
  // 100 is not a multiple of 30: the last step must be shortened
  solver.solve_to_t(30.0, 100.0);
  check_near(solver.get_time(), 100.0, 1e-12, "solver time");
  check_chain(solver.get_states()[0], 100.0, "solver system 0");
  check_chain(solver.get_states()[1] / 2.0, 100.0, "solver system 1");
}

} // namespace

int main() {
  for (auto order :
       {sleddog::CramOrder::Order16, sleddog::CramOrder::Order48}) {
    test_scalar_decay(order);
    test_chain(order);
  }
  test_solver();

  if (n_failures > 0) {
    std::cerr << n_failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all CRAM tests passed\n";
  return 0;
}
