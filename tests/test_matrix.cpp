#include <cmath>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

#include "libmesh/edge_edge2.h"
#include "libmesh/mesh.h"
#include "libmesh/node.h"
#include <libmesh/libmesh.h>

#include "FunctionalExpand.h"
#include "OdeSolver.h"
#include "Reactions.h"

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

sleddog::Nuclide get_unobtanium() {
  sleddog::Nuclide unobtanium;
  unobtanium.name = "Un-100";
  unobtanium.Z = 69;
  unobtanium.A = 100;
  unobtanium.half_life = 5.0;
  return unobtanium;
}

sleddog::Nuclide get_footanium() {
  sleddog::Nuclide footanium;
  footanium.name = "Fo-300";
  footanium.Z = 42;
  footanium.A = 300;
  return footanium;
}

sleddog::Reaction get_foo_reaction() {
  sleddog::Reaction foo_capture;
  foo_capture.type = "(n, gamma)";
  foo_capture.target = "Fo-300";
  foo_capture.Q = 1e6;
  return foo_capture;
}

sleddog::Reaction get_foo2_reaction() {
  sleddog::Reaction foo_capture;
  foo_capture.type = "(n, gamma)";
  foo_capture.target = "Fo-302";
  foo_capture.Q = 1e6;
  return foo_capture;
}

class DummySolver : public sleddog::OdeSolver {
public:
  using OdeSolver::OdeSolver;
  virtual void solve(double dt) override {}
};

void test_single_decay(libMesh::LibMeshInit &init) {
  auto unobtanium = get_unobtanium();
  double lambda_gold = std::log(2.0) / 5.0;
  check_near(unobtanium.get_lambda(), lambda_gold, 1e-6, "lambda");
  sleddog::NucMap nuc_map;

  using namespace libMesh;

  Mesh mesh(init.comm(), 1);
  mesh.add_point(Point(0.0), 0); // node ids 0 and 1
  mesh.add_point(Point(1.0), 1);

  Elem *edge = mesh.add_elem(Elem::build(EDGE2));
  Elem &edge_ref = *edge;
  edge->set_node(0, mesh.node_ptr(0));
  edge->set_node(1, mesh.node_ptr(1));
  mesh.prepare_for_use();
  nuc_map.emplace(unobtanium,
                  std::make_unique<sleddog::LegendreBasis>(edge_ref, 0));

  Mesh mesh2(init.comm(), 1);
  mesh2.add_point(Point(0.0), 0); // node ids 0 and 1
  mesh2.add_point(Point(1.0), 1);
  Elem *edge2 = mesh2.add_elem(Elem::build(EDGE2));
  Elem &edge2_ref = *edge;
  edge2->set_node(0, mesh.node_ptr(0));
  edge2->set_node(1, mesh.node_ptr(1));
  mesh.prepare_for_use();
  std::unordered_map<sleddog::Reaction,
                     std::unique_ptr<sleddog::FuncExpandBasis>>
      reac_map;
  reac_map.emplace(get_foo_reaction(),
                   std::make_unique<sleddog::LegendreBasis>(edge2_ref, 0));
  auto dummy = DummySolver(std::move(nuc_map), reac_map);
  const auto &matrices = dummy.get_transmute_matrices();
  check_near(static_cast<double>(matrices.size()), 1.0, 1e-8,
             "Size of matrices vector.");
  const auto &matrix = matrices[0];
  check_near(static_cast<double>(matrix.rows()), 1.0, 1e-8, "matrix rows.");
  check_near(static_cast<double>(matrix.cols()), 1.0, 1e-8, "matrix rows.");
  check_near(matrix(0, 0), -2.0 * lambda_gold, 1e-6,
             "decay constant in the matrix.");
}

void test_single_decay_two_nuc(libMesh::LibMeshInit &init) {
  auto unobtanium = get_unobtanium();
  auto footanium = get_footanium();
  double lambda_gold = std::log(2.0) / 5.0;
  sleddog::NucMap nuc_map;

  using namespace libMesh;

  Mesh mesh(init.comm(), 1);
  mesh.add_point(Point(0.0), 0); // node ids 0 and 1
  mesh.add_point(Point(1.0), 1);

  Elem *edge = mesh.add_elem(Elem::build(EDGE2));
  Elem &edge_ref = *edge;
  edge->set_node(0, mesh.node_ptr(0));
  edge->set_node(1, mesh.node_ptr(1));
  mesh.prepare_for_use();
  nuc_map.emplace(unobtanium,
                  std::make_unique<sleddog::LegendreBasis>(edge_ref, 0));
  nuc_map.emplace(footanium,
                  std::make_unique<sleddog::LegendreBasis>(edge_ref, 0));

  Mesh mesh2(init.comm(), 1);
  mesh2.add_point(Point(0.0), 0); // node ids 0 and 1
  mesh2.add_point(Point(1.0), 1);
  Elem *edge2 = mesh2.add_elem(Elem::build(EDGE2));
  Elem &edge2_ref = *edge;
  edge2->set_node(0, mesh.node_ptr(0));
  edge2->set_node(1, mesh.node_ptr(1));
  mesh.prepare_for_use();
  std::unordered_map<sleddog::Reaction,
                     std::unique_ptr<sleddog::FuncExpandBasis>>
      reac_map;
  reac_map.emplace(get_foo2_reaction(),
                   std::make_unique<sleddog::LegendreBasis>(edge2_ref, 0));
  auto dummy = DummySolver(std::move(nuc_map), reac_map);
  const auto &matrices = dummy.get_transmute_matrices();
  check_near(static_cast<double>(matrices.size()), 1.0, 1e-8,
             "Size of matrices vector.");
  const auto &matrix = matrices[0];
  check_near(static_cast<double>(matrix.rows()), 2.0, 1e-8, "matrix rows.");
  check_near(static_cast<double>(matrix.cols()), 2.0, 1e-8, "matrix rows.");
  check_near(matrix(0, 0), -2.0 * lambda_gold, 1e-6,
             "decay constant in the matrix.");
  check_near(matrix(1, 0), 2.0 * lambda_gold, 1e-6,
             "decay constant in the matrix.");
}
} // namespace

int main(int argc, char **argv) {
  libMesh::LibMeshInit init(argc, argv);

  test_single_decay(init);

  if (n_failures == 0)
    std::cout << "all transmutation tests passed\n";
  return n_failures == 0 ? 0 : 1;
}
