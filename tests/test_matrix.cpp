#include <cmath>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

#include <libmesh/libmesh.h>
#include "libmesh/mesh.h"
#include "libmesh/edge_edge2.h"
#include "libmesh/node.h"

#include "Reactions.h"
#include "OdeSolver.h"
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

sleddog::Nuclide get_unobtanium() {
    sleddog::Nuclide unobtanium;
    unobtanium.name = "Un-100";
    unobtanium.Z = 69;
    unobtanium.A = 100; 
    unobtanium.half_life = 5.0;
    return unobtanium;
}

class DummySolver: public sleddog::OdeSolver {
public:
    using OdeSolver::OdeSolver;
    virtual void solve(double dt) override {}
};

void test_single_decay(libMesh::LibMeshInit& init) {
    auto unobtanium = get_unobtanium();
    double lambda_gold = std::log(2.0) / 5.0;
    check_near(unobtanium.get_lambda(), lambda_gold, 1e-6, "lambda");
    sleddog::NucMap nuc_map;

    using namespace libMesh;

    Mesh mesh(init.comm(), 1);
    mesh.add_point(Point(0.0), 0);              // node ids 0 and 1
    mesh.add_point(Point(1.0), 1);

    Elem* edge = mesh.add_elem(Elem::build(EDGE2));
    Elem& edge_ref = *edge;
    edge->set_node(0, mesh.node_ptr(0));
    edge->set_node(1, mesh.node_ptr(1));
    mesh.prepare_for_use();
    nuc_map.emplace(unobtanium, std::make_unique<sleddog::LegendreBasis>(edge_ref, 0));
    std::unordered_map<sleddog::Reaction, std::unique_ptr<sleddog::FuncExpandBasis>> reac_map;
    auto dummy = DummySolver(std::move(nuc_map), reac_map);
    const auto& matrices = dummy.get_transmute_matrices();
}
}

int main(int argc, char **argv) {
  libMesh::LibMeshInit init(argc, argv);

  test_single_decay(init);

  if (n_failures == 0)
    std::cout << "all transmutation tests passed\n";
  return n_failures == 0 ? 0 : 1;
}
