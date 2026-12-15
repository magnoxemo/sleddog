#include <cmath>
#include <fstream>

#include "libmesh/libmesh.h"
#include "libmesh/mesh.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/elem.h"
#include "libmesh/quadrature_gauss.h"

#include "ChainFile.h"
#include "CramSolver.h"
#include "ExpansionElem.h"

constexpr double r0 = 2e-3,
constexpr double bar_length = 5.0;
constexpr double dt = 10.0;
constexpr unsigned int n_elements = 8;
constexpr unsigned int order = 5;
constexpr unsigned int n_steps = 10;
constexpr unsigned int samples = 20;

double rate(double x) { return r0 * (1.0 + 0.5 * std::sin(2.0 * M_PI * x / bar_length)); }

int main(int argc, char *argv[]) {
    libMesh::LibMeshInit init(argc, argv);
    sleddog::ChainFile chain(argv[1]);
    chain.build({"Fe56", "Fe57"});
    chain.nuclides()["Fe56"].retain_reaction_types({"(n,gamma)"});
    chain.nuclides()["Fe57"].retain_reaction_types({});
    for (const auto &[name, A] : {std::pair{"Fe56", 56u}, std::pair{"Fe57", 57u}}) {
        chain.set_atomic_number(name, 26);
        chain.set_mass_number(name, A);   // sorted by (Z, A): Fe56 first, then Fe57
    }
    const auto &fe56 = chain.nuclides().at("Fe56");
    const auto &fe57 = chain.nuclides().at("Fe57");

    libMesh::Mesh mesh(init.comm());
    libMesh::MeshTools::Generation::build_line(mesh, n_elements, 0.0, bar_length, libMesh::EDGE2);
    libMesh::QGauss rule(1, static_cast<libMesh::Order>(31));
    rule.init(libMesh::EDGE2);

    std::ofstream csv(argv[2]);
    csv.precision(15);
    csv << "t,element,x,Fe56,Fe57\n";

    unsigned int e = 0;
    for (const auto elem : mesh.active_element_ptr_range()) {
        const double left = (*elem->node_ptr(0))(0), right = (*elem->node_ptr(1))(0);
        const double center = 0.5 * (left + right), half = 0.5 * (right - left);
        const sleddog::LegendreBasis basis(*elem, order);

        // Legendre projection of the rate
        std::vector<double> coeffs(order + 1, 0.0);
        for (unsigned int q = 0; q < rule.n_points(); ++q) {
            const double xi = rule.qp(q)(0);
            const auto modes = basis.evaluate_bases(libMesh::Point(xi));
            for (unsigned int k = 0; k <= order; ++k)
                coeffs[k] += 0.5 * (2.0 * k + 1.0) * rule.w(q) * rate(center + half * xi) * modes[k];
        }

        sleddog::NucMap nuclides;
        nuclides.emplace(fe56, std::make_unique<sleddog::LegendreBasis>(*elem, order));
        nuclides.emplace(fe57, std::make_unique<sleddog::LegendreBasis>(*elem, order));
        std::unordered_map<sleddog::Reaction, std::unique_ptr<sleddog::FuncExpandBasis>> rates;
        for (const auto &reaction : fe56.reactions)
            rates.emplace(reaction, std::make_unique<sleddog::ExpansionElem<sleddog::LegendreBasis>>(*elem, order, coeffs));

        Eigen::VectorXd n0 = Eigen::VectorXd::Zero(2 * (order + 1));
        n0(0) = 1.0;
        sleddog::CramSolver solver(std::move(nuclides), rates, {n0}, sleddog::CramOrder::Order48);

        for (unsigned int step = 0; step <= n_steps; ++step) {
            if (step > 0)
                solver.solve(dt);

            const auto &state = solver.get_states()[0];
            const std::vector<double> c56(state.data(), state.data() + order + 1);
            const std::vector<double> c57(state.data() + order + 1, state.data() + 2 * (order + 1));
            for (unsigned int k = 0; k <= samples; ++k) {
                const double xi = -1.0 + 2.0 * k / samples;
                csv << step * dt << "," << e << "," << center + half * xi << ","
                    << basis.evaluate(libMesh::Point(xi), c56) << ","
                    << basis.evaluate(libMesh::Point(xi), c57) << "\n";
            }
        }
        ++e;
    }
    return 0;
}
