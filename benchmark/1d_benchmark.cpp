#include <vector>
#include <iostream>
#include <filesystem>
#include <algorithm>
#include <ranges>


#include "libmesh/libmesh.h"
#include "libmesh/mesh.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/elem.h"
#include "libmesh/equation_systems.h"
#include "libmesh/dof_map.h"
#include "libmesh/linear_implicit_system.h"
#include "libmesh/system.h"
#include "libmesh/numeric_vector.h"
#include "libmesh/quadrature_gauss.h"


// dog includes

#include "ChainFile.h"
#include "Reactions.h"
#include "FunctionalExpand.h"
#include "ExpansionElem.h"
#include "CramSolver.h"
#include <cmath>
#include <fstream>
#include <chrono>
#include <cstdlib>

constexpr double r0 = 2e-3;       // 1/s
constexpr double bar_length = 5.0;
constexpr double N0 = 1.0;
constexpr double end_time = 100.0;

// manufactured reaction rate, continuous across the whole bar
// this is what we will play with
double rate(double x) {
    return r0 * (1.0 + 0.5 * std::sin(2.0 * M_PI * x / bar_length));
}

// exact solution of dN/dt = -n_reactions * r(x) * N with N(x,0) = N0
double analytic(double x, double n_reactions) {
    return N0 * std::exp(-n_reactions * rate(x) * end_time);
}

// project the rate onto the Legendre basis of an element
// I was thinking a more flexible way to test arbitrary reaction rate distribution
// and controlling it with expansion coefficients directly not the best
// idea. I am taking the midling ground of calculating it by myself.
sleddog::ExpansionElem<sleddog::LegendreBasis>
project_rate(libMesh::Elem &elem, unsigned int order) {
    const double x_center = 0.5 * ((*elem.node_ptr(0))(0) + (*elem.node_ptr(1))(0));
    const double half_width = 0.5 * ((*elem.node_ptr(1))(0) - (*elem.node_ptr(0))(0));
    libMesh::QGauss rule(1, static_cast<libMesh::Order>(31));
    rule.init(libMesh::EDGE2);

    const sleddog::LegendreBasis basis(elem, order);
    std::vector<double> coefficients(order + 1, 0.0);
    for (unsigned int q = 0; q < rule.n_points(); ++q) {
        const double xi = rule.qp(q)(0);
        const auto modes = basis.evaluate_bases(libMesh::Point(xi));
        for (unsigned int k = 0; k <= order; ++k)
            coefficients[k] += 0.5 * (2.0 * k + 1.0) * rule.w(q) *
                               rate(x_center + half_width * xi) * modes[k];
    }
    return sleddog::ExpansionElem<sleddog::LegendreBasis>(elem, order, coefficients);
}

// helper elf for filling out the variable data in an element
// I will implement that later
void fill_dof();

// this is going to be a simple 1D transmutation
// problem where 1D iron bar is irradiated
int main(int argc, char* argv[]) {

    libMesh::LibMeshInit init(argc, argv);
    const std::filesystem::path chain_file_path = argv[1];

    // usage: one_d_iron chain.xml [n_elements=10] [expansion_order=5]
    // [cram_order=48] [csv=one_d_iron_solution.csv] [samples_per_element=5]
    const unsigned int n_elements = argc > 2 ? std::atoi(argv[2]) : 10;
    const unsigned int expansion_order = argc > 3 ? std::atoi(argv[3]) : 5;
    const sleddog::CramOrder cram_order =
        (argc > 4 && std::atoi(argv[4]) == 16) ? sleddog::CramOrder::Order16
                                                : sleddog::CramOrder::Order48;
    const std::string csv_name = argc > 5 ? argv[5] : "one_d_iron_solution.csv";
    const unsigned int samples_per_element = argc > 6 ? std::atoi(argv[6]) : 5;
    const bool sweep_mode = argc > 2;  // sweeps report errors instead of pass/fail

    libMesh::Mesh mesh(init.comm());


    sleddog::ChainFile chain_file(chain_file_path);
    const std::set<std::string> iron_isotopes = {"Fe56"};


    libMesh::MeshTools::Generation::build_line(mesh, n_elements, 0.0, 5.0, libMesh::EDGE2);
    libMesh::EquationSystems equation_system(mesh);
    auto & system = equation_system.add_system<libMesh::LinearImplicitSystem>("khazaduum_problem");


    // adding one variable per isotope. our isotope basis is local and
    // discontinuous at the element interface. We are evaluating the
    // basis at the quadrature point.

    // adding one variable per isotope
    std::vector<unsigned int > variable_index;
    for (auto isotope: iron_isotopes) {
        const auto var_index = system.add_variable(isotope+"_concentration",libMesh::SIXTH , libMesh::MONOMIAL);
        variable_index.push_back(var_index);
    }

    // I will need that later for storing the solution in the mesh later.
    // libMesh::DofMap & system = system.get_dof_map();


    // now let's figure out which isotopes we need to track
    // and build the tree from the chain file

    chain_file.build(iron_isotopes);

    // since it is a simple benchmark problem we will only track one type of
    // reaction rate for all isotopes with no branching. In this test problem
    // we will transmute Fe56 only which's final product will be Fe57.
    // Fe56 has a bunch of other transmutation reactions as well but we will
    // ignore those for now. In other word I will have to edit the nuclide object.

    chain_file.nuclides()["Fe56"].retain_reaction_types({"(n,gamma)", "(n,2n)"});

    // chain file does not have A and Z data. so we have to do that manually.
    chain_file.set_atomic_number("Fe56", 26);
    chain_file.set_mass_number("Fe56", 56);

    for (const auto[isotope, var_index] : std::ranges::views::zip(chain_file.nuclides(), variable_index)) {
        std::cout<<"added variable index = "<< var_index <<" for isotope "<< isotope.first<<"\n";
    }


    constexpr double dt = 10.0;

    const auto &fe56 = chain_file.nuclides().at("Fe56");
    const double n_reactions = static_cast<double>(fe56.reactions.size());


    // csv file writer
    std::ofstream csv(csv_name);
    csv.precision(15);
    csv << "x,rate,numerical,analytic,error\n";

    double max_error = 0.0;
    double l2_sq = 0.0, ref_sq = 0.0;   // for the relative L2 error
    double solve_seconds = 0.0;
    libMesh::QGauss l2_rule(1, static_cast<libMesh::Order>(31));
    l2_rule.init(libMesh::EDGE2);

    // things we could have done: off loading
    for (const auto elem : mesh.active_element_ptr_range()) {
        // an EDGE2 element maps the reference coordinate xi in [-1,1] to x
        const double x_left = (*elem->node_ptr(0))(0);
        const double x_right = (*elem->node_ptr(1))(0);
        const double x_center = 0.5 * (x_left + x_right);
        const double half_width = 0.5 * (x_right - x_left);

        const sleddog::LegendreBasis evaluator(*elem, expansion_order);
        const auto rate_expansion = project_rate(*elem, expansion_order);

        sleddog::NucMap nuclides;
        nuclides.emplace(fe56, std::make_unique<sleddog::LegendreBasis>(*elem, expansion_order));

        std::unordered_map<sleddog::Reaction, std::unique_ptr<sleddog::FuncExpandBasis>> rates;
        for (const auto &reaction : fe56.reactions)
            rates.emplace(reaction, std::make_unique<sleddog::ExpansionElem<sleddog::LegendreBasis>>(rate_expansion));

        // uniform initial concentration. we can play with it later.
        Eigen::VectorXd n_initial = Eigen::VectorXd::Zero(expansion_order + 1);

        n_initial(0) = N0;

        sleddog::CramSolver solver(std::move(nuclides), rates, {n_initial}, cram_order);
        const auto t_start = std::chrono::steady_clock::now();
        solver.solve_to_t(dt, end_time);
        solve_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();

        const std::vector<double> state(solver.get_states()[0].data(),
                                        solver.get_states()[0].data() + expansion_order + 1);

        // element L2 error by high order Gauss quadrature
        for (unsigned int q = 0; q < l2_rule.n_points(); ++q) {
            const double xi = l2_rule.qp(q)(0);
            const double diff = evaluator.evaluate(libMesh::Point(xi), state) -
                                analytic(x_center + half_width * xi, n_reactions);
            const double ref = analytic(x_center + half_width * xi, n_reactions);
            l2_sq += 0.5 * l2_rule.w(q) * half_width * 2.0 * diff * diff;
            ref_sq += 0.5 * l2_rule.w(q) * half_width * 2.0 * ref * ref;
        }
        for (unsigned int k = 0; k <= samples_per_element; ++k) {
            // the last sample of each element is the first sample of the next one, so only the
            // final element writes its right edge. That gives a clean check of continuity.
            const double xi = -1.0 + 2.0 * k / samples_per_element;
            const double x = x_center + half_width * xi;
            const double numerical = evaluator.evaluate(libMesh::Point(xi), state);
            const double error = std::abs(numerical - analytic(x, n_reactions));
            max_error = std::max(max_error, error);
            csv << x << "," << evaluator.evaluate(libMesh::Point(xi), rate_expansion.extract_coefficients()) << "," << numerical << "," << analytic(x, n_reactions) << "," << error << "\n";
        }
    }

    std::cout << "max error = " << max_error << "\n";
    std::cout << "RESULT n_elements=" << n_elements << " order=" << expansion_order
              << " cram=" << (cram_order == sleddog::CramOrder::Order16 ? 16 : 48)
              << " dofs=" << n_elements * (expansion_order + 1)
              << " max_error=" << max_error
              << " rel_l2=" << std::sqrt(l2_sq / ref_sq)
              << " solve_s=" << solve_seconds << "\n";
    if (sweep_mode) return 0;
    if (max_error > 1e-6) {
        std::cerr << "FAILED: benchmark error above tolerance\n";
        return 1;
    }
    std::cout << "PASSED\n";
    return 0;
}
