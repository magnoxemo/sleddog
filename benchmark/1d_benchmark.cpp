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

// dog includes

#include "ChainFile.h"
#include "Reactions.h"
#include "FunctionalExpand.h"
#include "FunctionalExpansionElementObject.h"



namespace sleddog {

    void keep_only_reactions(std::vector<std::string> reaction_names,
        std::vector<Reaction>& nuclide_reactions) {

        std::vector<Reaction> new_reactions;
        for (const auto reaction:nuclide_reactions) {
            if ((std::find(reaction_names.begin(), reaction_names.end(), reaction.type)) !=reaction_names.end()) {
                new_reactions.push_back(reaction);
            }
        }

        nuclide_reactions = new_reactions;
    }

    // helper elf for filling out the variable data in an element
    // I will implement that later
    void fill_dof();
}

// this is going to be a simple 1D transmutation
// problem where 1D iron bar is irradiated
int main(int argc, char* argv[]) {

    libMesh::LibMeshInit init(argc, argv);
    const std::filesystem::path chain_file_path = argv[1];

    libMesh::Mesh mesh(init.comm());


    sleddog::ChainFile chain_file(chain_file_path);
    const std::set<std::string> iron_isotopes = {"Fe56"};


    libMesh::MeshTools::Generation::build_line(mesh, 10, 0.0, 5.0, libMesh::EDGE2);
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

    auto reactions = &chain_file.nuclides()["Fe56"].reactions;
    sleddog::keep_only_reactions({"(n,gamma)", "(n,2n)"}, *reactions);

    for (const auto[isotope, var_index] : std::ranges::views::zip(chain_file.nuclides(), variable_index)) {
        std::cout<<"added variable index = "<< var_index <<" for isotope "<< isotope.first<<"\n";
    }


    // okay now that we have the variable added to the system we need to fix the reaction rates.
    // this benchmark is going to be a method of manufactured solution proof. so we are going to make
    // up the spatial reaction which in a real scenario will come as a form of FET tally from  OpenMC or any MC code
    // FET is local and defined on mesh elements.


    const auto number_of_mesh_elements = mesh.n_active_elem(); // In a scenario we do adaptive mesh refinement

    std::vector<sleddog::FunctionalExpansionElementObject<sleddog::LegendreBasis>> reaction_rate_fet_objects;
    reaction_rate_fet_objects.reserve(number_of_mesh_elements);
    for (const auto elem:mesh.active_element_ptr_range()) {
        std::vector<double> co_efficients={1, 0};
         reaction_rate_fet_objects.push_back(
             sleddog::FunctionalExpansionElementObject<sleddog::LegendreBasis>(*elem, 1, co_efficients)
             );

    }

    return 0;
}