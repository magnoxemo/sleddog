#include <vector>
#include <iostream>
#include <filesystem>
#include <algorithm>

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
}
// this is going to be a simple 1D transmutation
// problem where 1D iron bar is irradiated
int main(int argc, char* argv[]) {

    // libMesh::LibMeshInit init(argc, argv);
    const std::filesystem::path chain_file_path = argv[1];
    //
    // libMesh::Mesh mesh(init.comm());
    //
    // libMesh::MeshTools::Generation::build_line(mesh, 10, 0.0, 5.0, libMesh::EDGE2);
    // libMesh::EquationSystems equation_system(mesh);
    // auto & system = equation_system.add_system<libMesh::LinearImplicitSystem>("sled_dog_depletion_problem");


    // now let's figure out which isotopes we need to track
    // and build the tree from the chain file

    sleddog::ChainFile chain_file(chain_file_path);
    const std::set<std::string> iron_isotopes = {"Fe56","Fe57" };


    chain_file.build(iron_isotopes);

    // since it is a simple benchmark problem we will only track one type of
    // reaction rate for all isotopes with no branching. In this test problem
    // we will transmute Fe56 only which's final product will be Fe57.
    // Fe56 has a bunch of other transmutation reactions as well but we will
    // ignore those for now. In other word i will have to edit the nuclide object.

    sleddog::keep_only_reactions({"(n,gamma)", "(n,2n)"}, chain_file.nuclides()["Fe56"].reactions);

    std::cout<<"==================================\n";

    // Fe56.reactions = std::vector<sleddog::Reaction>({n_gamma});

    for (const auto reaction:chain_file.nuclides()["Fe56"].reactions)
        std::cout<<reaction.type<<std::endl;


    return 0;
}