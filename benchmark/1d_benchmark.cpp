#include <vector>
#include <iostream>

#include "libmesh/libmesh.h"
#include "libmesh/mesh.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/elem.h"
#include "libmesh/equation_systems.h"
#include "libmesh/dof_map.h"
#include "libmesh/linear_implicit_system.h"
#include "libmesh/system.h"
#include "libmesh/numeric_vector.h"


// this is going to be a simple 1D transmutation
// problem where 1D iron bar is irradiated
int main(int argc, char* argv[]) {

    libMesh::LibMeshInit init(argc, argv);
    libMesh::Mesh mesh(init.comm());

    libMesh::MeshTools::Generation::build_line(mesh, 10, 0.0, 5.0, libMesh::EDGE2);
    libMesh::EquationSystems equation_system(mesh);

    auto & system = equation_system.add_system<libMesh::LinearImplicitSystem>("Iron");
    unsigned int u_var = system.add_variable("u", libMesh::FIRST, libMesh::LAGRANGE);

    libMesh::DofMap &dof_map = system.get_dof_map();
    std::vector<libMesh::dof_id_type> dof_indices;

    for (const auto &elem : mesh.element_ptr_range()) {
        std::cout<< elem->id()<<" ";
    }
    //
    // system.solution->close();

    return 0;
}