
#include <string>
#include <filesystem>
#include <unordered_map>
#include <iostream>

#include "ExodusReader.h"


#include "libmesh/mesh.h"
#include "libmesh/exodusII_io.h"
#include "libmesh/equation_systems.h"
#include "libmesh/elem.h"

int main(int argc, char** argv) {


    const std::filesystem::path mesh_file = std::filesystem::current_path()/std::filesystem::path("../test_files/openmc_out.e");

    libMesh::LibMeshInit init(argc, argv);
    const libMesh::Parallel::Communicator& comm =  init.comm();
    sleddog::Mesh mesh (comm, mesh_file);

    if (mesh.has_variable("heat_source"))
        mesh.load_variable("heat_source", 10);

    for (const auto & element : mesh.mesh().active_local_element_ptr_range())
        std::cout<< "\nheat source value for "
                    "element "<< mesh.value("heat_source", element);


    return 0;
}