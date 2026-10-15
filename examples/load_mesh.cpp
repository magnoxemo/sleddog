
#include <string>
#include <filesystem>
#include <unordered_map>
#include <iostream>

#include "libmesh/mesh.h"
#include "libmesh/exodusII_io.h"
#include "libmesh/equation_systems.h"
#include "libmesh/elem.h"

int main(int argc, char** argv) {


    const std::filesystem::path mesh_file = std::filesystem::current_path()/std::filesystem::path("../test_files/openmc_out.e");

    libMesh::LibMeshInit init(argc, argv);
    libMesh::Mesh mesh (init.comm());
    libMesh::ExodusII_IO importer(mesh);

    const std::string variable_name = "heat_source";
    const unsigned int time_step = 20;

   // first I need to check if the mesh file exists or not
    if (std::filesystem::exists(mesh_file)) {
        std::cout<<" file system exists\n";
        importer.read(mesh_file);
    }
    else
        return  1;

    // now let's read the solution data
    // std::unordered_map<unsigned int, double> element_to_solution_map;
    std::map<unsigned int, double> solution_map;
    importer.read_elemental_variable(variable_name, time_step, solution_map);

    for (auto sl : solution_map) {
        const auto elem_ptr = mesh.elem_ptr(sl.first);
        // if (elem_ptr != nullptr) {
        //     std::cout<<"element id "<<elem_ptr->id() << "map index "<<sl.first;
        // }
        std::cout<<sl.first<<" "<<sl.second<<"\n";
    }


    return 0;
}