#ifndef SLEDDOG_EXODUSREADER_H
#define SLEDDOG_EXODUSREADER_H
#include <memory>
#include <string>


#include "libmesh/equation_systems.h"
#include "libmesh/mesh.h"



class Mesh {
    public:
    Mesh();
    Mesh(libMesh::Mesh *mesh);
    ~Mesh();

    void loadMesh(std::string filename);

    const libMesh::Mesh& getMesh()const {
        return *_mesh;
    }
    private:
    void prepareMetaData();
    std::unique_ptr<libMesh::Mesh> _mesh;

};

#endif //SLEDDOG_EXODUSREADER_H
