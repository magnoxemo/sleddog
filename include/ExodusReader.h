#ifndef SLEDDOG_EXODUSREADER_H
#define SLEDDOG_EXODUSREADER_H

#include <string>
#include <unordered_map>
#include <vector>

// libMesh includes
#include "libmesh/exodusII_io.h"
#include "libmesh/mesh.h"

namespace sleddog {


class Mesh {
public:
  Mesh(const libMesh::Parallel::Communicator &comm,
       const std::string &exodus_file);
  ~Mesh()=default;

  const std::vector<std::string> &variable_names() const {
    return _file_var_names;
  }
  bool has_variable(const std::string &name) const;
  int n_timesteps();

  void load_variable(const std::string &name, unsigned int timestep = 1);
  bool is_loaded(const std::string &name) const;

  const libMesh::Elem *elem(libMesh::dof_id_type id) const;
  libMesh::subdomain_id_type block(libMesh::dof_id_type id) const;
  double volume(libMesh::dof_id_type id) const;

  double value(const std::string &var, const libMesh::Elem* element) const;
  double value(const std::string &var, const libMesh::Elem &element) const;
  double value(const std::string &var, libMesh::dof_id_type elem_id) const;

  const libMesh::Mesh &mesh() const { return _mesh; }

private:
  libMesh::Mesh _mesh;
  libMesh::ExodusII_IO _io;
  std::vector<std::string> _file_var_names;
  std::unordered_map<std::string,
                     std::unordered_map<libMesh::dof_id_type, double>>
      _fields;
};

} // namespace sleddog

#endif // SLEDDOG_EXODUSREADER_H
