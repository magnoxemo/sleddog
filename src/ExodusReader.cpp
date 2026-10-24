#include "ExodusReader.h"

#include <algorithm>
#include <map>
#include <stdexcept>

#include "libmesh/elem.h"

namespace sleddog {

Mesh::Mesh(const libMesh::Parallel::Communicator &comm,
           const std::string &exodus_file)
    : _mesh(comm), _io(_mesh) {

  // element ids must stay as they are in the file, and read_elemental_variable
  // must be called before any renumbering
  _mesh.allow_renumbering(false);
  _io.read(exodus_file);
  _mesh.prepare_for_use();

  _file_var_names = _io.get_elem_var_names();
}

bool Mesh::has_variable(const std::string &name) const {
  return std::find(_file_var_names.begin(), _file_var_names.end(), name) !=
         _file_var_names.end();
}

int Mesh::n_timesteps() { return _io.get_num_time_steps(); }

void Mesh::load_variable(const std::string &name, unsigned int timestep) {
  if (!has_variable(name))
    throw std::out_of_range("sleddog::Mesh: no elemental variable '" + name +
                            "' in the file");

  std::map<unsigned int, libMesh::Real> raw;
  _io.read_elemental_variable(name, timestep, raw);

  // libMesh keys the map by the top parent's unique_id()
  // not the element id. After asking if there is any work around
  // this in the moose slack I didn't get any answer. So going brute force here

  auto &field = _fields[name];
  field.clear();
  field.reserve(raw.size());
  for (const auto *e : _mesh.element_ptr_range()) {
    const auto it = raw.find(e->top_parent()->unique_id());
    if (it != raw.end())
      field[e->id()] = it->second;
  }
}

bool Mesh::is_loaded(const std::string &name) const {
  return _fields.count(name) > 0;
}

const libMesh::Elem *Mesh::elem(libMesh::dof_id_type id) const {
  const auto e = _mesh.query_elem_ptr(id);
  if (e == nullptr)
    throw std::out_of_range("sleddog::Mesh: unknown element " +
                            std::to_string(id));
  return e;
}

libMesh::subdomain_id_type Mesh::block(libMesh::dof_id_type id) const {
  return elem(id)->subdomain_id();
}

double Mesh::volume(libMesh::dof_id_type id) const {
  return elem(id)->volume();
}

double Mesh::value(const std::string &var, libMesh::dof_id_type elem_id) const {
  const auto field = _fields.find(var);
  if (field == _fields.end())
    throw std::out_of_range("sleddog::Mesh: variable '" + var +
                            "' is not loaded");

  const auto it = field->second.find(elem_id);
  if (it == field->second.end())
    throw std::out_of_range("sleddog::Mesh: no value of '" + var +
                            "' for element " + std::to_string(elem_id));
  return it->second;
}

double Mesh::value(const std::string &var, const libMesh::Elem &element) const {
  return value(var, element.id());
}

double Mesh::value(const std::string &var, const libMesh::Elem* element) const {
  return value(var, element->id());
}


} // namespace sleddog
