#ifndef SLEDDOG_CHAIN_FILE_H
#define SLEDDOG_CHAIN_FILE_H

#include <filesystem>
#include <set>
#include <string>
#include <unordered_map>

#include "pugixml.hpp"

#include "Reactions.h"

namespace sleddog {

  class ChainFile {
  public:
    // Loads and parses the XML
    ChainFile(const std::filesystem::path &file);

    // Build the nuclide graph. The default is gonna
    // be tracking every nuclide on the chain file
    void build(const std::set<std::string> &tracked = {});

    bool has(const std::string &name) const;

    // getter method nuclide from the hash map
    const Nuclide &nuclide(const std::string &name) const;

    const std::unordered_map<std::string, Nuclide> & nuclides() const {
      return _nuclides;
    }

    std::unordered_map<std::string, Nuclide> & nuclides() {
      return this->_nuclides;
    }

    void set_mass_number(std::string nuclide_name,unsigned int A ) {
      // first check if the isotope actually lives in the tree
      if (this->_nuclides.find(nuclide_name)!=this->_nuclides.end())
        this->_nuclides[nuclide_name].A = A;
      else {
        throw std::invalid_argument( nuclide_name + " does not exist!");
      }
    }

    void set_atomic_number(std::string nuclide_name,unsigned int Z ) {
      // first check if the isotope actually lives in the tree
      if (this->_nuclides.find(nuclide_name)!=this->_nuclides.end())
        this->_nuclides[nuclide_name].Z = Z;
      else {
        throw std::invalid_argument( nuclide_name + " does not exist!");
      }
    }

  private:
    static Nuclide parse_nuclide(const pugi::xml_node &node);

    pugi::xml_document _doc;

    // I think a hash map will make the most sense for now.
    // we can query by the "nuclide_name" to get the nuclide struct
    // not sure if that's the best idea for gpu off loading but I will
    // try not to think about that for now
    std::unordered_map<std::string, Nuclide> _nuclides;
  };

} // namespace sleddog

#endif // SLEDDOG_CHAIN_FILE_H
