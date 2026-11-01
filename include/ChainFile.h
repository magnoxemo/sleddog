#ifndef SLEDDOG_CHAIN_FILE_H
#define SLEDDOG_CHAIN_FILE_H

#include "pugixml.hpp"

namespace sleddog {

  class ChainFile {
  public:
    ChainFile(const std::string &filename);
    ~ChainFile() = default;

    void process_chain_file();

  private:
    pugi::xml_document _doc;
  };

} // namespace sleddog

#endif // SLEDDOG_CHAIN_FILE_H
