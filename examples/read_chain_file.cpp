#include <string>
#include <filesystem>
#include <iostream>

#include "pugixml.hpp"

#include "Reactions.h"


int main(int argc, char* argv[]) {

    char* chain_file_path = argv[1];

    if (!std::filesystem::exists(chain_file_path)) {
        std::cerr << "Chain file doesn't exists: "<< std::endl;
        return 1;
    }

    pugi::xml_document doc;
    pugi::xml_parse_result result = doc.load_file("chain_casl_pwr.xml");

    // first initial checking if I can check if there is a node or not
    pugi::xml_node header_node = doc.child("depletion_chain");
    if (header_node) {
        std::cout<<"depletion node exits\n";

        for (pugi::xml_node dep_node : header_node.children()) {
            std::cout<<dep_node.attribute("name").as_string()
            <<" "<<dep_node.attribute("reactions").as_string()<<std::endl;

        }
    }

}