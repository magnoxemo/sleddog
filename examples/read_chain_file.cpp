#include <iostream>

#include "ChainFile.h"

int main(int argc, char* argv[]) {

    const std::filesystem::path chain_file_path = argv[1];

    // if (!std::filesystem::exists(chain_file_path)) {
    //     std::cerr << "Chain file doesn't exists: "<< std::endl;
    //     return 1;
    // }
    //
    // pugi::xml_document doc;
    // pugi::xml_parse_result result = doc.load_file("chain_casl_pwr.xml");
    //
    // // first initial checking if I can check if there is a node or not
    // pugi::xml_node header_node = doc.child("depletion_chain");
    // if (header_node) {
    //     std::cout<<"depletion node exits\n";
    //
    //     for (pugi::xml_node dep_node : header_node.children()) {
    //         std::cout<<dep_node.attribute("name").as_string()
    //         <<" "<<dep_node.attribute("reactions").as_string()<<std::endl;
    //
    //     }
    // }
    sleddog::ChainFile chain_file(chain_file_path);
    const std::set<std::string> tracking_isotopes = {
        "B10", "B11", "O16"
    };

    chain_file.build(tracking_isotopes);

    // now I can check if the build method has worked or not by querying the hash map
    const auto b10_isotope = chain_file.nuclide("B10");

    std::cout<< "isotope name : "<< b10_isotope.name<<std::endl;
    std::cout<< "Number of possible reactions: " << b10_isotope.reactions.size()<< std::endl;

    auto print_reactions =[& b10_isotope]() {
        std::cout<< " possible reactions : \n";
        for (const auto& reaction : b10_isotope.reactions) {
            std::cout<<"    "<<reaction.type<<" target: "<< reaction.target<< std::endl;

        }
    };

    print_reactions();


}