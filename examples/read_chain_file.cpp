#include <iostream>

#include "ChainFile.h"

int main(int argc, char* argv[]) {

    const std::filesystem::path chain_file_path = argv[1];
    sleddog::ChainFile chain_file(chain_file_path);
    const std::set<std::string> tracking_isotopes = {
        "B10", "B11", "O16"
    };

    chain_file.build(tracking_isotopes);

    // lamda functions are cool
    const auto print_reactions =[](const sleddog::Nuclide & nuclide) {
        std::cout<< "\nisotope name : "<< nuclide.name<<std::endl;
        std::cout<< "Number of possible reactions: " << nuclide.reactions.size()<< std::endl;
        std::cout<< " possible reactions : \n";
        for (const auto& reaction : nuclide.reactions) {
            std::cout<<"    "<<reaction.type<<" target: "<< reaction.target<< std::endl;

        }
    };

    // now I can check if the build method has worked or not by querying the hash map
    const auto b10_isotope = chain_file.nuclide("B10");

    print_reactions(b10_isotope);

    // now let's do the same thing for b11
    const auto b11_isotope = chain_file.nuclide("B11");
    print_reactions(b11_isotope);

    // okay now let's see if we can build the tree from the hash map or not

    const auto we_should_get_b10_isotope = chain_file.nuclide(chain_file.nuclide("B11").reactions[0].target);
    print_reactions(we_should_get_b10_isotope);
}