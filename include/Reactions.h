#ifndef SLEDDOG_REACTIONS_H
#define SLEDDOG_REACTIONS_H


namespace sleddog {

    struct Reaction {
        Reaction(std::string type, std::string target,
                double Q, double branching_ratio) : type(type),
        target(target), branching_ratio(branching_ratio) {}
        const std::string type;
        const std::string name;
        const double Q;
        const double branching_ratio;
    }

    struct Nuclide {
        Nuclide(unsigned int mass_number):
        mass_number(mass_number) {}

        const unsigned int mass_number;
        std::vector<Reaction> reactions = std::vector<Reaction>();
    };
}
#endif
