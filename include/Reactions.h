#ifndef SLEDDOG_REACTIONS_H
#define SLEDDOG_REACTIONS_H


#include <string>
#include <vector>

namespace sleddog {

    struct Reaction {
        Reaction(std::string type, std::string target,
                double Q_value, double branching_ratio) : type(type),
        target(target), Q(Q_value), branching_ratio(branching_ratio) {}

        const std::string type;
        const std::string target;
        const double Q;
        const double branching_ratio;
    };

    struct Nuclide {
        Nuclide(unsigned int mass_number):
        mass_number(mass_number) {}

        const unsigned int mass_number;
        std::vector<Reaction> reactions = std::vector<Reaction>();
    };
}
#endif
