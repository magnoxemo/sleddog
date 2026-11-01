#ifndef SLEDDOG_REACTIONS_H
#define SLEDDOG_REACTIONS_H

#include <optional>
#include <string>
#include <vector>

namespace sleddog {
    struct Reaction {
        std::string type;
        std::string target;
        double Q = 0.0;
    };

    // Edge in the depletion graph: a radioactive decay mode.
    struct Decay {
        std::string type;
        std::string target;
        std::optional<double> branching_ratio; // absent if not given in the chain file
    };

    struct Nuclide {
        std::string name;
        std::optional<double> half_life;
        std::vector<Decay> decays;
        std::vector<Reaction> reactions;
    };
}
#endif
