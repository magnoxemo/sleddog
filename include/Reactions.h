#ifndef SLEDDOG_REACTIONS_H
#define SLEDDOG_REACTIONS_H

#include <optional>
#include <unordered_set>
#include <set>
#include <string>
#include <vector>

namespace sleddog {
    struct Reaction {
        std::string type;
        std::string target;
        double Q = 0.0;
        bool operator==(const Reaction& react) const noexcept {
            return (this->type == react.type) && (this->target == react.target);
        }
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

        bool operator==(const Nuclide& nuclide2) const noexcept {
                return this->name == nuclide2.name;
        }
    };

}
template<> struct std::hash<sleddog::Nuclide> {
    std::size_t operator()(sleddog::Nuclide const& nuc) const noexcept {
        return std::hash<std::string>{}(nuc.name);
    }
};

template<> struct std::hash<sleddog::Reaction> {
    std::size_t operator()(sleddog::Reaction const& react) const noexcept {
        std::size_t h1 = std::hash<std::string>{}(react.type);
        std::size_t h2 = std::hash<std::string>{}(react.target);
        return h1 ^ (h2 << 1);
    }
};
#endif
