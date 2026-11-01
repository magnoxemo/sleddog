#include "ChainFile.h"

#include <stdexcept>

namespace sleddog {

    ChainFile::ChainFile(const std::filesystem::path &file) {
        if (!std::filesystem::exists(file))
            throw std::runtime_error("chain file not found: " + file.string());

        pugi::xml_parse_result result = _doc.load_file(file.c_str());
        if (!result)
            throw std::runtime_error("could not parse chain file " +
                                     file.string() + ": " + result.description());
    }

    Nuclide ChainFile::parse_nuclide(const pugi::xml_node &node) {
        Nuclide n;
        n.name = node.attribute("name").as_string();
        if (auto a = node.attribute("half_life"))
            n.half_life = a.as_double();

        for (pugi::xml_node d : node.children("decay")) {
            Decay decay;
            decay.type = d.attribute("type").as_string();
            decay.target = d.attribute("target").as_string();
            if (auto a = d.attribute("branching_ratio"))
                decay.branching_ratio = a.as_double();
            n.decays.push_back(std::move(decay));
        }
        for (pugi::xml_node r : node.children("reaction")) {
            n.reactions.push_back({r.attribute("type").as_string(),
                                   r.attribute("target").as_string(),
                                   r.attribute("Q").as_double(0.0)});
        }
        return n;
    }

    void ChainFile::build(const std::set<std::string> &tracked) {
        pugi::xml_node chain = _doc.child("depletion_chain");
        if (!chain)
            throw std::runtime_error("chain file has no <depletion_chain> node");

        _nuclides.clear();
        for (pugi::xml_node node : chain.children("nuclide")) {
            std::string name = node.attribute("name").as_string();
            if (name.empty())
                continue;
            if (!tracked.empty() && !tracked.count(name))
                continue;
            _nuclides.emplace(name, parse_nuclide(node));
        }
        _doc.reset();
    }

    bool ChainFile::has(const std::string &name) const {
        return _nuclides.count(name) > 0;
    }

    const Nuclide &ChainFile::nuclide(const std::string &name) const {
        auto it = _nuclides.find(name);
        if (it == _nuclides.end())
            throw std::out_of_range("nuclide not in chain: " + name);
        return it->second;
    }

} // namespace sleddog
