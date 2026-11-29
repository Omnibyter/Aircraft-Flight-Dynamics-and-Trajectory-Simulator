#include "aircraft.hpp"

#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "math3.hpp"

namespace fds {

Aircraft load_aircraft(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open aircraft file: " + path);

    Aircraft ac;
    const std::map<std::string, double*> fields = {
        {"mass", &ac.mass}, {"Ixx", &ac.Ixx}, {"Iyy", &ac.Iyy}, {"Izz", &ac.Izz},
        {"S", &ac.S}, {"b", &ac.b}, {"c", &ac.c}, {"thrust_max", &ac.thrust_max},
        {"CL0", &ac.CL0}, {"CLa", &ac.CLa}, {"CLq", &ac.CLq}, {"CLde", &ac.CLde},
        {"CD0", &ac.CD0}, {"K", &ac.K},
        {"Cm0", &ac.Cm0}, {"Cma", &ac.Cma}, {"Cmq", &ac.Cmq}, {"Cmde", &ac.Cmde},
        {"CYb", &ac.CYb}, {"Clb", &ac.Clb}, {"Clp", &ac.Clp}, {"Clr", &ac.Clr}, {"Clda", &ac.Clda},
        {"de_min_deg", &ac.de_min}, {"de_max_deg", &ac.de_max},
        {"da_min_deg", &ac.da_min}, {"da_max_deg", &ac.da_max},
    };
    std::set<std::string> seen;

    std::string line;
    int line_no = 0;
    while (std::getline(in, line)) {
        ++line_no;
        line = line.substr(0, line.find('#'));
        std::istringstream ss(line);
        std::string key;
        if (!(ss >> key)) continue;
        if (key == "name") {
            std::getline(ss >> std::ws, ac.name);
            continue;
        }
        auto it = fields.find(key);
        double value;
        if (it == fields.end() || !(ss >> value))
            throw std::runtime_error(path + ":" + std::to_string(line_no) + ": bad line '" + line + "'");
        if (key.size() > 4 && key.compare(key.size() - 4, 4, "_deg") == 0) value *= kDeg;
        *it->second = value;
        seen.insert(key);
    }
    for (const char* req : {"mass", "Ixx", "Iyy", "Izz", "S", "b", "c", "thrust_max", "CL0", "CLa", "CD0", "K",
                            "Cma", "Cmq", "Cmde", "Clp", "Clda"})
        if (!seen.count(req)) throw std::runtime_error(path + ": missing required key '" + req + "'");
    if (ac.mass <= 0 || ac.Ixx <= 0 || ac.Iyy <= 0 || ac.Izz <= 0 || ac.S <= 0 || ac.b <= 0 || ac.c <= 0)
        throw std::runtime_error(path + ": mass, inertias and geometry must be positive");
    return ac;
}

}  // namespace fds
