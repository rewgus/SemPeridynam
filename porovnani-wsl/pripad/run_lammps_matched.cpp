#include "library.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int particle_count = 4841;
constexpr int initial_bond_count = 64472;
constexpr double c0 = 2.2281692032865344e22;
constexpr double s0 = 0.0052634246380607475;
constexpr double horizon = 0.003;
using Vec3 = std::array<double, 3>;

struct Node {
    Vec3 point;
    double volume;
    double density;
};

struct Bond {
    int a;
    int b;
    double length;
    double volume_a;
    double volume_b;
    bool active = true;
};

std::ifstream section(const char* path, const char* heading) {
    std::ifstream input(path);
    for (std::string line; std::getline(input, line);) {
        if (line == heading) {
            return input;
        }
    }
    throw std::runtime_error(std::string("Missing section ") + heading + " in " + path);
}

std::vector<Node> read_nodes() {
    auto input = section("plate-peri.data", "Atoms # peri");
    std::vector<Node> nodes;
    for (int id, type; input >> id >> type;) {
        Node node{};
        if (!(input >> node.volume >> node.density >> node.point[0] >> node.point[1] >> node.point[2])
            || id != static_cast<int>(nodes.size()) + 1 || node.volume <= 0.0 || node.density != 7850.0
            || node.point[2] != 0.0) {
            throw std::runtime_error("Invalid plate point");
        }
        nodes.push_back(node);
    }
    if (nodes.size() != particle_count) {
        throw std::runtime_error("Unexpected plate point count");
    }
    return nodes;
}

std::vector<Bond> read_bonds(const std::vector<Node>& nodes) {
    auto input = section("plate-harmonic.data", "Bonds");
    std::vector<Bond> bonds;
    bonds.reserve(initial_bond_count);
    for (int id, type, a, b; input >> id >> type >> a >> b;) {
        if (id != static_cast<int>(bonds.size()) + 1 || a < 1 || b <= a || b > particle_count) {
            throw std::runtime_error("Invalid bond endpoint");
        }
        --a;
        --b;
        const auto& start = nodes[a].point;
        const auto& end = nodes[b].point;
        const double dx = end[0] - start[0];
        const double dy = end[1] - start[1];
        const double length = std::sqrt(dx * dx + dy * dy);
        if (length <= 0.0 || length > horizon + 1e-15) {
            throw std::runtime_error("Bond lies outside the shared horizon");
        }
        bonds.push_back({a, b, length, nodes[a].volume, nodes[b].volume});
    }
    if (bonds.size() != initial_bond_count) {
        throw std::runtime_error("Unexpected bond count");
    }
    return bonds;
}

class Plate {
public:
    Plate(std::vector<Bond> bonds, int steps, bool export_history)
        : bonds_(std::move(bonds)), final_step_(steps) {
        for (const auto& bond : bonds_) {
            ++initial_family_[bond.a];
            ++initial_family_[bond.b];
        }
        active_family_ = initial_family_;
        if (export_history) {
            history_.open("lammps-matched-damage.bin", std::ios::binary);
            if (!history_) {
                throw std::runtime_error("Could not open the damage trajectory");
            }
        }
    }

    static void evaluate(void* opaque, std::int64_t step, int count,
                         int* ids, double** positions, double** forces) noexcept {
        static_cast<Plate*>(opaque)->update(step, count, ids, positions, forces);
    }

    void report() {
        if (history_.is_open()) {
            history_.close();
            if (!history_) {
                throw std::runtime_error("Could not finish the damage trajectory");
            }
        }
        if (failed_ || last_step_ != final_step_ || (final_step_ == 50000 && broken_ == 0)) {
            throw std::runtime_error("The expected complete fracture trajectory was not produced");
        }
        int damaged = 0;
        double maximum = 0.0;
        for (int i = 0; i < particle_count; ++i) {
            const auto damage = point_damage(i);
            damaged += damage > 0;
            maximum = std::max(maximum, damage);
        }
        std::cout << "steps " << last_step_ << ", broken_bonds " << broken_
                  << ", damaged_points " << damaged << ", max_damage " << maximum << '\n';
    }

private:
    void update(std::int64_t step, int count, const int* ids, double** positions, double** forces) noexcept {
        if (failed_ || count != particle_count) {
            failed_ = true;
            return;
        }
        for (int i = 0; i < count; ++i) {
            const int id = ids[i] - 1;
            if (id < 0 || id >= particle_count || !std::isfinite(positions[i][0])
                || !std::isfinite(positions[i][1]) || positions[i][2] != 0.0) {
                failed_ = true;
                return;
            }
            row_[id] = i;
            forces[i][0] = forces[i][1] = forces[i][2] = 0.0;
        }
        for (auto& bond : bonds_) {
            if (!bond.active) {
                continue;
            }
            const int a = row_[bond.a];
            const int b = row_[bond.b];
            const double dx = positions[b][0] - positions[a][0];
            const double dy = positions[b][1] - positions[a][1];
            const double length = std::sqrt(dx * dx + dy * dy);
            const double stretch = (length - bond.length) / bond.length;
            if (stretch > s0) {
                bond.active = false;
                --active_family_[bond.a];
                --active_family_[bond.b];
                ++broken_;
                continue;
            }
            if (length == 0.0) {
                failed_ = true;
                return;
            }
            // atom_style peri stores density in rmass, so fix nve needs force densities.
            const double factor = c0 * stretch / length;
            const double fx = factor * dx;
            const double fy = factor * dy;
            forces[a][0] += fx * bond.volume_b;
            forces[a][1] += fy * bond.volume_b;
            forces[b][0] -= fx * bond.volume_a;
            forces[b][1] -= fy * bond.volume_a;
        }
        const auto interval = step <= 2000 ? 20 : 500;
        if (history_.is_open() && last_step_ != step && (step % interval == 0 || step == final_step_)) {
            history_.write(reinterpret_cast<const char*>(&step), sizeof(step));
            for (int i = 0; i < count; ++i) {
                history_.write(reinterpret_cast<const char*>(positions[row_[i]]), 3 * sizeof(double));
            }
            for (int i = 0; i < count; ++i) {
                const double damage = point_damage(i);
                history_.write(reinterpret_cast<const char*>(&damage), sizeof(damage));
            }
        }
        last_step_ = step;
    }

    double point_damage(int i) const {
        return 1.0 - static_cast<double>(active_family_[i]) / initial_family_[i];
    }

    std::vector<Bond> bonds_;
    std::array<int, particle_count> row_{};
    std::array<int, particle_count> initial_family_{};
    std::array<int, particle_count> active_family_{};
    std::ofstream history_;
    int final_step_;
    std::int64_t last_step_ = -1;
    int broken_ = 0;
    bool failed_ = false;
};

void check_lammps(void* instance) {
    if (lammps_has_error(instance)) {
        char message[2048]{};
        lammps_get_last_error_message(instance, message, sizeof(message));
        throw std::runtime_error(message);
    }
}
}

int main(int argc, char** argv) {
    try {
        int steps = 50000;
        bool history = false;
        for (int i = 1; i < argc; ++i) {
            const std::string option = argv[i];
            if (option == "--history") {
                history = true;
            } else if (option == "--steps" && i + 1 < argc) {
                steps = std::stoi(argv[++i]);
            } else {
                throw std::runtime_error("Usage: lammps-matched [--history] [--steps N]");
            }
        }
        if (steps < 1) {
            throw std::runtime_error("The step count must be positive");
        }
        const auto nodes = read_nodes();
        Plate plate(read_bonds(nodes), steps, history);
        char name[] = "lammps-matched";
        char log[] = "-log";
        char none[] = "none";
        char* options[] = {name, log, none};
        auto lmp = std::unique_ptr<void, decltype(&lammps_close)>(
            lammps_open_no_mpi(3, options, nullptr), &lammps_close);
        if (!lmp || lammps_extract_setting(lmp.get(), "world_size") != 1
            || lammps_extract_setting(lmp.get(), "tagint") != sizeof(int)) {
            throw std::runtime_error("This benchmark requires one LAMMPS rank with 32-bit atom IDs");
        }
        lammps_file(lmp.get(), "lammps-matched.in");
        check_lammps(lmp.get());
        const auto* ids = static_cast<const int*>(lammps_extract_atom(lmp.get(), "id"));
        const auto* densities = static_cast<const double*>(lammps_extract_atom(lmp.get(), "rmass"));
        if (!ids || !densities || lammps_get_natoms(lmp.get()) != particle_count) {
            throw std::runtime_error("LAMMPS did not import the expected nodal densities");
        }
        for (int i = 0; i < particle_count; ++i) {
            const auto& node = nodes.at(ids[i] - 1);
            if (densities[i] != node.density) {
                throw std::runtime_error("LAMMPS nodal density differs from the reference");
            }
        }
        lammps_set_fix_external_callback(lmp.get(), "pmb", &Plate::evaluate, &plate);
        const auto run = "run " + std::to_string(steps);
        lammps_command(lmp.get(), run.c_str());
        check_lammps(lmp.get());
        plate.report();
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
