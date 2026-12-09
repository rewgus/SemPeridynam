#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include "grid.hpp"
#include "io.hpp"
#include "solver.hpp"

constexpr double spacing = 1e-3;
constexpr double thickness = 1e-3;
constexpr double width = 100e-3;
constexpr double height = 50e-3;
constexpr double hole_radius = 10e-3;
constexpr double dt = 1e-7;
constexpr int steps = 50000;
constexpr int output_frequency = 500;
constexpr int detail_steps = 2000;
constexpr int detail_frequency = 20;

void export_mesh(const Particles& plate) {
    std::ofstream mesh("plate.txt"), left("nodes-left.txt"), right("nodes-right.txt");
    mesh << std::setprecision(17);
    for (std::size_t i = 0; i < plate.initial_positions.size(); ++i) {
        const auto& position = plate.initial_positions[i];
        mesh << position[0] << ' ' << position[1] << " 0 1 " << plate.volumes[i] << '\n';
        if (plate.boundary_type[i] == 1) left << i + 1 << '\n';
        if (plate.boundary_type[i] == 2) right << i + 1 << '\n';
    }
    mesh.close();
    left.close();
    right.close();
    if (!mesh || !left || !right) throw std::runtime_error("Mesh export failed");
}

void export_damage(int step, const Particles& plate) {
    auto label = std::to_string(step);
    label.insert(0, 6 - label.size(), '0');
    write_vtk_file("frame_" + label + ".vtk", plate);
}

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::invalid_argument("Use mesh, history or timing");
        const std::string mode(argv[1]);
        if (mode != "mesh" && mode != "history" && mode != "timing") {
            throw std::invalid_argument("Use mesh, history or timing");
        }

        MatParams material{};
        material.E = 210e9;
        material.rho = 7850.0;
        material.Gc = 12500.0;
        material.tloustka = thickness;
        material.delta = 3.0 * spacing;
        material.vypocet_zavislych_param();

        Grid grid{};
        grid.Nx = static_cast<int>(width / spacing);
        grid.Ny = static_cast<int>(height / spacing);
        grid.dl = spacing;
        Particles plate;
        plate.boardMeshing(thickness, width / 2.0, height / 2.0, hole_radius, spacing, grid.Nx, grid.Ny);
        grid.build_map(plate);
        grid.build_neighbors(plate, material);
        grid.set_fixed_boundary_type(plate, 0, 4, 0, grid.Ny);
        grid.set_fixed_displacement(plate, dt, steps, 10e-3, 0.0, grid.Nx - 4, grid.Nx, 0, grid.Ny);
        std::size_t bonds = 0;
        for (const auto& neighbors : plate.neighbors) bonds += neighbors.size();
        if (plate.positions.size() != 4841 || bonds != 128944) {
            throw std::runtime_error("Unexpected number of particles or bonds");
        }
        std::cout << std::setprecision(17) << "particles " << plate.positions.size()
                  << ", bonds " << bonds / 2 << ", c0 " << material.c0 << ", s0 " << material.s0 << '\n';
        if (mode == "mesh") {
            export_mesh(plate);
            return 0;
        }

        const bool snapshots = mode == "history";
        if (snapshots) export_damage(0, plate);
        const auto start = std::chrono::steady_clock::now();
        for (int step = 1; step <= steps; ++step) {
            Solver::time_step_verlet(plate, material, dt);
            const int frequency = step <= detail_steps ? detail_frequency : output_frequency;
            if (snapshots && step % frequency == 0) export_damage(step, plate);
        }
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::size_t broken = 0;
        for (const auto& row : plate.active_bonds) {
            for (const bool active : row) broken += !active;
        }
        if (broken == 0 || broken % 2 != 0) throw std::runtime_error("Unexpected broken bond count");
        std::cout << "steps " << steps << ", time_s " << dt * steps << ", final_broken_bonds " << broken / 2
                  << ", loop_seconds " << seconds << '\n';
    } catch (const std::exception& error) {
        std::cerr << "SemPeridynam: " << error.what() << '\n';
        return 1;
    }
}
