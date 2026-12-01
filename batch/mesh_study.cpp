#include "pilot.h"
#include "../solver/dc_solver.h"

#include <array>
#include <filesystem>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>

MOSFET exampleDevice();

struct Level {
    int nx;
    int ny;
    int oxide;
    double depthUm;
};

struct Probe {
    double gate;
    double drain;
    DcResult result;
    DcDiagnostics diagnostics;
    std::string error;
};

int main() {
    const std::array<Level, 4> levels{{
        {40, 40, 5, .012}, {48, 48, 6, .010}, {56, 56, 7, .008}, {64, 64, 8, .006}
    }};
    MOSFET device = exampleDevice();
    device.Lg = 1.5;
    device.SiL = 3.5;
    const auto root = std::filesystem::current_path();
    std::ofstream csv(root / "mesh_probes.csv");
    csv << "Nx,NySi,NyOx,surface_depth_um,Vgs_V,Vds_V,converged,Id_A,Qg_C,residual,iterations,error\n"
        << std::setprecision(16);
    std::vector<MOSFET> passed;
    for (const auto& level : levels) {
        device.Nx = level.nx;
        device.NySi = level.ny;
        device.NyOx = level.oxide;
        device.surfaceMeshDepthUm = level.depthUm;
        auto mesh = buildMesh(device);
        std::cout << "PROBE " << level.nx << "x" << level.ny + level.oxide << std::endl;
        std::vector<std::future<Probe>> tasks;
        for (const auto& bias : std::array<std::pair<double, double>, 4>{
                 {{.3, .1}, {.65, .1}, {1.4, .1}, {1.4, 1.0}}}) {
            tasks.push_back(std::async(std::launch::async, [&, bias] {
                Probe p{};
                p.gate = bias.first;
                p.drain = bias.second;
                p.diagnostics.maxNewtonIterations = 300;
                p.diagnostics.timeoutSeconds = 120;
                try {
                    auto seed = solveDc(mesh, device, p.gate, 0.0, nullptr, &p.diagnostics);
                    for (int step = 1; step <= static_cast<int>(p.drain * 10 + 0.5); ++step) {
                        seed = solveDc(mesh, device, p.gate, step / 10.0, &seed, &p.diagnostics);
                    }
                    p.result = std::move(seed);
                } catch (const std::exception& e) {
                    p.error = e.what();
                }
                return p;
            }));
        }
        int count = 0;
        for (auto& task : tasks) {
            const Probe p = task.get();
            csv << level.nx << ',' << level.ny << ',' << level.oxide << ',' << level.depthUm << ','
                << p.gate << ',' << p.drain << ',' << p.error.empty() << ',';
            if (p.error.empty()) {
                ++count;
                csv << p.result.drainCurrentA << ',' << p.result.gateChargeC;
            } else {
                csv << ',';
            }
            csv << ',' << p.diagnostics.residual << ',' << p.diagnostics.newtonIterations
                << ',' << std::quoted(p.error) << '\n' << std::flush;
        }
        std::cout << "PROBE_DONE " << level.nx << "x" << level.ny + level.oxide
                  << ' ' << count << "/4" << std::endl;
        if (count == 4) passed.push_back(device);
        else if (!passed.empty()) break;
    }
    if (passed.empty()) return 3;

    for (auto it = passed.rbegin(); it != passed.rend(); ++it) {
        const auto& d = *it;
        const std::string size = std::to_string(d.Nx) + "x" + std::to_string(d.NySi + d.NyOx);
        const auto folder = root / ("full_" + size);
        std::filesystem::create_directories(folder / "output");
        std::filesystem::current_path(folder);
        std::cout << "FULL_SCAN " << size << std::endl;
        int status = 1;
        try {
            status = runPilot(buildMesh(d), d, 16, true);
        } catch (const std::exception& error) {
            std::cerr << error.what() << std::endl;
        }
        std::filesystem::current_path(root);
        std::cout << "FULL_DONE " << size << " status=" << status << std::endl;
        if (status == 0) return 0;
    }
    return 2;
}
