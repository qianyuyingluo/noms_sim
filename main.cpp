#include "device/device.h"
#include "batch/pilot.h"
#include "results/fields.h"
#include "results/metrics.h"
#include "solver/poisson.h"
#include "solver/sweep.h"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

MOSFET exampleDevice() {
    MOSFET device{};

    // 论文中的器件剖面尺寸。栅氧厚度用 nm，其余长度用 um。
    device.SiD = 1.0;
    device.Lg = 1.5;
    device.Ls = 1.0;
    device.Ld = 1.0;
    device.SiL = device.Ls + device.Lg + device.Ld;
    device.xjs = 0.2;
    device.xjd = 0.2;
    device.tox = 10.0;

    // 掺杂浓度，单位为 cm^-3。
    device.NA = 1e16;
    device.NDs = 1e18;
    device.NDd = 1e18;

    device.epsSi = 11.7;
    device.epsOx = 3.9;
    device.W = 1.0;
    device.ni = 1e10;
    device.mu_n = 1000;
    device.mu_p = 450;
    device.T = 300;
    device.useVFB = true;
    device.VFB = -0.25;

    device.Vgs_off = 0.3;
    device.Vds_off = 0.1;
    device.Vgs_on = 1.4;
    device.Vds_on = 0.1;
    device.Vgs_list = {0.8, 1.0, 1.2, 1.4};
    device.VdsFrom = 0.0;
    device.VdsTo = 1.0;
    device.VdsStep = 0.1;
    device.VgsFrom = 0.3;
    device.VgsTo = 1.4;
    device.VgsStep = 0.05;
    device.Vds_transfer = 0.1;

    // 论文主计算采用 48 列、48 层硅及 6 层栅氧。
    device.Nx = 48;
    device.NySi = 48;
    device.NyOx = 6;
    device.surfaceMeshDepthUm = 0.010;
    return device;
}

int saveElectrostaticExample(const DeviceMesh& mesh, const MOSFET& device) {
    // 静电示例：栅极为 1 V，其余接触为 0 V，体电荷密度为零。
    PoissonBoundary boundary;
    boundary.gate = 1.0;
    const std::vector<double> rho(mesh.cells.size(), 0.0);
    const auto potential = solvePoisson(mesh, rho, device.epsSi, device.epsOx, boundary);

    std::ofstream csv("output/potential.csv");
    csv << "row,col,x_left_um,x_right_um,y_top_um,y_bottom_um,x_um,y_um,potential_V\n";
    csv << std::setprecision(16);

    // 每行保存一个格子的边界、中心和电势。写 CSV 时坐标换回微米。
    const std::size_t columns = mesh.x.size() - 1;
    for (std::size_t row = 0; row + 1 < mesh.y.size(); ++row) {
        for (std::size_t col = 0; col < columns; ++col) {
            const double left = mesh.x[col] * 1e6;
            const double right = mesh.x[col + 1] * 1e6;
            const double top = mesh.y[row] * 1e6;
            const double bottom = mesh.y[row + 1] * 1e6;
            csv << row << ',' << col << ',' << left << ',' << right << ','
                << top << ',' << bottom << ',' << (left + right) / 2.0 << ','
                << (top + bottom) / 2.0 << ',' << potential[row * columns + col] << '\n';
        }
    }
    csv.close();
    if (!csv) {
        std::cerr << "Could not write output/potential.csv\n";
        return 1;
    }
    std::cout << "Saved output/potential.csv (" << mesh.cells.size() << " cells)\n";
    return 0;
}

int main(int argc, char* argv[]) {
    const bool serial = argc == 2 && std::string(argv[1]) == "--serial";
    const bool pilotFields = argc == 7 && std::string(argv[6]) == "--fields";
    const bool pilot = (argc == 2 || argc == 6 || pilotFields) && std::string(argv[1]) == "--pilot";
    if (argc > 1 && !serial && !pilot) {
        std::cerr << "Usage: mesh_demo [--serial | --pilot [Lg_um tox_nm NA_cm-3 workers [--fields]]]\n";
        return 1;
    }
    const auto start = std::chrono::steady_clock::now();
    try {
        MOSFET device = exampleDevice();

        int pilotWorkers = 23;
        if (pilot && argc >= 6) {
            device.Lg = std::stod(argv[2]);
            device.tox = std::stod(argv[3]);
            device.NA = std::stod(argv[4]);
            pilotWorkers = std::stoi(argv[5]);
            if (pilotWorkers < 4 || pilotWorkers > 23) {
                throw std::invalid_argument("Pilot worker count must be between 4 and 23.");
            }
            // 固定源漏长度，改变硅区总长，使居中栅极的两端对齐源漏区。
            device.SiL = device.Ls + device.Lg + device.Ld;
        }

        const DeviceMesh mesh = buildMesh(device);
        std::filesystem::create_directories("output");
        if (pilot) {
            return runPilot(mesh, device, pilotWorkers, pilotFields);
        }
        if (saveElectrostaticExample(mesh, device) != 0) {
            return 1;
        }

        const DcResult equilibrium = solveDc(mesh, device, 0, 0);
        const MetricSettings metrics{device.VdsTo, 0.005};
        const auto policy = serial ? std::launch::deferred : std::launch::async;

        // 四条输出曲线、两条转移曲线和一组开关态计算共享平衡初值。
        auto outputTask = std::async(policy, [&] {
            saveOutputSweep(mesh, device, equilibrium, !serial);
        });
        auto transferTask = std::async(policy, [&] {
            return saveTransferSweep(mesh, device, equilibrium, device.Vds_transfer,
                                     "output/transfer_iv.csv");
        });
        auto highTransferTask = std::async(policy, [&] {
            return saveTransferSweep(mesh, device, equilibrium, metrics.highVds,
                                     "output/transfer_high_vds.csv");
        });
        auto fieldsTask = std::async(policy, [&] {
            auto off = solveDc(mesh, device, device.Vgs_off, device.Vds_off, &equilibrium);
            auto on = solveDc(mesh, device, device.Vgs_on, device.Vds_on, &off);
            saveFields("output/fields_off.csv", mesh, off);
            saveFields("output/fields_on.csv", mesh, on);
            return std::make_pair(std::move(off), std::move(on));
        });

        const auto [off, on] = fieldsTask.get();
        std::cout << "Saved fields_off.csv and fields_on.csv" << std::endl;
        // 导通点一出来就计算小信号指标，此时转移曲线和输出曲线仍可并行。
        const auto signal = solveSmallSignal(mesh, device, on, metrics, !serial);
        outputTask.get();
        const auto transfer = transferTask.get();
        const auto highTransfer = highTransferTask.get();
        std::cout << "Saved output_iv.csv, transfer_iv.csv and transfer_high_vds.csv\n";
        saveMetrics(device, off, on, transfer, highTransfer, metrics, signal);
        std::cout << "Saved metrics.csv and gm_id.csv\n";
        std::cout << std::scientific << "Drain current: off " << off.drainCurrentA
                  << " A, on " << on.drainCurrentA << " A\n";
        const std::chrono::duration<double> total = std::chrono::steady_clock::now() - start;
        std::cout << (serial ? "Serial" : "Parallel") << " total simulation: "
                  << std::fixed << std::setprecision(2) << total.count() << " s\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
