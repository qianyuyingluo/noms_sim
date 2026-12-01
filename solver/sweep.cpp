#include "sweep.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <future>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace {

std::vector<double> voltageSteps(double start, double end, double step) {
    if (!std::isfinite(start) || !std::isfinite(end) ||
        !std::isfinite(step) || step <= 0 || start > end) {
        throw std::invalid_argument("Voltage scan needs a positive step and start <= end.");
    }
    std::vector<double> values;
    for (int i = 0; i < 100000; ++i) {
        const double voltage = start + i * step;
        if (voltage >= end - 1e-12) {
            values.push_back(end);
            return values;
        }
        values.push_back(voltage);
    }
    throw std::invalid_argument("Too many voltage points.");
}

void writePoint(std::ostream& csv, const DcResult& point) {
    csv << point.vgs << ',' << point.vds << ',' << point.drainCurrentA << ','
        << point.sourceCurrentA << ',' << point.bodyCurrentA << '\n';
}

std::string outputCurve(const DeviceMesh& mesh, const MOSFET& device, const DcResult& equilibrium,
                        double gate, const std::vector<double>& voltages) {
    std::ostringstream rows;
    rows << std::setprecision(16);
    auto point = equilibrium;
    for (double drain : voltages) {
        point = solveDc(mesh, device, gate, drain, &point);
        writePoint(rows, point);
    }
    return rows.str();
}

} // namespace

void saveOutputSweep(const DeviceMesh& mesh, const MOSFET& device, const DcResult& equilibrium,
                     bool parallel) {
    const auto voltages = voltageSteps(device.VdsFrom, device.VdsTo, device.VdsStep);
    const auto policy = parallel ? std::launch::async : std::launch::deferred;
    const std::size_t workers = parallel ? 4 : 1;
    std::ostringstream rows;
    for (std::size_t first = 0; first < device.Vgs_list.size(); first += workers) {
        std::vector<std::future<std::string>> curves;
        const auto last = std::min(first + workers, device.Vgs_list.size());
        for (std::size_t i = first; i < last; ++i) {
            curves.push_back(std::async(policy, outputCurve, std::cref(mesh), std::cref(device),
                                        std::cref(equilibrium), device.Vgs_list[i], std::cref(voltages)));
        }
        // 每条曲线单独计算，汇总时按原来的栅压顺序写入。
        for (auto& curve : curves) {
            rows << curve.get();
        }
    }
    std::ofstream csv("output/output_iv.csv");
    csv << "Vgs_V,Vds_V,Id_A,Is_A,Ib_A\n" << rows.str();
    csv.close();
    if (!csv) {
        throw std::runtime_error("Could not write output/output_iv.csv.");
    }
}

std::vector<TransferPoint> saveTransferSweep(const DeviceMesh& mesh, const MOSFET& device,
                                              const DcResult& equilibrium, double vds,
                                              const char* path) {
    std::ofstream csv(path);
    if (!csv) {
        throw std::runtime_error(std::string("Could not open ") + path);
    }
    csv << "Vgs_V,Vds_V,Id_A,Is_A,Ib_A\n" << std::setprecision(16);
    auto point = equilibrium;
    std::vector<TransferPoint> samples;
    for (double gate : voltageSteps(device.VgsFrom, device.VgsTo, device.VgsStep)) {
        point = solveDc(mesh, device, gate, vds, &point);
        writePoint(csv, point);
        samples.push_back({point.vgs, point.drainCurrentA});
    }
    csv.close();
    if (!csv) {
        throw std::runtime_error(std::string("Could not write ") + path);
    }
    return samples;
}
