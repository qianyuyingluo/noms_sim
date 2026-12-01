#include "pilot.h"
#include "../results/fields.h"
#include "../results/metrics.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <future>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#ifndef _WIN32
#include <fcntl.h>
#include <unistd.h>
#endif

namespace {

using Clock = std::chrono::steady_clock;

double secondsSince(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

struct Point {
    double vgs = 0;
    double vds = 0;
    DcResult result;
    DcDiagnostics diagnostics;
    double seconds = 0;
    std::string error;
};

using Row = std::array<Point, 11>;
namespace fs = std::filesystem;

void syncPath(const fs::path& path) {
#ifndef _WIN32
    const int handle = open(path.c_str(), O_RDONLY);
    if (handle == -1) throw std::runtime_error("Could not open " + path.string() + " for sync.");
    const int status = fsync(handle);
    close(handle);
    if (status != 0) throw std::runtime_error("Could not sync " + path.string());
#else
    (void)path;
#endif
}

void commitFile(const fs::path& temporary, const fs::path& target) {
    syncPath(temporary);
    fs::rename(temporary, target);
    syncPath(target.parent_path());
}

template<class T>
void writeValue(std::ostream& out, const T& value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}

template<class T>
void readValue(std::istream& in, T& value) {
    in.read(reinterpret_cast<char*>(&value), sizeof(value));
}

fs::path rowFile(const fs::path& checkpoints, std::size_t index) {
    return checkpoints / ("row_" + std::to_string(index) + ".bin");
}

void saveRow(const fs::path& path, const Row& row, bool keepAnalogSeed) {
    const fs::path temporary = path.string() + ".tmp";
    std::ofstream out(temporary, std::ios::binary);
    for (std::size_t i = 0; i < row.size(); ++i) {
        const auto& p = row[i];
        const auto& r = p.result;
        for (double value : {p.vgs, p.vds, r.drainCurrentA, r.sourceCurrentA, r.bodyCurrentA,
                             r.gateChargeC, p.diagnostics.residual, p.seconds}) {
            writeValue(out, value);
        }
        writeValue(out, p.diagnostics.newtonIterations);
        writeValue(out, p.error.size());
        out.write(p.error.data(), static_cast<std::streamsize>(p.error.size()));
        const std::size_t stateSize = (i == 0 || (i == 10 && keepAnalogSeed)) ? r.solution.size() : 0;
        writeValue(out, stateSize);
        if (stateSize) {
            out.write(reinterpret_cast<const char*>(r.solution.data()), stateSize * sizeof(double));
        }
    }
    out.close();
    if (!out) throw std::runtime_error("Could not save scan row " + path.string());
    commitFile(temporary, path);
}

Row loadRow(const fs::path& path, std::size_t expectedStateSize) {
    std::ifstream in(path, std::ios::binary);
    Row row;
    for (auto& p : row) {
        auto& r = p.result;
        for (double* value : {&p.vgs, &p.vds, &r.drainCurrentA, &r.sourceCurrentA, &r.bodyCurrentA,
                              &r.gateChargeC, &p.diagnostics.residual, &p.seconds}) {
            readValue(in, *value);
        }
        r.vgs = p.vgs;
        r.vds = p.vds;
        readValue(in, p.diagnostics.newtonIterations);
        std::size_t errorSize = 0, stateSize = 0;
        readValue(in, errorSize);
        if (!in || errorSize > 8192) throw std::runtime_error("Invalid checkpoint " + path.string());
        p.error.resize(errorSize);
        in.read(p.error.data(), static_cast<std::streamsize>(errorSize));
        readValue(in, stateSize);
        if (!in || (stateSize != 0 && stateSize != expectedStateSize)) {
            throw std::runtime_error("Invalid checkpoint state in " + path.string());
        }
        r.solution.resize(stateSize);
        if (stateSize) in.read(reinterpret_cast<char*>(r.solution.data()), stateSize * sizeof(double));
        if (!in) throw std::runtime_error("Incomplete checkpoint " + path.string());
    }
    return row;
}

void savePilotField(const char* file, const DeviceMesh& mesh, const Point& point) {
    if (!point.error.empty()) return;
    const std::string temporary = std::string(file) + ".tmp";
    saveFields(temporary, mesh, point.result);
    commitFile(temporary, file);
}

void validateResume(const fs::path& checkpoints, const MOSFET& d, bool fields) {
    const fs::path path = checkpoints / "device.txt";
    std::ostringstream key;
    key << "rows-v1 " << std::setprecision(17) << d.Lg << ' ' << d.W << ' ' << d.tox << ' '
        << d.SiL << ' ' << d.SiD << ' ' << d.Ls << ' ' << d.Ld << ' ' << d.xjs << ' ' << d.xjd << ' '
        << d.NA << ' ' << d.NDs << ' ' << d.NDd << ' ' << d.epsSi << ' ' << d.epsOx << ' '
        << d.ni << ' ' << d.mu_n << ' ' << d.mu_p << ' ' << d.T << ' '
        << (d.useVFB ? d.VFB : d.phiM) << ' ' << d.useVFB << ' ' << d.Nx << ' '
        << d.NySi << ' ' << d.NyOx << ' ' << d.surfaceMeshDepthUm << ' ' << fields;
    if (fs::exists(path)) {
        std::ifstream in(path);
        std::string existing;
        std::getline(in, existing);
        if (existing != key.str()) {
            throw std::runtime_error("Checkpoint settings do not match this device. Use a different working directory.");
        }
    } else {
        const fs::path temporary = path.string() + ".tmp";
        std::ofstream out(temporary);
        out << key.str() << '\n';
        out.close();
        if (!out) throw std::runtime_error("Could not save checkpoint parameters.");
        commitFile(temporary, path);
    }
}

Point measurePoint(const DeviceMesh& mesh, const MOSFET& device, double vgs, double vds,
                   const DcResult& previous) {
    Point point;
    point.vgs = vgs;
    point.vds = vds;
    point.diagnostics.timeoutSeconds = 60.0;
    point.diagnostics.maxNewtonIterations = 160;
    const auto start = Clock::now();
    try {
        point.result = solveDc(mesh, device, vgs, vds, &previous, &point.diagnostics);
    } catch (const std::exception& error) {
        point.error = error.what();
    }
    point.seconds = secondsSince(start);
    return point;
}

std::array<Point, 11> drainRow(const DeviceMesh& mesh, const MOSFET& device, Point zero,
                                const DcResult& equilibrium) {
    std::array<Point, 11> row;
    row[0] = std::move(zero);
    const DcResult* previous = &equilibrium;
    for (int col = 0; col < 11; ++col) {
        if (col > 0) {
            row[col] = measurePoint(mesh, device, row[0].vgs, col / 10.0, *previous);
        }
        if (row[col].error.empty()) {
            previous = &row[col].result;
        }
    }
    return row;
}

void writePoint(std::ostream& csv, const char* kind, const Point& point) {
    csv << kind << ',' << point.vgs << ',' << point.vds << ",0,";
    if (point.error.empty()) {
        csv << point.result.drainCurrentA << ',' << point.result.sourceCurrentA << ','
            << point.result.bodyCurrentA << ',' << point.result.gateChargeC << ",1,";
    } else {
        csv << ",,,,0,";
    }
    csv << point.diagnostics.newtonIterations << ',' << point.diagnostics.residual << ','
        << point.seconds << ',';
    if (!point.error.empty()) {
        csv << '"';
        for (char character : point.error) {
            if (character == '"') csv << '"';
            csv << character;
        }
        csv << '"';
    }
    csv << '\n';
}

} // namespace

int runPilot(const DeviceMesh& mesh, const MOSFET& device, int workers, bool fields) {
    const auto start = Clock::now();
    const fs::path checkpoints = "output/checkpoints";
    fs::create_directories(checkpoints);
    validateResume(checkpoints, device, fields);
    DcDiagnostics equilibriumDiagnostics;
    equilibriumDiagnostics.timeoutSeconds = 60.0;
    const DcResult equilibrium = solveDc(mesh, device, 0, 0, nullptr, &equilibriumDiagnostics);
    std::array<Point, 23> seeds;
    std::array<Row, 23> rows;
    std::vector<std::size_t> remaining;
    auto gateSeed = equilibrium;
    for (int row = 0; row < 23; ++row) {
        const double gate = (30 + 5 * row) / 100.0;
        const auto path = rowFile(checkpoints, row);
        if (fs::exists(path)) {
            rows[row] = loadRow(path, mesh.cells.size() * 3);
            if (rows[row][0].error.empty()) {
                gateSeed = rows[row][0].result;
            }
            continue;
        }
        auto zero = measurePoint(mesh, device, gate, 0, gateSeed);
        if (zero.error.empty()) {
            gateSeed = zero.result;
        }
        seeds[row] = std::move(zero);
        remaining.push_back(row);
    }
    std::cout << "reused_rows=" << rows.size() - remaining.size() << "/23" << std::endl;

    // 用固定数量的工作线程领取栅压行。每行内部仍按漏压顺序计算。
    std::atomic<std::size_t> nextRow{0};
    std::vector<std::future<void>> tasks;
    for (int i = 0; i < workers; ++i) {
        tasks.push_back(std::async(std::launch::async, [&] {
            for (;;) {
                const std::size_t next = nextRow.fetch_add(1, std::memory_order_relaxed);
                if (next >= remaining.size()) {
                    return;
                }
                const std::size_t row = remaining[next];
                rows[row] = drainRow(mesh, device, std::move(seeds[row]), equilibrium);
                if (fields && row == 0) {
                    savePilotField("output/fields_off.csv", mesh, rows[row][1]);
                }
                if (fields && row + 1 == rows.size()) {
                    savePilotField("output/fields_on.csv", mesh, rows[row][1]);
                    savePilotField("output/fields_high_vds.csv", mesh, rows[row][10]);
                }
                saveRow(rowFile(checkpoints, row), rows[row], row + 1 == rows.size());
            }
        }));
    }
    for (auto& task : tasks) {
        task.get();
    }

    std::ofstream csv("output/pilot_points.csv.tmp");
    csv << "kind,Vgs_V,Vds_V,Vbs_V,Id_A,Is_A,Ib_A,Qg_C,converged,newton_iterations,"
           "normalized_residual,elapsed_s,error\n" << std::setprecision(16);
    std::vector<TransferPoint> low, high;
    Point off, on, analog;
    int successes = 0;
    double maxImbalance = 0;
    auto record = [&](const char* kind, const Point& point) {
        writePoint(csv, kind, point);
        if (point.error.empty()) {
            ++successes;
            const auto& r = point.result;
            maxImbalance = std::max(maxImbalance, std::abs(r.drainCurrentA + r.sourceCurrentA + r.bodyCurrentA));
        }
    };
    for (std::size_t i = 0; i < rows.size(); ++i) {
        auto& row = rows[i];
        for (const auto& point : row) {
            record("iv", point);
        }
        if (row[1].error.empty()) low.push_back({row[1].vgs, row[1].result.drainCurrentA});
        if (row[10].error.empty()) high.push_back({row[10].vgs, row[10].result.drainCurrentA});
        if (i == 0) off = std::move(row[1]);
        if (i + 1 == rows.size()) {
            on = std::move(row[1]);
            analog = std::move(row[10]);
        }
    }

    const std::array<std::pair<double, double>, 4> biases{{
        {1.395, 1.0}, {1.405, 1.0}, {1.4, .995}, {1.4, 1.005}
    }};
    std::vector<std::future<Point>> differences;
    const DcResult& seed = analog.error.empty() ? analog.result : equilibrium;
    for (const auto& bias : biases) {
        differences.push_back(std::async(std::launch::async, measurePoint, std::cref(mesh),
                                         std::cref(device), bias.first, bias.second, std::cref(seed)));
    }
    std::array<Point, 4> delta;
    for (std::size_t i = 0; i < delta.size(); ++i) {
        delta[i] = differences[i].get();
        record("metric_difference", delta[i]);
    }
    csv.close();
    if (!csv) throw std::runtime_error("Could not write pilot_points.csv.");
    commitFile("output/pilot_points.csv.tmp", "output/pilot_points.csv");

    if (successes == 257) {
        const double gm = (delta[1].result.drainCurrentA - delta[0].result.drainCurrentA) / .01;
        const double gds = (delta[3].result.drainCurrentA - delta[2].result.drainCurrentA) / .01;
        const double cgg = (delta[1].result.gateChargeC - delta[0].result.gateChargeC) / .01;
        saveMetrics(device, off.result, on.result, low, high, {1.0, .005},
                    {gm, gds > 0 ? 1 / gds : std::numeric_limits<double>::quiet_NaN(), cgg});
    }
    std::cout << std::setprecision(9) << "pilot_seconds=" << secondsSince(start)
              << "\nconverged_points=" << successes << "/257\nmax_terminal_imbalance_A="
              << maxImbalance << std::endl;
    return successes == 257 ? 0 : 2;
}
