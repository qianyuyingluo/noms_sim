#pragma once

#include "../device/device.h"

#include <limits>

struct DcDiagnostics {
    int newtonIterations = 0;
    int maxNewtonIterations = 0; // 0 表示不限制迭代次数
    double residual = std::numeric_limits<double>::quiet_NaN();
    double timeoutSeconds = 0.0; // 0 表示不设时限
};

struct DcResult {
    double vgs = 0.0;
    double vds = 0.0;
    std::vector<double> potentialV;
    std::vector<double> electronsPerM3;
    std::vector<double> holesPerM3;
    std::vector<double> fieldX;
    std::vector<double> fieldY;
    std::vector<double> currentX;
    std::vector<double> currentY;
    double drainCurrentA = 0.0;
    double sourceCurrentA = 0.0;
    double bodyCurrentA = 0.0;
    double gateChargeC = 0.0;

    // 下一个偏压点可沿用上个点的解作为初值。
    std::vector<double> solution;
};

DcResult solveDc(const DeviceMesh& mesh, const MOSFET& device, double vgs, double vds,
                 const DcResult* previous = nullptr, DcDiagnostics* diagnostics = nullptr);
