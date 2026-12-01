#pragma once

#include "../solver/sweep.h"

struct MetricSettings {
    double highVds;         // DIBL 的高漏压，也用于提取 gm、ro 和 Cgg
    double differenceStep; // 中心差分两侧的电压变化量
};

struct SmallSignal {
    double gm;
    double ro;
    double cgg;
};

SmallSignal solveSmallSignal(const DeviceMesh& mesh, const MOSFET& device, const DcResult& on,
                             const MetricSettings& settings, bool parallel);

// 从已求解的结果导出指标表和 gm/Id 曲线数据。
void saveMetrics(const MOSFET& device, const DcResult& off, const DcResult& on,
                 const std::vector<TransferPoint>& transfer,
                 const std::vector<TransferPoint>& highTransfer,
                 const MetricSettings& settings, const SmallSignal& signal);
