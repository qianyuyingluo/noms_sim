#pragma once

#include "../device/device.h"

int runPilot(const DeviceMesh& mesh, const MOSFET& device, int workers = 23, bool fields = false);
