#pragma once
#include "CfdView.hpp"
#include "Scenes.hpp"
#include "workload/Workload.hpp"

#include <memory>
#include <vector>

namespace viewer {

struct App {
    mf::DataCenter* dc = nullptr;
    mf::Rack* rack = nullptr;
    std::vector<std::shared_ptr<mf::ConstantWorkload>> manual;
    std::shared_ptr<mf::JobTraceWorkload> job;     ///< ML job driving the job servers (profiles 3, 4)
    std::string liveTrace = "results/ml/activity_live.csv";
    std::string replayTrace = "results/ml/activity_trace.csv";
    std::string jobMessage;
    CfdApp cfd;                                    ///< 2-D Navier-Stokes scene
    ViewerState s;
    bool requestSteady = false;
    int gpuCooling = 0;            ///< 0 microfluidic GPUs, 1 conventional GPU cold plates
    int requestGpuCooling = -1;    ///< set by the panel; main rebuilds the data center
    bool gpuRealism = false;       ///< GPU leakage + thermal throttling
    double designSupply = -1.0;    ///< last computed design supply temperature (C)
    bool requestFrame = false;
};

/// Install the workloads for the selected profile (manual sliders or square waves).
void applyProfile(App& app);
/// Left control panel; applies any changed control to the rack.
void drawControlPanel(App& app, Rectangle area);
/// Right readout panel (system numbers + details of the selected scene).
void drawReadouts(App& app, Rectangle area);

} // namespace viewer
