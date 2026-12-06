#pragma once
#include <string>

struct ExperimentConfig {
    bool parallel = false;
    int threads = 1;
    int runs = 1;
    std::string graph = "all";
    std::string dataset = "performance";
};

int runExperiment(const ExperimentConfig& config);
