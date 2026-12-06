#include "experiment.h"

#include <iostream>
#include <stdexcept>
#include <string>

namespace {
const char* USAGE =
    "Usage: louvain_app [--mode seq|par] [--threads N] [--runs N] [--graph NAME|all] [--dataset small|performance]\n"
    "Defaults: --mode seq --threads 1 --runs 1 --graph all --dataset performance\n"
    "Run from the project root. Input: data/processed/<dataset>/*.txt. Output: results/*.csv.\n";

int positiveInteger(const std::string& value) {
    if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
        throw std::invalid_argument("Expected a positive integer: " + value);
    int number = std::stoi(value);
    if (number < 1) throw std::invalid_argument("Expected a positive integer: " + value);
    return number;
}
} // namespace

int main(int argc, char** argv) try {
    ExperimentConfig config;
    for (int i = 1; i < argc; i += 2) {
        std::string key = argv[i];
        if (key != "--mode" && key != "--threads" && key != "--runs" && key != "--graph" && key != "--dataset")
            throw std::invalid_argument("Unknown option: " + key);
        if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + key);
        std::string value = argv[i + 1];
        if (key == "--mode") {
            if (value != "seq" && value != "par")
                throw std::invalid_argument("--mode must be seq or par");
            config.parallel = value == "par";
        }
        else if (key == "--threads") config.threads = positiveInteger(value);
        else if (key == "--runs") config.runs = positiveInteger(value);
        else if (key == "--dataset") {
            if (value != "small" && value != "performance")
                throw std::invalid_argument("--dataset must be small or performance");
            config.dataset = value;
        }
        else config.graph = value;
    }
    return runExperiment(config);
}
catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << '\n' << USAGE;
    return 1;
}
