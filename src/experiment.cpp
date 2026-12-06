#include "experiment.h"
#include "louvain.h"

#include <algorithm>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include <omp.h>

namespace {
namespace fs = std::filesystem;

// Natural order: graph2 precedes graph10; also supports arbitrary dataset names.
bool naturalLess(const fs::path& left, const fs::path& right) {
    const auto a = left.filename().string(), b = right.filename().string();
    size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i] >= '0' && a[i] <= '9' && b[j] >= '0' && b[j] <= '9') {
            size_t ae = i, be = j;
            while (ae < a.size() && a[ae] >= '0' && a[ae] <= '9') ++ae;
            while (be < b.size() && b[be] >= '0' && b[be] <= '9') ++be;
            auto an = a.substr(i, ae - i), bn = b.substr(j, be - j);
            auto az = an.find_first_not_of('0'), bz = bn.find_first_not_of('0');
            an = az == std::string::npos ? "0" : an.substr(az);
            bn = bz == std::string::npos ? "0" : bn.substr(bz);
            if (an.size() != bn.size()) return an.size() < bn.size();
            if (an != bn) return an < bn;
            i = ae; j = be;
        }
        else {
            if (a[i] != b[j]) return a[i] < b[j];
            ++i; ++j;
        }
    }
    if (i != a.size() || j != b.size()) return i == a.size();
    return a < b;
}

std::vector<fs::path> findGraphs(const std::string& name, const std::string& dataset) {
    const fs::path directory = fs::path("data") / "processed" / dataset;
    if (!fs::is_directory(directory))
        throw std::runtime_error("Cannot find " + directory.string() + ". Run from the project root.");
    std::vector<fs::path> graphs;
    if (name == "all") {
        for (const auto& entry : fs::directory_iterator(directory))
            if (entry.is_regular_file() && entry.path().extension() == ".txt")
                graphs.push_back(entry.path());
        std::sort(graphs.begin(), graphs.end(), naturalLess);
    }
    else {
        if (name.empty() || name == "." || name == ".." || name.find_first_of("/\\:") != std::string::npos)
            throw std::invalid_argument("--graph must be a filename in the selected dataset or all");
        fs::path file = directory / name;
        if (file.extension() != ".txt") file += ".txt";
        if (!fs::is_regular_file(file)) throw std::runtime_error("Graph not found: " + file.string());
        graphs.push_back(file);
    }
    if (graphs.empty()) throw std::runtime_error("No *.txt graphs found in " + directory.string());
    return graphs;
}

fs::path outputPath(bool parallel, int threads, const std::string& dataset) {
    fs::create_directories("results");
    std::time_t now = std::time(nullptr);
    std::tm local{};
#ifdef _WIN32
    localtime_s(&local, &now);
#else
    localtime_r(&now, &local);
#endif
    char stamp[32];
    std::strftime(stamp, sizeof(stamp), "%Y%m%d_%H%M%S", &local);
    std::string base = parallel ? "par_t" + std::to_string(threads) : "seq";
    base = dataset + "_" + base;
    base += std::string("_") + stamp;
    fs::path path = fs::path("results") / (base + ".csv");
    for (int suffix = 1; fs::exists(path); ++suffix)
        path = fs::path("results") / (base + "_" + std::to_string(suffix) + ".csv");
    return path;
}

std::string csvName(const std::string& name) {
    std::string escaped = "\"";
    for (char c : name) {
        if (c == '"') escaped += '"';
        escaped += c;
    }
    return escaped + '"';
}
} // namespace

int runExperiment(const ExperimentConfig& config) {
    const auto graphs = findGraphs(config.graph, config.dataset);
    const int threads = config.parallel ? config.threads : 1;
    const char* mode = config.parallel ? "par" : "seq";
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
    const auto output = outputPath(config.parallel, threads, config.dataset);
    std::ofstream out(output);
    if (!out) throw std::runtime_error("Cannot create " + output.string());
    out << std::setprecision(15);
    out << "graph,n,m,read_seconds,mode,threads,run,seconds,modularity,initial_modularity,communities,levels,move_seconds,aggregation_seconds,dataset\n";
    std::cout << "Dataset: " << config.dataset << ", mode: " << mode << ", threads: " << threads << ", runs: " << config.runs
              << std::endl;
    int errors = 0;
    for (size_t index = 0; index < graphs.size(); ++index) {
        const auto& path = graphs[index];
        const std::string name = path.stem().string();
        std::cout << '[' << index + 1 << '/' << graphs.size() << "] " << name << std::endl;
        try {
            const auto start = std::chrono::steady_clock::now();
            Graph graph(path.string().c_str());
            const double read = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            std::cout << "  Vertices: " << graph.getVertexCount()
                      << ", edges: " << std::fixed << std::setprecision(0) << graph.getTotalWeight()
                      << std::defaultfloat << std::endl;
            for (int run = 0; run < config.runs; ++run) {
                Louvain algorithm(graph, 1e-8, config.parallel);
                const auto& r = algorithm.getResult();
                out << csvName(name) << ',' << graph.getVertexCount() << ',' << graph.getTotalWeight()
                    << ',' << read << ',' << mode << ',' << threads << ',' << run + 1
                    << ',' << r.seconds << ',' << r.modularity << ',' << r.initial_modularity
                    << ',' << r.communities << ',' << r.level_sizes.size()
                    << ',' << r.move_seconds << ',' << r.aggregation_seconds << ',' << config.dataset << '\n';
                out.flush();
                if (!out) throw std::runtime_error("Cannot write results CSV");
                std::cout << std::setprecision(6) << "  run=" << run + 1 << ": total=" << r.seconds
                          << " s, move=" << r.move_seconds << " s, aggregation=" << r.aggregation_seconds
                          << " s, initial_Q=" << r.initial_modularity
                          << ", Q=" << r.modularity << ", communities=" << r.communities << std::endl;
            }
        }
        catch (const std::exception& e) {
            ++errors;
            std::cerr << "  Error: " << e.what() << std::endl;
            out << "# error " << name << ": " << e.what() << '\n';
        }
    }
    out.close();
    if (!out) throw std::runtime_error("Cannot finish results CSV");
    std::cout << "Finished. Errors: " << errors << ". Results: " << output.string() << std::endl;
    return errors == 0 ? 0 : 1;
}
