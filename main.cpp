#include "experiment.h"
#include "louvain.h"
//#include "dynamic_graph.h"
#include <ctime>
#include <exception>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include <omp.h>

#ifndef DATA_DIR
#define DATA_DIR "../data"
#endif

namespace {

const char* USAGE =
	"usage:\n"
	"  louvain_app                       sequential version, results to the console\n"
	"  louvain_app --parallel            parallel move phase (threads: OMP_NUM_THREADS)\n"
	"  louvain_app --experiment [opts]   timing series, everything is written to a new CSV file\n"
	"      --runs N         runs of each version per graph (default 3)\n"
	"      --mode MODE      seq, par or both (default both)\n"
	"      --partitions DIR save vertex/community CSV files after timing\n"
	"      --threads LIST   thread counts for the parallel version, e.g. 1,2,4,8 or 1-8\n"
	"                       (default: OMP_NUM_THREADS or all cores)\n"
	"      --graphs LIST    graph numbers, e.g. 1-27 or 11,13,17 (default 1-27)\n"
	"      --data DIR       folder with graphN.txt (default: the project's data folder)\n"
	"      --output FILE    file to create (default louvain_results_<date>_<time>.csv)\n";

int runConsole(bool parallel) {
	std::cout << std::setprecision(15);
	std::cout << "Mode: " << (parallel ? "parallel" : "sequential") << ", threads = " << (parallel ? omp_get_max_threads() : 1) << std::endl;
	for (int i = 1; i < 28; i++) {
		std::string s = DATA_DIR "/graph" + std::to_string(i) + ".txt";
		std::cout << s << std::endl;
		Graph G(s.data());

		std::cout << "Count of nodes: " << G.getVertexCount() << std::endl;
		std::cout << "Weight of edges = " << G.getTotalWeight() << std::endl;
		Louvain L(G, 1e-8, parallel);
		const LouvainResult& r = L.getResult();
		std::cout << "Modularity: " << r.initial_modularity << '\n';
		for (int n : r.level_sizes) {
			std::cout << "New graph with n = " << n << " and communities count = " << n << std::endl;
		}
		std::cout << "Modularity: " << r.modularity << '\n';
		std::cout << "Count of communities: " << r.communities << std::endl;
		std::cout << r.seconds << std::endl;
		std::cout << std::endl;
	}
	return 0;
}

std::string defaultOutputName() {
	std::time_t t = std::time(nullptr);
	std::tm tm{};
#ifdef _WIN32
	localtime_s(&tm, &t);
#else
	localtime_r(&t, &tm);
#endif
	char buf[64];
	std::strftime(buf, sizeof(buf), "louvain_results_%Y%m%d_%H%M%S.csv", &tm);
	return buf;
}

int runExperimentFromArgs(const std::vector<std::string>& args, const std::string& command_line) {
	ExperimentConfig config;
	config.data_dir = DATA_DIR;
	config.graphs = parseIntList("1-27");
	config.threads = {omp_get_max_threads()};
	config.output = defaultOutputName();
	config.command_line = command_line;
	for (size_t i = 1; i < args.size(); i += 2) {
		const std::string& key = args[i];
		if (i + 1 >= args.size()) {
			std::cerr << "missing value for " << key << "\n\n" << USAGE;
			return 1;
		}
		const std::string& value = args[i + 1];
		try {
			if (key == "--runs") config.runs = std::stoi(value);
			else if (key == "--mode") config.mode = value;
			else if (key == "--partitions") config.partitions_dir = value;
			else if (key == "--threads") config.threads = parseIntList(value);
			else if (key == "--graphs") config.graphs = parseIntList(value);
			else if (key == "--data") config.data_dir = value;
			else if (key == "--output") config.output = value;
			else {
				std::cerr << "unknown option " << key << "\n\n" << USAGE;
				return 1;
			}
		}
		catch (const std::exception&) {
			std::cerr << "bad value for " << key << ": " << value << "\n\n" << USAGE;
			return 1;
		}
	}
	if (config.mode != "seq" && config.mode != "par" && config.mode != "both") {
		std::cerr << "--mode must be seq, par or both\n";
		return 1;
	}
	if (config.runs < 1) {
		std::cerr << "--runs must be at least 1\n";
		return 1;
	}
	for (int t : config.threads) {
		if (t < 1) {
			std::cerr << "--threads values must be at least 1\n";
			return 1;
		}
	}
	return runExperiment(config);
}

} // namespace

int main(int argc, char** argv) try {
	std::vector<std::string> args(argv + 1, argv + argc);
	if (args.empty()) return runConsole(false);
	if (args.size() == 1 && args[0] == "--parallel") return runConsole(true);
	if (args[0] == "--experiment") {
		std::string command_line = argv[0];
		for (const std::string& a : args) command_line += " " + a;
		return runExperimentFromArgs(args, command_line);
	}
	std::cerr << USAGE;
	return 1;
}
catch (const std::exception& e) {
	std::cerr << e.what() << std::endl;
	return 1;
}
