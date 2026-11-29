#include "experiment.h"
#include "louvain.h"

#include <chrono>
#include <ctime>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include <omp.h>

namespace {

std::string nowText() {
	std::time_t t = std::time(nullptr);
	std::tm tm{};
#ifdef _WIN32
	localtime_s(&tm, &t);
#else
	localtime_r(&t, &tm);
#endif
	char buf[32];
	std::strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", &tm);
	return buf;
}

std::string joinInts(const std::vector<int>& values) {
	std::string s;
	for (size_t i = 0; i < values.size(); i++) s += (i ? "," : "") + std::to_string(values[i]);
	return s;
}

double secondsSince(std::chrono::steady_clock::time_point start) {
	return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

} // namespace

std::vector<int> parseIntList(const std::string& text) {
	std::vector<int> values;
	std::stringstream ss(text);
	std::string item;
	while (std::getline(ss, item, ',')) {
		if (item.empty()) continue;
		size_t dash = item.find('-');
		try {
			if (dash == std::string::npos) {
				values.push_back(std::stoi(item));
			}
			else {
				int from = std::stoi(item.substr(0, dash));
				int to = std::stoi(item.substr(dash + 1));
				if (from > to) throw std::invalid_argument("");
				for (int v = from; v <= to; v++) values.push_back(v);
			}
		}
		catch (const std::exception&) {
			throw std::invalid_argument("bad list item '" + item + "' in '" + text + "'");
		}
	}
	if (values.empty()) throw std::invalid_argument("empty list '" + text + "'");
	return values;
}

int runExperiment(const ExperimentConfig& config) {
	if (!config.partitions_dir.empty()) std::filesystem::create_directories(config.partitions_dir);
	int errors = 0;
	std::ofstream out(config.output);
	if (!out) throw std::runtime_error("Cannot create output file: " + config.output + " (does the folder exist?)");
	out << std::setprecision(15);

	out << "# louvain experiment\n";
	out << "# date: " << nowText() << "\n";
	out << "# command: " << config.command_line << "\n";
	out << "# runs: " << config.runs << "\n";
	out << "# mode: " << config.mode << "\n";
	out << "# threads: " << joinInts(config.threads) << "\n";
	out << "# graphs: " << joinInts(config.graphs) << "\n";
	out << "# data_dir: " << config.data_dir << "\n";
	out << "# parallel_min_vertices: " << Louvain::PARALLEL_MIN_VERTICES << "\n";
	out << "graph,n,m,read_seconds,mode,threads,run,seconds,modularity,initial_modularity,communities,levels,move_seconds,aggregation_seconds\n";
	out.flush();

	std::cout << std::fixed << std::setprecision(3);
	std::cout << "Writing results to " << config.output << std::endl;
	for (size_t gi = 0; gi < config.graphs.size(); gi++) {
		std::string name = "graph" + std::to_string(config.graphs[gi]);
		std::string path = config.data_dir + "/" + name + ".txt";
		std::cout << "[" << gi + 1 << "/" << config.graphs.size() << "] " << name << ": reading " << path << std::endl;
		try {
			auto t0 = std::chrono::steady_clock::now();
			Graph G(path.c_str());
			double read_seconds = secondsSince(t0);
			std::cout << "    n = " << G.getVertexCount() << ", m = " << (long long)G.getTotalWeight() << ", read " << read_seconds << " s"
			          << std::endl;

			auto write = [&](const char* mode, int threads, int run, const LouvainResult& r) {
				if (!config.partitions_dir.empty()) {
					std::string filename = config.partitions_dir + "/" + name + "_" + mode
						+ "_threads" + std::to_string(threads) + "_run" + std::to_string(run) + ".csv";
					std::ofstream partition_file(filename);
					if (!partition_file) throw std::runtime_error("Cannot create partition file: " + filename);
					partition_file << "vertex,community\n";
					for (size_t v = 0; v < r.partition.size(); ++v)
						partition_file << v << ',' << r.partition[v] << '\n';
					partition_file.close();
					if (!partition_file) throw std::runtime_error("Cannot write partition file: " + filename);
				}
				out << name << ',' << G.getVertexCount() << ',' << G.getTotalWeight() << ',' << read_seconds << ',' << mode
				    << ',' << threads << ',' << run << ',' << r.seconds << ',' << r.modularity << ',' << r.initial_modularity
				    << ',' << r.communities << ',' << r.level_sizes.size()
				    << ',' << r.move_seconds << ',' << r.aggregation_seconds << '\n';
				out.flush();
				std::cout << "    " << mode << " threads=" << threads << " run=" << run << ": " << r.seconds << " s, Q = "
				          << std::setprecision(6) << r.modularity << std::setprecision(3) << std::endl;
			};
			if (config.mode != "par") for (int run = 1; run <= config.runs; run++) {
				Louvain L(G, 1e-8, false);
				write("seq", 1, run, L.getResult());
			}
			if (config.mode != "seq") for (int threads : config.threads) {
				omp_set_num_threads(threads);
				for (int run = 1; run <= config.runs; run++) {
					Louvain L(G, 1e-8, true);
					write("par", threads, run, L.getResult());
				}
			}
		}
		catch (const std::exception& e) {
			++errors;
			out << "# error " << name << ": " << e.what() << "\n";
			out.flush();
			std::cerr << "    error: " << e.what() << std::endl;
		}
	}
	std::cout << "Done: " << config.output << std::endl;
	return errors == 0 ? 0 : 1;
}
