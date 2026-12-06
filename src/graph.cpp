#include "graph.h"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

Graph::Graph(std::vector<AdjList> v, std::vector <double> l, int n, double m) :N(n), M(m), adj(std::move(v)), loops(std::move(l)) {}
Graph::Graph(const char* filename) : N(0), M(0) {
    std::ifstream file(filename);
    if (!file) throw std::runtime_error(std::string("Cannot open file: ") + filename);
    size_t line_number = 1;
    auto fail = [&](const std::string& message) {
        throw std::runtime_error(std::string(filename) + ", line "
                                 + std::to_string(line_number) + ": " + message);
    };

    std::string line;
    if (!std::getline(file, line)) fail("missing N M header");
    std::istringstream header(line);
    long long vertices = 0, declared_edges = 0;
    if (!(header >> vertices >> declared_edges)) fail("expected integer N M");
    header >> std::ws;
    if (!header.eof()) fail("expected only N M in the header");
    if (vertices <= 0 || vertices > std::numeric_limits<int>::max())
        fail("N must be positive and fit in int");
    if (declared_edges <= 0) fail("M must be positive; Louvain requires a graph with edges");
    N = static_cast<int>(vertices);
    adj.resize(N);
    loops.assign(N, 0.0);

    long long read_edges = 0;
    while (std::getline(file, line)) {
        ++line_number;
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        std::istringstream row(line);
        long long u = 0, v = 0;
        if (!(row >> u >> v)) fail("expected two integer vertex IDs");
        row >> std::ws;
        if (!row.eof()) fail("expected only two vertex IDs (unweighted graph)");
        if (u < 0 || v < 0 || u >= N || v >= N)
            fail("vertex ID outside [0, " + std::to_string(N - 1) + "]");
        if (u == v) fail("self-loops are not allowed in input; prepare the dataset first");
        if (read_edges == declared_edges) fail("more edges than declared in the header");
        adj[static_cast<int>(u)].emplace_back(static_cast<int>(v), 1.0);
        adj[static_cast<int>(v)].emplace_back(static_cast<int>(u), 1.0);
        ++read_edges;
    }
    if (file.bad()) fail("I/O error while reading the graph");
    if (read_edges != declared_edges)
        fail("edge count mismatch: header=" + std::to_string(declared_edges)
             + ", read=" + std::to_string(read_edges));

    // Check duplicates without requiring sorted input or changing adjacency order
    std::vector<int> neighbors;
    double adjacency_weight = 0.0;
    for (int v = 0; v < N; ++v) {
        neighbors.clear();
        neighbors.reserve(adj[v].size());
        for (const auto& edge : adj[v]) {
            neighbors.push_back(edge.first);
            adjacency_weight += edge.second;
        }
        std::sort(neighbors.begin(), neighbors.end());
        if (std::adjacent_find(neighbors.begin(), neighbors.end()) != neighbors.end())
            throw std::runtime_error(std::string(filename) + ": duplicate edge at vertex "
                                     + std::to_string(v) + "; prepare the dataset first");
    }
    M = adjacency_weight / 2.0;
}

void Graph::printAdjList() const {
	for (int v = 0; v < adj.size(); v++) {
		std::cout << v << ": ";
		for (auto it = adj[v].begin(); it != adj[v].end(); it++) {
			std::cout << "{" << (*it).first << "," << (*it).second << "} ";
		}
		std::cout << std::endl;
	}
}
void Graph::printNeighbours(int v) const {
	std::cout << v << ": ";
	for (auto it = adj[v].begin(); it != adj[v].end(); it++) {
		std::cout << (*it).first << " ";
	}
	std::cout << std::endl;
}
