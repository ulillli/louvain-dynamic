#include "graph.h"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>

Graph::Graph(std::vector<AdjList> v, std::vector <double> l, int n, double m) :N(n), M(m), adj(std::move(v)), loops(std::move(l)) {}
Graph::Graph(const char* filename, int flag) { //если flag = 0, то в файле нет весов ребер, иначе  - есть
	std::ifstream file(filename, std::ios::in);
	if (!file.is_open()) throw std::runtime_error(std::string("Cannot open file: ") + filename);
	file >> N >> M;
	int x, y;
	double w = 1.0;
	adj = std::vector<AdjList>(N);
	loops = std::vector<double>(N, 0.0);
	std::vector<std::unordered_map<int, double>> adj_tmp = std::vector<std::unordered_map<int, double>>(N);
	while (file >> x >> y && (flag == 0 || file >> w)) {
		if (x >= N || y >= N) {
			std::random_device rd;
			std::mt19937 gen(rd());
			std::uniform_int_distribution<> distrib(0, N - 1);

			x = distrib(gen);
			y = distrib(gen);
			while (x == y) { 
				y = distrib(gen);
			}
		}
		if (x != y) {
			adj_tmp[x].insert({ y,w });
			adj_tmp[y].insert({ x,w });
		}
	}
	for (int i = 0; i < N; i++) { //добавляем петли сами с 0-ым весом
		adj_tmp[i].insert({ i,0.0 });
	}
	double m = 0;
	for (int v = 0; v < N; v++) {
		for (auto it = adj_tmp[v].begin(); it != adj_tmp[v].end(); it++) {
			adj[v].push_back({ (*it).first,(*it).second });
			m += (*it).second;
		}
	}
	//std::cout << m << std::endl;
	M = m / 2.0;
}
Graph::Graph(char* filename, char type) {
	std::ifstream finput;
	finput.open(filename, std::fstream::in);
	if (!finput.is_open()) throw std::runtime_error(std::string("Cannot open file: ") + filename);
	int x, y;
	finput >> x >> y;
	double nb_links = 0ULL;
	std::unordered_set<unsigned long long> added; //уже добавленные ребра {min, max}

	while (!finput.eof()) {
		unsigned int src, dest;
		double weight = 1.0L;

		finput >> src >> dest;
		
		if (finput) {
			if (adj.size() <= std::max(src, dest) + 1) {
				adj.resize(std::max(src, dest) + 1);
			}

			//adj[src].push_back(std::make_pair(dest, weight));
			unsigned long long key = ((unsigned long long)std::min(src, dest) << 32) | std::max(src, dest);
			if (src != dest && added.insert(key).second) {
				adj[src].push_back(std::make_pair(dest, weight));
				adj[dest].push_back(std::make_pair(src, weight));
				nb_links += 1ULL;
			}
		}
	}

	finput.close();
	N = adj.size();
	M = nb_links;
	loops = std::vector<double>(N, 0.0);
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
