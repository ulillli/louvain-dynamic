#pragma once
#include <utility>
#include <vector>

using AdjList = std::vector<std::pair<int, double>>;

class Graph{
	int N;
	double M;
	std::vector<AdjList> adj;
	std::vector<double> loops;
public:
	Graph(std::vector <AdjList> v = std::vector <AdjList>(), std::vector<double> l = std::vector<double>(), int n = 0, double m = 0);
	Graph(const char* filename, int flag = 0);
	Graph(char* filename, char type);
	AdjList& operator[](int i) { return adj[i]; }
	const AdjList& operator[](int i) const { return adj[i]; }
	double getWeightOfLoop(int v) const { return loops[v]; }
	int getVertexCount() const { return N; }
	double getTotalWeight() const { return M; }
	void printAdjList() const;
	void printNeighbours(int v) const;
};
