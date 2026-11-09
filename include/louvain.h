#pragma once
#include <vector>
#include "graph.h"

// Результат работы алгоритма Лувена
struct LouvainResult {
	std::vector<int> partition;    // partition[v] — сообщество исходной вершины v
	double initial_modularity = 0; // Q разбиения «каждая вершина — отдельное сообщество»
	double modularity = 0;         // Q итогового разбиения на исходном графе
	int communities = 0;           // число сообществ в итоговом разбиении
	std::vector<int> level_sizes;  // число вершин мета-графа после каждой агрегации
	double seconds = 0;            // время работы алгоритма (без инициализации)
	double move_seconds = 0;       // суммарное время moveNodesParallel() / moveNodes() по всем уровням
	double aggregation_seconds = 0; // суммарное время aggregateGraph(), включая подготовку следующего уровня
	int threads = 1;               // число потоков OpenMP в фазе перемещений (1 — последовательная версия)
};

class Louvain {
public:
	// parallel = true: фаза перемещений вершин выполняется параллельно (OpenMP),
	// число потоков задаётся OMP_NUM_THREADS / omp_set_num_threads
	explicit Louvain(const Graph& G, double eps = 1e-8, bool parallel = false);

	// на уровнях с меньшим числом вершин фаза перемещений идёт последовательно:
	// запуск потоков там дороже самой работы
	static constexpr int PARALLEL_MIN_VERTICES = 10000;

	const LouvainResult& getResult() const { return result; }
	const std::vector<int>& getPartition() const { return result.partition; }
	int getCommunitiesCount() const { return result.communities; }
	double getFirstModularity() const { return result.initial_modularity; }
	void printPartition() const;

	// модулярность разбиения partition графа graph, посчитанная с нуля
	static double getModularity(const Graph& graph, const std::vector<int>& partition);

private:
	void initialize(const Graph& G);
	void recalculate();
	void setSinglePartition();
	void computeNeighComm(int v);
	double getDw(int C) const;
	double getGain(int v, int C) const;
	void remove(int v, int C);
	void insert(int v, int C);
	bool moveToBestCommunity(int v);
	bool moveNodes();
	bool moveNodesParallel();
	bool aggregateGraph();
	double currentModularity() const;

	double min_modularity_gain;    // порог EPS: проход повторяется, пока Q растёт больше, чем на него
	bool parallel;                 // выполнять ли фазу перемещений параллельно
	int original_vertex_count = 0;
	LouvainResult result;
	std::vector<int> current_partition;

	std::vector<double> neigh_weight; // neigh_weight[C] = dw(v, C) для текущей вершины v (-1 = C не среди соседей)
	std::vector<int> neigh_pos;       // сообщества, у вершин, являющихся соседями v
	int neigh_last = 0;               // кол-во соседей из разных сообществ

	Graph g;
	int current_community_count = 0;
	std::vector<double> d;
	std::vector<double> in;
	std::vector<double> tot;
};
