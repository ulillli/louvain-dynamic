#include "louvain.h"

#include <atomic>
#include <chrono>
#include <iostream>
#include <unordered_map>
#include <utility>

#include <omp.h>

namespace {

static_assert(std::atomic<double>::is_always_lock_free, "atomic<double> must be lock-free");

void atomicAdd(std::atomic<double>& a, double x) {
	double cur = a.load(std::memory_order_relaxed);
	while (!a.compare_exchange_weak(cur, cur + x, std::memory_order_relaxed)) {
	}
}

// черновик computeNeighComm, свой у каждого потока
struct NeighBuf {
	std::vector<double> weight; // weight[C] = dw(v, C) для текущей вершины потока (-1 = C не среди соседей)
	std::vector<int> pos;       // сообщества, встреченные у соседей
	int last = 0;               // сколько их
};

// сумма tot[c]^2 по всем сообществам
double sumOfSquares(const std::vector<std::atomic<double>>& tot) {
	int k = (int)tot.size();
	double s = 0.0;
#pragma omp parallel for reduction(+: s)
	for (int i = 0; i < k; i++) {
		double t = tot[i].load(std::memory_order_relaxed);
		s += t * t;
	}
	return s;
}

} // namespace

void Louvain::printPartition() const {
	for (int i = 0; i < original_vertex_count; i++) std::cout << result.partition[i] << " ";
	std::cout << std::endl;
}
void Louvain::computeNeighComm(int v) {
	for (int i = 0; i < neigh_last; i++) neigh_weight[neigh_pos[i]] = -1.0; // сбрасываем только то, что было измененно для проошлой вершины
	neigh_last = 0;
	for (const auto& e : g[v]) {
		int u = e.first;
		if (u == v) continue;
		int c = current_partition[u];
		if (neigh_weight[c] < 0) {
			neigh_weight[c] = 0.0;
			neigh_pos[neigh_last++] = c;
		}
		neigh_weight[c] += e.second;
	}
}
void Louvain::recalculate() {
	int n = g.getVertexCount();
	d = std::vector<double>(n, 0);
	neigh_weight.assign(n, -1.0);
	neigh_pos.assign(n, 0);
	neigh_last = 0;
	in = std::vector<double>(current_community_count, 0);
	tot = std::vector<double>(current_community_count, 0);
	for (int v = 0; v < n; v++) {
		int v_community = current_partition[v];
		in[v_community] += g.getWeightOfLoop(v);
		for (auto it = g[v].begin(); it != g[v].end(); it++) {
			int neighbour = (*it).first;
			int neighbour_community = current_partition[neighbour];
			tot[v_community] += (*it).second;
			d[v] += (*it).second;
			if (v != neighbour && neighbour_community == v_community) in[v_community] += (*it).second;
		}
	}
}
void Louvain::setSinglePartition() {
	current_partition = std::vector<int>(current_community_count);
	for (int i = 0; i < current_community_count; i++) {
		current_partition[i] = i;
	}
	recalculate();
}
double Louvain::getDw(int C) const {
	return neigh_weight[C] < 0 ? 0.0 : neigh_weight[C];
}
double Louvain::getGain(int v, int C) const {
	double totalWeight = 1.0 / (2.0 * g.getTotalWeight());
	double gain11 = (in[C] + 2.0 * getDw(C)) * totalWeight;
	double gain12 = ((tot[C] + d[v]) * totalWeight) * ((tot[C] + d[v]) * totalWeight);
	double gain21 = in[C] * totalWeight;
	double gain22 = (tot[C] * totalWeight) * (tot[C] * totalWeight);
	double gain23 = (d[v] * totalWeight) * (d[v] * totalWeight);
	return (gain11 - gain12) - (gain21 - gain22 - gain23);
}
void Louvain::remove(int v, int C) {
	in[C] = in[C] - 2.0 * getDw(C) - g.getWeightOfLoop(v);
	tot[C] = tot[C] - d[v];
	if (in[C] < 0) std::cout << "ERROR\n";
}
void Louvain::insert(int v, int C) {
	in[C] = in[C] + 2.0 * getDw(C) + g.getWeightOfLoop(v);
	tot[C] = tot[C] + d[v];
}
bool Louvain::moveToBestCommunity(int v) {
	bool moved = false;
	int v_community = current_partition[v];
	computeNeighComm(v);
	remove(v, v_community);
	double best_gain = getGain(v, v_community);
	int best_community = v_community;
	for (int i = 0; i < neigh_last; i++) {
		int community = neigh_pos[i];
		if (community != v_community) {
			double gain = getGain(v, community);
			if (gain > best_gain) {
				best_gain = gain;
				best_community = community;
			}
		}
	}
	insert(v, best_community);
	if (best_community != v_community) {
		moved = true;
		current_partition[v] = best_community;
	}
	return moved;
}
bool Louvain::aggregateGraph() {
	int n = g.getVertexCount();

	std::vector<int> renumber(current_community_count, -1);
	int new_count = 0;
	for (int v = 0; v < n; v++) {
		int c = current_partition[v];
		if (renumber[c] == -1) {
			renumber[c] = new_count++;
		}
	}
	if (new_count == n) return false; //слияний нет: граф не изменится, partition/in/tot остаются согласованными
	for (int v = 0; v < n; v++) {
		current_partition[v] = renumber[current_partition[v]];
	}

	for (int i = 0; i < original_vertex_count; i++) {
		result.partition[i] = current_partition[result.partition[i]];
	}
	current_community_count = new_count;
	std::vector<AdjList> adj(current_community_count);
	std::vector<double> loops(current_community_count, 0.0);
	std::vector<std::unordered_map<int, double>> edge_maps(current_community_count);
	double m = 0;
	for (int v = 0; v < n; ++v) {
		int v_comm = current_partition[v];
		for (const auto& edge : g[v]) {
			int u = edge.first;
			double weight = edge.second;
			int u_comm = current_partition[u];
			m += weight;
			if (v_comm == u_comm)loops[v_comm] += weight;
			edge_maps[v_comm][u_comm] += weight;
		}
	}
	for (int i = 0; i < current_community_count; ++i) {
		adj[i].reserve(edge_maps[i].size());
		for (const auto& [neighbor, weight] : edge_maps[i]) {
			adj[i].emplace_back(neighbor, weight);
		}
	}
	n = current_community_count;
	g = Graph(std::move(adj), std::move(loops), n, m / 2);
	setSinglePartition();
	result.level_sizes.push_back(n);
	return true;
}
bool Louvain::moveNodes() {
	int n = g.getVertexCount();
	bool moved = true;
	bool changed = false;
	double cur_modularity = currentModularity();
	double new_modularity = cur_modularity;
	do {
		moved = false;
		cur_modularity = new_modularity;
		for (int v = 0; v < n; v++) {
			if (moveToBestCommunity(v)) { //хотя бы одно перемещение за проход -> нужен еще проход
				moved = true;
				changed = true;
			}
		}
		new_modularity = currentModularity();
	} while (moved && new_modularity - cur_modularity > min_modularity_gain); //порог точности EPS
	return changed;
}
// - вершины обрабатываются потоками одновременно, решения могут опираться на чуть устаревшие tot и partition;
// - remove/insert не выполняются: выигрыш для Cold считается как будто v уже вынута (tot[Cold] - d[v]),
//   общий tot меняется атомарно и только при реальном перемещении;
// - GAIN в компактной форме dw(v, C) - tot[C] * d[v] / 2m: это полный GAIN, умноженный на m,
//   поэтому лучший кандидат тот же;
// - in[] во время проходов не ведётся. Q для условия остановки считается точно:
//   internal = сумма in[c] обновляется после прохода только по рёбрам перемещённых вершин.
bool Louvain::moveNodesParallel() {
	int n = g.getVertexCount();
	if (n < Louvain::PARALLEL_MIN_VERTICES) return moveNodes();
	double m2 = 2.0 * g.getTotalWeight();

	std::vector<std::atomic<int>> part(n);
	std::vector<int> prev(n);
	std::vector<std::atomic<double>> tot_a(current_community_count);
	for (int c = 0; c < current_community_count; c++) {
		tot_a[c].store(tot[c], std::memory_order_relaxed);
	}
	for (int v = 0; v < n; v++) {
		part[v].store(current_partition[v], std::memory_order_relaxed);
	}

	std::vector<NeighBuf> bufs(omp_get_max_threads());
#pragma omp parallel
	{
		NeighBuf& b = bufs[omp_get_thread_num()];
		b.weight.assign(current_community_count, -1.0);
		b.pos.assign(current_community_count, 0);
	}

	double internal = 0.0; //сумма in[c]: каждое внутреннее ребро учтено дважды, петли один раз
	for (int c = 0; c < current_community_count; c++) internal += in[c];
	bool changed = false;
	double cur_modularity = internal / m2 - sumOfSquares(tot_a) / (m2 * m2);
	double new_modularity = cur_modularity;
	int moves = 0;
	do {
		moves = 0;
		cur_modularity = new_modularity;
#pragma omp parallel for
		for (int v = 0; v < n; v++) prev[v] = part[v].load(std::memory_order_relaxed);

#pragma omp parallel for schedule(dynamic, 64) reduction(+: moves)
		for (int v = 0; v < n; v++) {
			NeighBuf& b = bufs[omp_get_thread_num()];
			for (int i = 0; i < b.last; i++) b.weight[b.pos[i]] = -1.0;
			b.last = 0;
			for (const auto& e : g[v]) {
				int u = e.first;
				if (u == v) continue;
				int c = part[u].load(std::memory_order_relaxed);
				if (b.weight[c] < 0) {
					b.weight[c] = 0.0;
					b.pos[b.last++] = c;
				}
				b.weight[c] += e.second;
			}
			int v_community = part[v].load(std::memory_order_relaxed);
			double dv = d[v];
			double dw_old = b.weight[v_community] < 0 ? 0.0 : b.weight[v_community];
			double best_gain = dw_old - (tot_a[v_community].load(std::memory_order_relaxed) - dv) * dv / m2;
			int best_community = v_community;
			for (int i = 0; i < b.last; i++) {
				int community = b.pos[i];
				if (community == v_community) continue;
				double gain = b.weight[community] - tot_a[community].load(std::memory_order_relaxed) * dv / m2;
				if (gain > best_gain) {
					best_gain = gain;
					best_community = community;
				}
			}
			if (best_community == v_community) continue;
			atomicAdd(tot_a[v_community], -dv);
			atomicAdd(tot_a[best_community], dv);
			part[v].store(best_community, std::memory_order_relaxed);
			moves++;
		}
		if (moves > 0) changed = true;

		// точное изменение internal: меняются только рёбра, у которых переместился хотя бы один конец.
		// Ребро с двумя перемещёнными концами встретится дважды, поэтому берётся с весом 1, остальные — с весом 2
		double delta = 0.0;
#pragma omp parallel for schedule(dynamic, 1024) reduction(+: delta)
		for (int v = 0; v < n; v++) {
			int pv = part[v].load(std::memory_order_relaxed);
			if (pv == prev[v]) continue;
			for (const auto& e : g[v]) {
				int u = e.first;
				if (u == v) continue;
				int pu = part[u].load(std::memory_order_relaxed);
				bool before = prev[u] == prev[v];
				bool after = pu == pv;
				if (before == after) continue;
				double w = (pu != prev[u] ? 1.0 : 2.0) * e.second;
				delta += after ? w : -w;
			}
		}
		internal += delta;
		new_modularity = internal / m2 - sumOfSquares(tot_a) / (m2 * m2);
	} while (moves > 0 && new_modularity - cur_modularity > min_modularity_gain);

	// вернуть разбиение и пересчитать in[], tot[] (вклад вершин — параллельно, суммирование по сообществам — последовательно)
	std::vector<double> contribution(n);
#pragma omp parallel for schedule(dynamic, 1024)
	for (int v = 0; v < n; v++) {
		int pv = part[v].load(std::memory_order_relaxed);
		current_partition[v] = pv;
		double s = g.getWeightOfLoop(v);
		for (const auto& e : g[v]) {
			if (e.first != v && part[e.first].load(std::memory_order_relaxed) == pv) s += e.second;
		}
		contribution[v] = s;
	}
	for (int c = 0; c < current_community_count; c++) {
		in[c] = 0.0;
		tot[c] = tot_a[c].load(std::memory_order_relaxed);
	}
	for (int v = 0; v < n; v++) in[current_partition[v]] += contribution[v];
	return changed;
}

void Louvain::initialize(const Graph& G) {
	original_vertex_count = G.getVertexCount();
	g = G;
	current_community_count = original_vertex_count;
	current_partition = std::vector<int>(original_vertex_count);
	result.partition = std::vector<int>(original_vertex_count);
	setSinglePartition();
	for (int i = 0; i < original_vertex_count; i++) {
		result.partition[i] = i;
	}
}
Louvain::Louvain(const Graph& G, double eps, bool use_parallel) : min_modularity_gain(eps), parallel(use_parallel) {
	initialize(G);
	bool improved = false;
	auto start = std::chrono::steady_clock::now();
	result.initial_modularity = currentModularity();
	do {
		auto phase_start = std::chrono::steady_clock::now();
		improved = parallel ? moveNodesParallel() : moveNodes();
		result.move_seconds += std::chrono::duration<double>(
			std::chrono::steady_clock::now() - phase_start).count();
		if (improved) {
			phase_start = std::chrono::steady_clock::now();
			improved = aggregateGraph();
			result.aggregation_seconds += std::chrono::duration<double>(
				std::chrono::steady_clock::now() - phase_start).count();
		}
	} while (improved);

	auto end = std::chrono::steady_clock::now();
	std::chrono::duration<double> time = end - start;
	result.seconds = time.count();
	result.modularity = getModularity(G, result.partition);
	result.communities = current_community_count;
	result.threads = parallel ? omp_get_max_threads() : 1;
}
double Louvain::currentModularity() const {
	int community_count = 0;
	double m = g.getTotalWeight();
	community_count = current_community_count;
	double q = 0;
	for (int i = 0; i < community_count; i++) {
		q += in[i] / (2.0 * m) - (tot[i] / (2.0 * m)) * (tot[i] / (2.0 * m));
	}
	return q;
}
double Louvain::getModularity(const Graph& graph, const std::vector<int>& partition) {
	int community_count = 0;
	int n = graph.getVertexCount();
	double m = graph.getTotalWeight();
	for (int i = 0; i < n; i++) {
		if (partition[i] + 1 > community_count) community_count = partition[i] + 1;
	}
	std::vector<double> in_sum = std::vector<double>(community_count, 0);
	std::vector<double> tot_sum = std::vector<double>(community_count, 0);
	for (int v = 0; v < n; v++) {
		int v_community = partition[v];
		for (auto it = graph[v].begin(); it != graph[v].end(); it++) {
			int neighbour = (*it).first;
			int neighbour_community = partition[neighbour];
			tot_sum[v_community] += (*it).second;
			if (neighbour_community == v_community) {
				in_sum[neighbour_community] += (*it).second;
			}
		}
	}

	double q = 0;
	for (int i = 0; i < community_count; i++) {
		q += in_sum[i] / (2.0 * m) - (tot_sum[i] / (2.0 * m)) * (tot_sum[i] / (2.0 * m));
	}
	return q;
}
