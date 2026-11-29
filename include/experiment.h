#pragma once
#include <string>
#include <vector>

// Настройка замеров
struct ExperimentConfig {
	std::string data_dir;      // папка с файлами graphN.txt
	std::vector<int> graphs;   // номера графов
	std::vector<int> threads;  // числа потоков для параллельной версии
	int runs = 3;              // запусков каждой версии на граф
	std::string mode = "both"; // seq, par, both
	std::string partitions_dir; // пустая строка отключает экспорт разбиений
	std::string output;        // создаваемый CSV-файл с результатами
	std::string command_line;  // как была запущена программа (пишется в шапку файла)
};

// "1-5,7,10-12" -> {1, 2, 3, 4, 5, 7, 10, 11, 12};
std::vector<int> parseIntList(const std::string& text);

int runExperiment(const ExperimentConfig& config);
