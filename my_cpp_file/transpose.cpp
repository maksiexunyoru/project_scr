//用于文件转置
#include <iostream>
#include <fstream>
#include <vector>
#include <sstream>

int main(int argc, char* argv[]) {
    if (argc != 3) {
        std::cerr << "Usage: ./transpose <input_file> <output_file>" << std::endl;
        return 1;
    }

    std::ifstream input_file(argv[1]);
    std::ofstream output_file(argv[2]);

    if (!input_file.is_open() || !output_file.is_open()) {
        std::cerr << "Error opening input or output file." << std::endl;
        return 1;
    }

    std::vector<std::vector<std::string>> data;
    std::string line;

    while (std::getline(input_file, line)) {
        std::istringstream iss(line);
        std::vector<std::string> row;
        std::string cell;
        while (std::getline(iss, cell, '\t')) {
            row.push_back(cell);
        }
        data.push_back(row);
    }

    for (size_t col = 0; col < data[0].size(); ++col) {
        for (size_t row = 0; row < data.size(); ++row) {
            output_file << data[row][col];
            if (row < data.size() - 1) {
                output_file << '\t';
            }
        }
        output_file << '\n';
    }

    input_file.close();
    output_file.close();

    return 0;
}
