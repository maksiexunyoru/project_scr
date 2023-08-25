#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

int main(int argc, char* argv[]) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <input_file> <reference_line_number>" << std::endl;
        return 1;
    }

    std::ifstream infile(argv[1]);
    int reference_line_number = std::stoi(argv[2]);

    if (!infile) {
        std::cerr << "Error opening file." << std::endl;
        return 1;
    }

    std::string line;
    size_t reference_line_columns = 0;
    int line_number = 0;
    std::vector<std::string> lines;

    while (std::getline(infile, line)) {
        line_number++;
        lines.push_back(line);
        if (line_number == reference_line_number) {
            std::istringstream iss(line);
            std::string column;

            while (std::getline(iss, column, '\t')) {
                reference_line_columns++;
            }
        }
    }

    infile.close();

    if (lines.size() > 50) {
        for (size_t i = 0; i < lines.size(); ++i) {
            std::istringstream iss(lines[i]);
            std::string column;
            std::vector<std::string> columns;

            while (std::getline(iss, column, '\t')) {
                columns.push_back(column);
            }

            if (columns.size() != reference_line_columns) {
                std::cerr << "Error: Different number of columns on line " << (i + 1) << ". ";
                std::cerr << "Expected " << reference_line_columns << " columns, found " << columns.size() << " columns." << std::endl;
            }
        }
    } else {
        for (const auto& line : lines) {
            std::cout << line << std::endl;
        }
    }

    return 0;
}
