// change first and second column in a file

#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <iostream>

int main(int argc, char* argv[]) {
    if (argc != 2) {
        std::cout << "Usage: " << argv[0] << " <filename>\n";
        return 1;
    }

    std::string filename = argv[1];

    std::ifstream inputFile(filename);

    if (!inputFile.is_open()) {
        std::cout << "Failed to open file: " << filename << "\n";
        std::cout << "Usage: " << argv[0] << " <filename>\n";
        return 1;
    }

    std::vector<std::string> lines;
    std::string line;
    while (std::getline(inputFile, line)) {
        std::istringstream lineStream(line);
        std::string column1, column2;

        std::getline(lineStream, column1, '\t');
        std::getline(lineStream, column2, '\n');

        lines.push_back(column2 + "\t" + column1);
    }

    inputFile.close();

    // Now write the lines back to the file in reversed order
    std::ofstream outputFile(filename);
    if (!outputFile.is_open()) {
        std::cout << "Failed to open file: " << filename << " for writing.\n";
        return 1;
    }

    for (const auto& l : lines) {
        outputFile << l << "\n";
    }

    outputFile.close();

    return 0;
}
