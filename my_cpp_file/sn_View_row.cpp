#include <iostream>
#include <fstream>
#include <string>
#include <cstdlib>

void printLines(std::istream& input, int start, int end) {
    std::string line;
    int line_number = 0;
    while (std::getline(input, line)) {
        line_number++;
        if (line_number >= start && line_number <= end) {
            std::cout << line << '\n';
        }
    }
}

int main(int argc, char* argv[]) {
    if (argc < 2 || argc > 4) {
        std::cerr << "Usage: " << argv[0] << " <start> [<end>] [<file>]\n";
        return 1;
    }
    int start = std::atoi(argv[1]);
    int end = (argc > 2 && std::isdigit(argv[2][0])) ? std::atoi(argv[2]) : start;
    std::string filename = (argc == 4) ? argv[3] : (argc == 3 && !std::isdigit(argv[2][0])) ? argv[2] : "";
    if (start <= 0 || end <= 0) {
        std::cerr << "Error: line numbers must be positive integers\n";
        return 1;
    }
    if (!filename.empty()) {
        std::ifstream file(filename);
        if (file) {
            printLines(file, start, end);
        } else {
            std::cerr << "Error: could not open file " << filename << '\n';
            return 1;
        }
    } else {
        printLines(std::cin, start, end);
    }
    return 0;
}
