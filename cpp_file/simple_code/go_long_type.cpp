#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <input_file> <output_file>\n";
        return 1;
    }

    std::ifstream input_file(argv[1]);
    std::ofstream output_file(argv[2]);
    std::string line;

    if (!input_file.is_open() || !output_file.is_open()) {
        std::cerr << "Error opening file!\n";
        return 1;
    }

    while (getline(input_file, line)) {
        std::istringstream iss(line);
        std::string gene;
        std::string go_id;

        iss >> gene;
        while (iss >> go_id) {
            output_file << gene << '\t' << go_id << '\n';
        }
    }

    input_file.close();
    output_file.close();
    return 0;
}
