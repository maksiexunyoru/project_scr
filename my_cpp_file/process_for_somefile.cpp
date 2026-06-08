#include <iostream>
#include <fstream>
#include <string>
#include <map>
#include <algorithm>

// Function to process each line
std::string process_line(std::string line, int start, int end) {
    return line.substr(start, end - start);
}

// Function to process the file
void process_file(std::string filename, int start, int end) {
    std::ifstream file(filename);
    std::map<std::string, int> count_map;
    std::string line;

    if (file.is_open()) {
        while (getline(file, line)) {
            std::string processed_line = process_line(line, start, end);
            if (count_map.find(processed_line) != count_map.end()) {
                count_map[processed_line]++;
            } else {
                count_map[processed_line] = 1;
            }
        }
        file.close();
    }

    // Print results
    for (auto &pair : count_map) {
        std::cout << pair.first << " " << pair.second << std::endl;
    }
}

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "Usage: " << argv[0] << " -u start-end filename" << std::endl;
        return 1;
    }

    std::string option = argv[1];
    std::string range = argv[2];
    std::string filename = argv[3];

    if (option != "-u") {
        std::cerr << "Unknown option: " << option << std::endl;
        return 1;
    }

    int start = std::stoi(range.substr(0, range.find("-")));
    int end = std::stoi(range.substr(range.find("-") + 1));

    process_file(filename, start, end);

    return 0;
}
