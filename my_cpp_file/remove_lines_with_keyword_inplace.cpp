#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cstdio>

int main(int argc, char* argv[]) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <input_file> <keyword>" << std::endl;
        return 1;
    }

    std::string input_filename(argv[1]);
    std::string keyword(argv[2]);
    std::string temp_filename = input_filename + ".tmp";

    std::ifstream infile(input_filename);
    std::ofstream outfile(temp_filename);

    if (!infile || !outfile) {
        std::cerr << "Error opening files." << std::endl;
        return 1;
    }

    std::string line;
    int deleted_lines = 0;
    std::vector<std::string> deleted_lines_sample;
    while (std::getline(infile, line)) {
        if (line.find(keyword) == std::string::npos) {
            outfile << line << std::endl;
        } else {
            deleted_lines++;
            if (deleted_lines_sample.size() < 50) {
                deleted_lines_sample.push_back(line);
            }
        }
    }

    infile.close();
    outfile.close();

    std::remove(input_filename.c_str());
    std::rename(temp_filename.c_str(), input_filename.c_str());

    std::cout << "Deleted lines: " << deleted_lines << std::endl;
    std::cout << "Sample of deleted lines:" << std::endl;
    for (const auto& deleted_line : deleted_lines_sample) {
        std::cout << deleted_line << std::endl;
    }

    return 0;
}
