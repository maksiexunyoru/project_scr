#include <iostream>
#include <fstream>
#include <string>
#include <regex>
#include <sstream>
#include <vector>
#include <filesystem>
#include <algorithm>

std::vector<std::string> split(const std::string &s, char delimiter) {
    std::vector<std::string> tokens;
    std::string token;
    std::istringstream tokenStream(s);
    while (std::getline(tokenStream, token, delimiter)) {
        tokens.push_back(token);
    }
    return tokens;
}

void processFile(const std::string& input_file, const std::string& output_file) {
    std::ifstream infile(input_file);
    if (!infile) {
        std::cerr << "Error: Could not open input file: " << input_file << "\n";
        exit(1);
    }
    std::ofstream outfile(output_file);
    if (!outfile) {
        std::cerr << "Error: Could not open output file: " << output_file << "\n";
        exit(1);
    }

    std::string line;
    std::regex e(".*[a-z]__$");
    while (std::getline(infile, line)) {
        std::vector<std::string> tokens = split(line, '\t');
        if (tokens.size() > 0 && !std::regex_match(tokens[0], e)) {
            outfile << line << "\n";
        }
    }
    infile.close();
    outfile.close();
}

int main(int argc, char* argv[]) {
    if(argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <-d directory | -f file> <output file/directory>\n";
        return 1;
    }

    std::string option = argv[1];
    std::string input_path = argv[2];
    std::string output_path = argv[3];

    if (option == "-f") {
        processFile(input_path, output_path);
    }
    else if (option == "-d") {
        std::filesystem::create_directories(output_path);
        for(auto& p: std::filesystem::directory_iterator(input_path)) {
            std::string path = p.path().string();
            if(std::filesystem::is_regular_file(path) && path.size() > 4 && path.substr(path.size() - 4) == ".txt") {
                std::string output_file = output_path + "/" + p.path().filename().string();
                processFile(path, output_file);
            }
        }
    }
    else {
        std::cerr << "Invalid option. Use -d for directory or -f for file.\n";
        return 1;
    }

    return 0;
}
