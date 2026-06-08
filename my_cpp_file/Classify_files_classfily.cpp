#include <iostream>
#include <fstream>
#include <string>
#include <regex>
#include <sstream>
#include <vector>

std::vector<std::string> split(const std::string &s, char delimiter) {
    std::vector<std::string> tokens;
    std::string token;
    std::istringstream tokenStream(s);
    while (std::getline(tokenStream, token, delimiter)) {
        tokens.push_back(token);
    }
    return tokens;
}

int main(int argc, char* argv[]) {
    if(argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <input file> <output file>\n";
        return 1;
    }
    std::string input_file = argv[1];
    std::string output_file = argv[2];
    std::ifstream infile(input_file);
    if(!infile) {
        std::cerr << "Error: Could not open input file: " << input_file << "\n";
        return 1;
    }
    std::ofstream outfile(output_file);
    if(!outfile) {
        std::cerr << "Error: Could not open output file: " << output_file << "\n";
        return 1;
    }
    std::string line;
    std::regex e(".*[a-z]__$");
    while(std::getline(infile, line)) {
        std::vector<std::string> tokens = split(line, '\t');
        if (tokens.size() > 0 && !std::regex_match(tokens[0], e)) {
            outfile << line << "\n";
        }
    }
    infile.close();
    outfile.close();
    return 0;
}
