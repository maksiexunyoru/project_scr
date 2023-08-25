#include <iostream>
#include <fstream>
#include <string>
#include <string_view>
#include <chrono>

int main(int argc, char* argv[]) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <input_file> <output_file>" << std::endl;
        return 1;
    }

    std::ifstream infile(argv[1]);
    std::ofstream outfile(argv[2]);

    if (!infile || !outfile) {
        std::cerr << "Error opening files." << std::endl;
        return 1;
    }

    std::string line;
    while (std::getline(infile, line)) {
        for (size_t pos = 1; pos < line.size(); ++pos) { //从1开始遍历，跳过行首字符
            if (line[pos] == '>') {
                line[pos] = '-';
            }
        }
        outfile << line << std::endl;
    }

    infile.close();
    outfile.close();

    return 0;
}
