//让某个文件几列的文件中的某一列根据和另一个只有一列的文件合并,保留第一行的值
//useage : clean_up_file_name input_file single_col_file column_number output_file
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_set>

int main(int argc, char *argv[]) {
    if (argc != 5) {
        std::cerr << "Usage: clean_up_file_name <input_file> <single_col_file> <column_number> <output_file>" << std::endl;
        return 1;
    }

    const char *input_file = argv[1];
    const char *single_col_file = argv[2];
    int column_number = std::stoi(argv[3]) - 1;
    const char *output_file = argv[4];

    std::unordered_set<std::string> single_col_values;

    std::ifstream single_col_stream(single_col_file);
    std::string line;
    while (std::getline(single_col_stream, line)) {
        single_col_values.insert(line);
    }
    single_col_stream.close();

    std::ifstream input_stream(input_file);
    std::ofstream output_stream(output_file);

    std::getline(input_stream, line);
    output_stream << line << std::endl;

    while (std::getline(input_stream, line)) {
        std::istringstream iss(line);
        std::vector<std::string> row;

        std::string value;
        while (iss >> value) {
            row.push_back(value);
        }

        if (single_col_values.count(row[column_number])) {
            output_stream << line << std::endl;
        }
    }

    input_stream.close();
    output_stream.close();

    return 0;
}
