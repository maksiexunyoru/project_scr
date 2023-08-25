#include <iostream>
#include <fstream>
#include <string>
#include <filesystem>
#include <vector>
#include <thread>
#include <mutex>
#include <algorithm>
#include <sstream>
#include <cstdio>

namespace fs = std::filesystem;

std::mutex print_mutex;

void verify_md5(const fs::path& root_dir, unsigned int thread_count, const fs::path& output_file) {
    std::vector<std::thread> threads;
    std::vector<fs::path> files;

    for (const auto& entry : fs::recursive_directory_iterator(root_dir)) {
        if (entry.is_regular_file() && entry.path().filename().string().find("MD5") == 0 && entry.path().extension() == ".txt") {
            files.push_back(entry.path());
        }
    }

    auto worker = [&](const fs::path& file) {
        std::ifstream input(file);
        std::string line;
        while (std::getline(input, line)) {
            std::istringstream iss(line);
            std::string md5, filename;
            iss >> md5 >> filename;
            fs::path file_to_check = file.parent_path() / filename;
            std::string command = "md5sum -c <<< '" + md5 + "  " + file_to_check.string() + "'";
            if (std::system(command.c_str()) != 0) {
                if (file_to_check.extension() == ".gz") {
                    std::lock_guard<std::mutex> lock(print_mutex);
                    std::ofstream output(output_file, std::ios_base::app);
                    output << file_to_check << " failed the MD5 check" << std::endl;
                }
            }
        }
    };

    auto files_per_thread = files.size() / thread_count;
    for (unsigned int i = 0; i < thread_count; ++i) {
        auto begin = files.begin() + i * files_per_thread;
        auto end = (i == thread_count - 1) ? files.end() : files.begin() + (i + 1) * files_per_thread;
        threads.emplace_back([=] {
            std::for_each(begin, end, worker);
        });
    }

    for (auto& thread : threads) {
        thread.join();
    }
}

int main(int argc, char* argv[]) {
    if (argc < 3 || argc > 7) {
        std::cerr << "Usage: " << argv[0] << " -i /path/to/root_directory [-o output_file] [-t thread_count]" << std::endl;
        return 1;
    }

    fs::path root_dir, output_file = "md5check.txt";
    unsigned int thread_count = 5;

    for (int i = 1; i < argc; i += 2) {
        if (std::string(argv[i]) == "-i") {
            root_dir = argv[i + 1];
        } else if (std::string(argv[i]) == "-o") {
            output_file = argv[i + 1];
        } else if (std::string(argv[i]) == "-t") {
            thread_count = std::stoul(argv[i + 1]);
        } else {
            std::cerr << "Unknown option: " << argv[i] << std::endl;
            return 1;
        }
    }

    verify_md5(root_dir, thread_count, output_file);

    return 0;
}
