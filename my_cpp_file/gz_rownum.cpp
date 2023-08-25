#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#include <atomic>
#include <zlib.h>
#include <algorithm>
#include <sys/sysinfo.h>
#include <chrono>

std::atomic<unsigned long long> line_count(0);

void count_lines(const std::string& chunk, int chunk_size) {
    unsigned long long local_count = 0;
    for (int i = 0; i < chunk_size; ++i) {
        if (chunk[i] == '\n') {
            ++local_count;
        }
    }
    line_count += local_count;
}

int main(int argc, char* argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <input_file>" << std::endl;
        return 1;
    }

    int max_threads = std::thread::hardware_concurrency() * 0.75;
    struct sysinfo sys_info;
    sysinfo(&sys_info);
    int BUFFER_SIZE = sys_info.freeram * 0.25 / max_threads;
    BUFFER_SIZE = (BUFFER_SIZE / max_threads) * max_threads;

    gzFile input_file = gzopen(argv[1], "rb");
    if (!input_file) {
        std::cerr << "Error opening file." << std::endl;
        return 1;
    }

    std::vector<std::thread> threads;
    std::string buffer(BUFFER_SIZE, 0);
    int bytes_read = 0;

    auto start_time = std::chrono::high_resolution_clock::now();

    while ((bytes_read = gzread(input_file, &buffer[0], BUFFER_SIZE)) > 0) {
        threads.push_back(std::thread(count_lines, buffer, bytes_read));

        if (threads.size() >= max_threads) {
            for (auto& t : threads) {
                t.join();
            }
            threads.clear();
        }
    }

    for (auto& t : threads) {
        t.join();
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time).count();

    gzclose(input_file);
    std::cout << "Number of lines: " << line_count << std::endl;
    std::cout << "Time taken: " << duration << " seconds" << std::endl;
    return 0;
}
