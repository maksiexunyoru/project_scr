#include <iostream>
#include <string>
#include <vector>
#include <atomic>
#include <thread>
#include <queue>
#include <mutex>
#include <condition_variable>
#include <unistd.h>
#include <sys/sysinfo.h>
#include <chrono>
#include <zlib.h>

std::atomic<unsigned long long> line_count(0);
std::atomic<bool> stop_threads(false);

std::queue<std::pair<std::string, int>> task_queue;
std::mutex task_mutex;
std::condition_variable task_cv;


void count_lines() {
    while (true) {
        std::unique_lock<std::mutex> lock(task_mutex);
        task_cv.wait(lock, []{ return !task_queue.empty() || stop_threads.load(); });

        if (stop_threads.load()) {
            return;
        }

        auto task = task_queue.front();
        task_queue.pop();
        lock.unlock();

        unsigned long long local_count = 0;
        for (int i = 0; i < task.second; ++i) {
            if (task.first[i] == '\n') {
                ++local_count;
            }
        }
        line_count += local_count;
    }
}

int main(int argc, char* argv[]) {
    int max_threads = std::thread::hardware_concurrency() * 0.75;
    struct sysinfo sys_info;
    sysinfo(&sys_info);
    int BUFFER_SIZE = sys_info.freeram * 0.25 / max_threads;
    BUFFER_SIZE = (BUFFER_SIZE / max_threads) * max_threads;

    gzFile input_file = nullptr;
    bool use_gz = false;
    if (argc == 2) {
        use_gz = true;
        input_file = gzopen(argv[1], "rb");
        if (!input_file) {
            std::cerr << "Error opening file." << std::endl;
            return 1;
        }
    }

    std::vector<std::thread> thread_pool;
    for (int i = 0; i < max_threads; ++i) {
        thread_pool.push_back(std::thread(count_lines));
    }

    auto start_time = std::chrono::high_resolution_clock::now();

    while (true) {
        std::string buffer(BUFFER_SIZE, 0);  // 重新初始化 buffer
        int bytes_read = 0;
        
        if (use_gz) {
            bytes_read = gzread(input_file, &buffer[0], BUFFER_SIZE);
        } else {
            bytes_read = read(STDIN_FILENO, &buffer[0], BUFFER_SIZE);
        }

        if (bytes_read <= 0) {
            break;
        }

        std::unique_lock<std::mutex> lock(task_mutex);
        task_queue.push({buffer, bytes_read});
        lock.unlock();
        task_cv.notify_one();
    }

    stop_threads.store(true);
    task_cv.notify_all();

    for (auto& t : thread_pool) {
        if (t.joinable()) {
            t.join();
        }
    }

    if (use_gz) {
        gzclose(input_file);
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time).count();

    std::cout << "Number of lines: " << line_count.load() << std::endl;
    std::cout << "Time taken: " << duration << " seconds" << std::endl;

    return 0;
}

