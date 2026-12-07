#pragma once
// Minimal work-stealing-free parallel loop: threads pull indices from an atomic counter.

#include <algorithm>
#include <atomic>
#include <exception>
#include <functional>
#include <string>
#include <mutex>
#include <thread>
#include <vector>

namespace lat {

// Progress reporting: stage name and fraction in [0, 1]. May be called from worker threads.
using ProgressFn = std::function<void(const std::string& stage, double fraction)>;

inline int defaultThreadCount() {
    unsigned n = std::thread::hardware_concurrency();
    return n == 0 ? 4 : int(n);
}

// Calls fn(index, threadId) for index in [0, count). Exceptions are rethrown on the caller.
template <class Fn>
void parallelFor(size_t count, int threads, Fn&& fn) {
    if (threads <= 0) threads = defaultThreadCount();
    threads = int(std::min<size_t>(size_t(threads), std::max<size_t>(count, 1)));
    if (threads <= 1) {
        for (size_t i = 0; i < count; ++i) fn(i, 0);
        return;
    }
    std::atomic<size_t> next{0};
    std::exception_ptr error;
    std::mutex errorMutex;
    auto worker = [&](int tid) {
        try {
            for (;;) {
                size_t i = next.fetch_add(1);
                if (i >= count) break;
                fn(i, tid);
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(errorMutex);
            if (!error) error = std::current_exception();
            next = count;
        }
    };
    std::vector<std::thread> pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(worker, t);
    worker(0);
    for (auto& th : pool) th.join();
    if (error) std::rethrow_exception(error);
}

}  // namespace lat
