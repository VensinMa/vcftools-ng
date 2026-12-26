#pragma once

#include <cstdlib>
#include <cstring>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

namespace vcftools_ng::threads {

// Start an initially empty pool. A partial launch must wake blocked workers
// before joining them, while all their captured state is still alive.
// The caller retains responsibility for joining the pool on success.
template <class Count, class Cancel, class Task>
void start_pool(std::vector<std::thread>& workers, Count count,
                const char* name, Cancel cancel, Task task) {
    try {
        workers.reserve(count);
        const char* fault = std::getenv("VCFTOOLS_NG_TEST_FAIL_THREAD_START");
        for (Count i = 0; i < count; ++i) {
            // Fail exactly the second launch in the named pool. The first
            // worker is already joinable, even if its task has completed.
            if (i == 1 && fault && std::strcmp(fault, name) == 0) {
                throw std::system_error(
                    std::make_error_code(std::errc::resource_unavailable_try_again),
                    std::string("Injected thread startup failure in ") + name);
            }
            workers.emplace_back(task, i);
        }
    } catch (...) {
        cancel();
        for (auto& worker : workers) {
            worker.join();
        }
        throw;
    }
}

}  // namespace vcftools_ng::threads
