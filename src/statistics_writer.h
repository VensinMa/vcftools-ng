#pragma once

#include <condition_variable>
#include <deque>
#include <exception>
#include <mutex>
#include <ostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>

namespace vcftools_ng::output {

// One ordered producer hands off already formatted text for two independent
// statistics files. Their owner must join this worker before closing either
// file. Jobs never retain a record, a reader scratch buffer or a header.
class StatisticsWriter {
public:
    StatisticsWriter(std::ostream& first, std::ostream& second)
        : first_(first), second_(second) {}

    ~StatisticsWriter() { stop(true); }

    void submit(std::string&& first, std::string&& second) {
        if (done_) {
            throw std::logic_error("Statistics writer already closed");
        }
        if (first.empty() && second.empty()) {
            return;
        }
        if (!worker_.joinable()) {
            worker_ = std::thread([this] { drain(); });
        }
        std::unique_lock lock(mutex_);
        space_.wait(lock, [&] { return error_ || queue_.size() < capacity; });
        if (error_) {
            std::rethrow_exception(error_);
        }
        queue_.emplace_back(std::move(first), std::move(second));
        lock.unlock();
        ready_.notify_one();
    }

    void finish() {
        stop(false);
        if (error_) {
            std::rethrow_exception(error_);
        }
    }

private:
    using Job = std::pair<std::string, std::string>;
    static constexpr std::size_t capacity = 8;

    void stop(bool cancel) noexcept {
        if (!worker_.joinable()) {
            done_ = true;
            return;
        }
        {
            std::lock_guard lock(mutex_);
            if (cancel) {
                queue_.clear();
            }
            done_ = true;
        }
        ready_.notify_one();
        worker_.join();
    }

    void drain() noexcept {
        try {
            for (;;) {
                std::unique_lock lock(mutex_);
                ready_.wait(lock, [&] { return done_ || !queue_.empty(); });
                if (queue_.empty()) {
                    return;
                }
                auto job = std::move(queue_.front());
                queue_.pop_front();
                lock.unlock();
                space_.notify_one();
                first_.write(job.first.data(), static_cast<std::streamsize>(job.first.size()));
                second_.write(job.second.data(), static_cast<std::streamsize>(job.second.size()));
                if (!first_ || !second_) {
                    throw std::runtime_error("Could not write statistics block");
                }
            }
        } catch (...) {
            {
                std::lock_guard lock(mutex_);
                error_ = std::current_exception();
            }
            space_.notify_one();
        }
    }

    std::ostream& first_;
    std::ostream& second_;
    std::mutex mutex_;
    std::condition_variable ready_, space_;
    std::deque<Job> queue_;
    std::exception_ptr error_;
    bool done_ = false;
    std::thread worker_;
};

}  // namespace vcftools_ng::output
