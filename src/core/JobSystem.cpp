#include "cyphys/core/JobSystem.h"

#include <algorithm>

namespace cyphys {

void SerialJobSystem::parallelFor(
    size_t count,
    size_t grainSize,
    const std::function<void(size_t begin, size_t end, size_t workerIndex)>& fn) {
    if (count == 0) {
        return;
    }
    const size_t step = grainSize > 0 ? grainSize : 1;
    for (size_t i = 0; i < count; i += step) {
        const size_t end = (std::min)(i + step, count);
        fn(i, end, 0);
    }
}

WorkStealingJobSystem::WorkStealingJobSystem(size_t threadCount) {
    size_t hw = std::thread::hardware_concurrency();
    if (hw == 0) {
        hw = 1;
    }
    workerCount_ = (threadCount == 0) ? hw : threadCount;
    if (workerCount_ == 0) {
        workerCount_ = 1;
    }

    queues_.reserve(workerCount_);
    for (size_t i = 0; i < workerCount_; ++i) {
        auto q = std::make_unique<WorkerQueue>();
        q->tasks.reserve(256);
        queues_.push_back(std::move(q));
    }

    // Worker 0 is the calling thread; spawn workerCount_ - 1 background threads.
    threads_.reserve(workerCount_ - 1);
    for (size_t i = 1; i < workerCount_; ++i) {
        threads_.emplace_back([this, i]() { workerLoop(i); });
    }
}

WorkStealingJobSystem::~WorkStealingJobSystem() {
    {
        std::lock_guard<std::mutex> lock(wakeMutex_);
        stop_.store(true, std::memory_order_release);
        ++generation_;
    }
    wakeCv_.notify_all();
    for (auto& t : threads_) {
        if (t.joinable()) {
            t.join();
        }
    }
}

bool WorkStealingJobSystem::executeOneTask(size_t workerIndex) {
    Chunk chunk{};
    bool found = queues_[workerIndex]->popLocal(chunk);
    if (!found) {
        for (size_t offset = 1; offset < workerCount_; ++offset) {
            const size_t victim = (workerIndex + offset) % workerCount_;
            if (queues_[victim]->steal(chunk)) {
                found = true;
                break;
            }
        }
    }
    if (!found) {
        return false;
    }

    (*activeFn_)(chunk.begin, chunk.end, workerIndex);
    remainingTasks_.fetch_sub(1, std::memory_order_acq_rel);
    return true;
}

void WorkStealingJobSystem::workerLoop(size_t workerIndex) {
    uint64_t seenGen = 0;
    while (true) {
        {
            std::unique_lock<std::mutex> lock(wakeMutex_);
            wakeCv_.wait(lock, [&]() {
                return stop_.load(std::memory_order_acquire)
                    || (batchActive_ && generation_ != seenGen);
            });
            if (stop_.load(std::memory_order_acquire)) {
                return;
            }
            seenGen = generation_;
            ++workersInBatch_;
        }

        while (executeOneTask(workerIndex)) {
        }

        {
            std::lock_guard<std::mutex> lock(wakeMutex_);
            --workersInBatch_;
            if (workersInBatch_ == 0 && remainingTasks_.load(std::memory_order_acquire) == 0) {
                doneCv_.notify_one();
            }
        }
    }
}

void WorkStealingJobSystem::parallelFor(
    size_t count,
    size_t grainSize,
    const std::function<void(size_t begin, size_t end, size_t workerIndex)>& fn) {
    if (count == 0) {
        return;
    }
    const size_t step = grainSize > 0 ? grainSize : 1;
    if (workerCount_ == 1 || count <= step) {
        fn(0, count, 0);
        return;
    }

    std::lock_guard<std::mutex> dispatchLock(dispatchMutex_);

    const size_t numChunks = (count + step - 1) / step;
    for (size_t i = 0; i < workerCount_; ++i) {
        queues_[i]->tasks.clear();
        queues_[i]->head = 0;
    }

    // Round-robin distribute chunks across worker queues (steady-state zero allocation).
    for (size_t c = 0; c < numChunks; ++c) {
        const size_t begin = c * step;
        const size_t end = (std::min)(begin + step, count);
        const size_t target = c % workerCount_;
        queues_[target]->tasks.push_back(Chunk{begin, end});
    }

    {
        std::lock_guard<std::mutex> lock(wakeMutex_);
        activeFn_ = &fn;
        remainingTasks_.store(numChunks, std::memory_order_release);
        batchActive_ = true;
        ++generation_;
    }
    wakeCv_.notify_all();

    // Caller participates as worker 0.
    while (executeOneTask(0)) {
    }

    {
        std::unique_lock<std::mutex> lock(wakeMutex_);
        doneCv_.wait(lock, [&]() {
            return remainingTasks_.load(std::memory_order_acquire) == 0 && workersInBatch_ == 0;
        });
        batchActive_ = false;
        activeFn_ = nullptr;
    }
}

} // namespace cyphys
