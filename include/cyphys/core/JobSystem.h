#pragma once

#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

namespace cyphys {

/// Injectable job system interface so Cyngine or Unreal TaskGraph can supply its own pool.
class IJobSystem {
public:
    virtual ~IJobSystem() = default;

    /// Total concurrency (number of worker slots including caller when participating).
    [[nodiscard]] virtual size_t workerCount() const noexcept = 0;

    /// Executes fn(begin, end, workerIndex) over [0, count) split into chunks of at least grainSize.
    /// Blocks until all chunks complete.
    ///
    /// Contract relied upon by Cyphys:
    /// - workerIndex is in [0, workerCount()) and no two concurrently running invocations share one;
    /// - ranges [begin, end) do not overlap and together cover [0, count);
    /// - nested calls (fn calling parallelFor) must not deadlock;
    /// - an exception thrown by fn propagates to the caller after the batch has drained.
    virtual void parallelFor(
        size_t count,
        size_t grainSize,
        const std::function<void(size_t begin, size_t end, size_t workerIndex)>& fn) = 0;
};

/// Deterministic single-threaded reference job system (zero thread overhead).
class SerialJobSystem final : public IJobSystem {
public:
    [[nodiscard]] size_t workerCount() const noexcept override {
        return 1;
    }

    void parallelFor(
        size_t count,
        size_t grainSize,
        const std::function<void(size_t begin, size_t end, size_t workerIndex)>& fn) override;
};

/// Default C++20 work-stealing job system.
/// Designed for zero heap allocations during steady-state parallelFor dispatches.
class WorkStealingJobSystem final : public IJobSystem {
public:
    /// threadCount == 0 chooses std::thread::hardware_concurrency() (clamped to >= 1).
    explicit WorkStealingJobSystem(size_t threadCount = 0);
    ~WorkStealingJobSystem() override;

    WorkStealingJobSystem(const WorkStealingJobSystem&) = delete;
    WorkStealingJobSystem& operator=(const WorkStealingJobSystem&) = delete;

    [[nodiscard]] size_t workerCount() const noexcept override {
        return workerCount_;
    }

    void parallelFor(
        size_t count,
        size_t grainSize,
        const std::function<void(size_t begin, size_t end, size_t workerIndex)>& fn) override;

private:
    struct Chunk {
        size_t begin = 0;
        size_t end = 0;
    };

    struct alignas(64) WorkerQueue {
        std::mutex mutex;
        std::vector<Chunk> tasks;
        size_t head = 0;

        bool popLocal(Chunk& out) {
            std::lock_guard<std::mutex> lock(mutex);
            if (tasks.size() <= head) {
                return false;
            }
            out = tasks.back();
            tasks.pop_back();
            return true;
        }

        bool steal(Chunk& out) {
            std::lock_guard<std::mutex> lock(mutex);
            if (head >= tasks.size()) {
                return false;
            }
            out = tasks[head++];
            return true;
        }
    };

    void workerLoop(size_t workerIndex);
    bool executeOneTask(size_t workerIndex);
    void runInline(size_t count, size_t step, size_t workerIndex,
                   const std::function<void(size_t, size_t, size_t)>& fn);

    size_t workerCount_ = 1;
    std::vector<std::thread> threads_;
    std::vector<std::unique_ptr<WorkerQueue>> queues_;

    std::mutex dispatchMutex_;
    std::mutex wakeMutex_;
    std::condition_variable wakeCv_;
    std::condition_variable doneCv_;

    const std::function<void(size_t, size_t, size_t)>* activeFn_ = nullptr;
    std::atomic<uint64_t> generation_{0};
    std::mutex errorMutex_;
    std::exception_ptr firstError_;
    size_t workersInBatch_ = 0;
    bool batchActive_ = false;
    std::atomic<size_t> remainingTasks_{0};
    std::atomic<bool> stop_{false};
};

} // namespace cyphys
