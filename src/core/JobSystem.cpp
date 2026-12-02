#include <CyInsightLib/Macros.hpp>
#include "cyphys/core/JobSystem.h"

#include <algorithm>

#if defined(_M_X64) || defined(_M_IX86) || defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define CYPHYS_CPU_RELAX() _mm_pause()
#else
#define CYPHYS_CPU_RELAX() std::this_thread::yield()
#endif

namespace cyphys {

namespace {

/// Set while the current thread executes chunks of a WorkStealingJobSystem batch: nested parallelFor
/// calls from inside fn run inline instead of deadlocking on the (non-recursive) dispatch mutex.
thread_local const WorkStealingJobSystem* tlsActivePool = nullptr;
thread_local size_t tlsWorkerIndex = 0;

struct ActivePoolScope {
    const WorkStealingJobSystem* prevPool;
    size_t prevIndex;
    ActivePoolScope(const WorkStealingJobSystem* pool, size_t index) noexcept
        : prevPool(tlsActivePool), prevIndex(tlsWorkerIndex) {
        tlsActivePool = pool;
        tlsWorkerIndex = index;
    }
    ~ActivePoolScope() {
        tlsActivePool = prevPool;
        tlsWorkerIndex = prevIndex;
    }
    ActivePoolScope(const ActivePoolScope&) = delete;
    ActivePoolScope& operator=(const ActivePoolScope&) = delete;
};

// Short spin before sleeping on the condition variable: physics dispatches several batches per step
// back-to-back, and a futex wake-up costs several microseconds per worker.
constexpr int kSpinIterations = 4096;

} // namespace

void SerialJobSystem::parallelFor(
    size_t count,
    size_t grainSize,
    const std::function<void(size_t begin, size_t end, size_t workerIndex)>& fn) {
    CYI_SCOPE("Cyphys/Jobs/serialFor");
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
        generation_.fetch_add(1, std::memory_order_acq_rel);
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

    CYI_SCOPE("Cyphys/Jobs/chunk");
    try {
        const ActivePoolScope scope(this, workerIndex);
        (*activeFn_)(chunk.begin, chunk.end, workerIndex);
    } catch (...) {
        CYI_LOG(Error, "Cyphys/Jobs", "Worker task threw an exception");
        // Keep draining the batch (remainingTasks_ must reach 0 or the caller waits forever);
        // the first exception is rethrown on the calling thread once the batch has completed.
        std::lock_guard<std::mutex> lock(errorMutex_);
        if (!firstError_) {
            firstError_ = std::current_exception();
        }
    }
    remainingTasks_.fetch_sub(1, std::memory_order_acq_rel);
    return true;
}

void WorkStealingJobSystem::workerLoop(size_t workerIndex) {
    uint64_t seenGen = 0;
    while (true) {
        // Fast path: spin briefly for the next batch before blocking.
        for (int spin = 0; spin < kSpinIterations; ++spin) {
            if (generation_.load(std::memory_order_acquire) != seenGen || stop_.load(std::memory_order_acquire)) {
                break;
            }
            CYPHYS_CPU_RELAX();
        }
        {
            std::unique_lock<std::mutex> lock(wakeMutex_);
            wakeCv_.wait(lock, [&]() {
                return stop_.load(std::memory_order_acquire)
                    || (batchActive_ && generation_.load(std::memory_order_relaxed) != seenGen);
            });
            if (stop_.load(std::memory_order_acquire)) {
                return;
            }
            seenGen = generation_.load(std::memory_order_relaxed);
            ++workersInBatch_;
        }

        // Repeat per batch so sessions started after pool creation also receive thread names.
        CYI_THREAD_NAME("Cyphys worker");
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

void WorkStealingJobSystem::runInline(
    size_t count,
    size_t step,
    size_t workerIndex,
    const std::function<void(size_t, size_t, size_t)>& fn) {
    for (size_t i = 0; i < count; i += step) {
        const size_t end = (std::min)(i + step, count);
        fn(i, end, workerIndex);
    }
}

void WorkStealingJobSystem::parallelFor(
    size_t count,
    size_t grainSize,
    const std::function<void(size_t begin, size_t end, size_t workerIndex)>& fn) {
    CYI_SCOPE("Cyphys/Jobs/parallelFor");
    if (count == 0) {
        return;
    }
    const size_t step = grainSize > 0 ? grainSize : 1;

    // Nested call from inside one of our own chunks: run inline on this worker (same chunk layout).
    if (tlsActivePool == this) {
        runInline(count, step, tlsWorkerIndex, fn);
        return;
    }
    if (workerCount_ == 1 || count <= step) {
        const ActivePoolScope scope(this, 0);
        runInline(count, step, 0, fn);
        return;
    }

    std::lock_guard<std::mutex> dispatchLock(dispatchMutex_);

    const size_t numChunks = (count + step - 1) / step;
    const size_t perQueue = (numChunks + workerCount_ - 1) / workerCount_;
    for (size_t i = 0; i < workerCount_; ++i) {
        auto& q = *queues_[i];
        q.tasks.clear();
        q.head = 0;
        if (q.tasks.capacity() < perQueue) {
            q.tasks.reserve(perQueue * 2); // grows once to the high-water mark, then never reallocates
        }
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
        firstError_ = nullptr;
        remainingTasks_.store(numChunks, std::memory_order_release);
        batchActive_ = true;
        generation_.fetch_add(1, std::memory_order_acq_rel);
    }
    wakeCv_.notify_all();

    // Caller participates as worker 0. executeOneTask never throws, so the batch is always drained
    // and closed below before fn (owned by the caller) can go out of scope.
    while (executeOneTask(0)) {
    }

    std::exception_ptr error;
    {
        std::unique_lock<std::mutex> lock(wakeMutex_);
        doneCv_.wait(lock, [&]() {
            return remainingTasks_.load(std::memory_order_acquire) == 0 && workersInBatch_ == 0;
        });
        batchActive_ = false;
        activeFn_ = nullptr;
    }
    {
        std::lock_guard<std::mutex> lock(errorMutex_);
        error = firstError_;
        firstError_ = nullptr;
    }
    if (error) {
        std::rethrow_exception(error);
    }
}

} // namespace cyphys
