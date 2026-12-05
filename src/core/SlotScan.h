#pragma once

// Finds the few slots that pass a test among many that do not (the awake bodies of a world mostly asleep).

#include <cstdint>
#include <cstring>
#include <vector>

namespace cyphys {

/// Appends to `out`, in increasing order, every slot of [0, count) for which `flag(slot)` is non-zero.
///
/// `flag` must be a branch-free test that returns 0 or 1 as a uint8_t. It is evaluated for 64 slots at a time, a
/// loop the compiler vectorises. A block where none passes is skipped at once: a world where most bodies sleep is
/// scanned at a small fraction of a nanosecond per body. In the other blocks the slots are written without a
/// branch, each one over the previous unless that one passed: a world where every body is awake costs a store per
/// body.
template <typename Flag>
inline void collectSlots(uint32_t count, std::vector<uint32_t>& out, Flag&& flag) {
    constexpr uint32_t kBlock = 64;
    uint8_t pass[kBlock];
    uint32_t base = 0;
    for (; base + kBlock <= count; base += kBlock) {
        for (uint32_t j = 0; j < kBlock; ++j) {
            pass[j] = flag(base + j);
        }
        uint64_t any = 0;
        for (uint32_t j = 0; j < kBlock; j += 8) {
            uint64_t word;
            std::memcpy(&word, pass + j, sizeof(word));
            any |= word;
        }
        if (any == 0) continue;
        const size_t size = out.size();
        if (out.capacity() - size < kBlock) {
            out.reserve(out.capacity() * 2 + kBlock); // doubling: the list is kept from one step to the next
        }
        out.resize(size + kBlock);
        uint32_t* const slots = out.data() + size;
        size_t passed = 0;
        for (uint32_t j = 0; j < kBlock; ++j) {
            slots[passed] = base + j;
            passed += pass[j];
        }
        out.resize(size + passed);
    }
    for (; base < count; ++base) {
        if (flag(base) != 0) out.push_back(base);
    }
}

} // namespace cyphys
