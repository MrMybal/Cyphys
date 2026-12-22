#include "cyphys/world/SavedState.h"

#include "cyphys/collision/Shape.h"

#include <algorithm>

namespace cyphys {

namespace {

/// Spreads the address of a shape over a table of a power of two of entries.
[[nodiscard]] inline size_t slotOf(const Shape* shape, size_t mask) noexcept {
    const uint64_t h = static_cast<uint64_t>(reinterpret_cast<uintptr_t>(shape)) * 0x9E3779B97F4A7C15ull;
    return static_cast<size_t>(h >> 32) & mask;
}

} // namespace

StateWriter::StateWriter(SavedState& out) : out_(out) {
    out_.bytes.clear();
    out_.shapes.clear();
}

void StateWriter::begin(uint32_t tag) {
    (*this)(tag);
    (*this)(kSavedStateVersion);
}

uint32_t StateWriter::numberOf(const std::shared_ptr<const Shape>& s) {
    if (!s) return 0u;
    if ((out_.shapes.size() + 1) * 2 > table_.size()) {
        table_.assign((std::max)(table_.size() * 2, size_t{64}), 0u);
        for (size_t i = 0; i < out_.shapes.size(); ++i) {
            size_t at = slotOf(out_.shapes[i].get(), table_.size() - 1);
            while (table_[at] != 0u) at = (at + 1) & (table_.size() - 1);
            table_[at] = static_cast<uint32_t>(i) + 1u;
        }
    }
    size_t at = slotOf(s.get(), table_.size() - 1);
    while (table_[at] != 0u && out_.shapes[table_[at] - 1u].get() != s.get()) {
        at = (at + 1) & (table_.size() - 1);
    }
    if (table_[at] == 0u) {
        out_.shapes.push_back(s);
        table_[at] = static_cast<uint32_t>(out_.shapes.size());
    }
    return table_[at];
}

bool StateReader::begin(uint32_t tag) {
    uint32_t written = 0;
    uint32_t version = 0;
    (*this)(written);
    (*this)(version);
    if (ok() && written == tag && version != kSavedStateVersion) {
        otherFormat_ = true;
    }
    if (written != tag || version != kSavedStateVersion) {
        fail();
    }
    return ok();
}

Status StateReader::status() const {
    if (ok()) return Status::Ok();
    if (otherFormat_) {
        return Status::Error(StatusCode::UnsupportedVersion, "saved state of another version of its format");
    }
    return Status::Error(StatusCode::CorruptData, "saved state cut, damaged, or of something else");
}

} // namespace cyphys
